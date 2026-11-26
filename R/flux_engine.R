# ==============================================================================
# R/flux_engine.R — Single Source of Truth for Trimming, Bag Means & OLS Fluxes
# ==============================================================================
# Used identically by:
#   1. R/plotting.R (live visual QC plot in Shiny)
#   2. app.R (live regression preview + Export button)
#   3. scripts/02_calculate_fluxes.R (headless deterministic batch rebuild)
#
# Guarantees Plot == Preview == Export and fixes all 5 audited bugs:
#   - Bug A: upsert_emissions() drops ALL rows for exported dates before insert
#            (eliminates ghost rows for rejected chambers).
#   - Bug B: Strict `final_start < final_end` + `!excluded` + `min_points_per_bag`
#            (eliminates 1-point boundary leaks at cut = 180).
#   - Bug C: Explicitly flags invalid bag_pos permutations.
#   - Bug D: Deterministic headless full-dataset rebuild in ~4 seconds.
#   - Bug E: Uses actual `measurement_duration_min * 60` per row (never hardcodes 180)
#            and reads chamber_size from metadata lookup when available.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(data.table)
  library(tibble)
})

# --- 1. Bag Interval Construction ---------------------------------------------

#' Build bag measurement and trimmed time intervals for a day's LabView rows
#'
#' Uses each row's actual `measurement_duration_min * 60` (never hardcodes 180 s).
compute_bag_intervals <- function(labview_day, settings_day = empty_gui_settings()) {
  if (is.null(labview_day) || nrow(labview_day) == 0L) {
    return(tibble())
  }

  lv <- as_tibble(labview_day) %>%
    mutate(
      chamber_id      = as.integer(as.numeric(chamber_id)),
      original_bag_nr = as.integer(as.numeric(bag_nr)),
      duration_sec    = if ("measurement_duration_min" %in% names(.)) {
        coalesce(as.numeric(measurement_duration_min) * 60, as.numeric(DEFAULT_DURATION_S))
      } else {
        as.numeric(DEFAULT_DURATION_S)
      }
    )

  if (!is.null(settings_day) && nrow(settings_day) > 0L) {
    s_join <- settings_day %>%
      mutate(id_lysi = as.integer(id_lysi)) %>%
      group_by(id_lysi) %>%
      slice_tail(n = 1L) %>%
      ungroup() %>%
      select(
        chamber_id = id_lysi,
        cut_h1, cut_t1, cut_h2, cut_t2, cut_h3, cut_t3, cut_h4, cut_t4,
        bag_pos1, bag_pos2, bag_pos3, bag_pos4,
        exclude_b1, exclude_b2, exclude_b3, exclude_b4,
        reject_chamber
      )
    lv <- left_join(lv, s_join, by = "chamber_id")
  } else {
    lv <- lv %>%
      mutate(
        cut_h1 = NA_real_, cut_t1 = NA_real_, cut_h2 = NA_real_, cut_t2 = NA_real_,
        cut_h3 = NA_real_, cut_t3 = NA_real_, cut_h4 = NA_real_, cut_t4 = NA_real_,
        bag_pos1 = NA_integer_, bag_pos2 = NA_integer_,
        bag_pos3 = NA_integer_, bag_pos4 = NA_integer_,
        exclude_b1 = NA, exclude_b2 = NA, exclude_b3 = NA, exclude_b4 = NA,
        reject_chamber = NA
      )
  }

  lv %>%
    mutate(
      cut_h1 = coalesce(cut_h1, as.numeric(DEFAULT_CUT_HEAD)),
      cut_t1 = coalesce(cut_t1, as.numeric(DEFAULT_CUT_TAIL)),
      cut_h2 = coalesce(cut_h2, as.numeric(DEFAULT_CUT_HEAD)),
      cut_t2 = coalesce(cut_t2, as.numeric(DEFAULT_CUT_TAIL)),
      cut_h3 = coalesce(cut_h3, as.numeric(DEFAULT_CUT_HEAD)),
      cut_t3 = coalesce(cut_t3, as.numeric(DEFAULT_CUT_TAIL)),
      cut_h4 = coalesce(cut_h4, as.numeric(DEFAULT_CUT_HEAD)),
      cut_t4 = coalesce(cut_t4, as.numeric(DEFAULT_CUT_TAIL)),
      bag_pos1 = coalesce(bag_pos1, 1L),
      bag_pos2 = coalesce(bag_pos2, 2L),
      bag_pos3 = coalesce(bag_pos3, 3L),
      bag_pos4 = coalesce(bag_pos4, 4L),
      exclude_b1 = coalesce(exclude_b1, FALSE),
      exclude_b2 = coalesce(exclude_b2, FALSE),
      exclude_b3 = coalesce(exclude_b3, FALSE),
      exclude_b4 = coalesce(exclude_b4, FALSE),
      reject_chamber = coalesce(reject_chamber, FALSE),

      # Flag invalid bag permutations (e.g. legacy typo 1,2,3,2)
      valid_bag_perm = (
        !is.na(bag_pos1) & !is.na(bag_pos2) & !is.na(bag_pos3) & !is.na(bag_pos4) &
          bag_pos1 %in% 1:4 & bag_pos2 %in% 1:4 & bag_pos3 %in% 1:4 & bag_pos4 %in% 1:4 &
          bag_pos1 != bag_pos2 & bag_pos1 != bag_pos3 & bag_pos1 != bag_pos4 &
          bag_pos2 != bag_pos3 & bag_pos2 != bag_pos4 & bag_pos3 != bag_pos4
      ),

      bag_nr = case_when(
        original_bag_nr == 1L ~ bag_pos1,
        original_bag_nr == 2L ~ bag_pos2,
        original_bag_nr == 3L ~ bag_pos3,
        original_bag_nr == 4L ~ bag_pos4,
        TRUE                  ~ original_bag_nr
      ),
      cut_h = case_when(
        original_bag_nr == 1L ~ cut_h1,
        original_bag_nr == 2L ~ cut_h2,
        original_bag_nr == 3L ~ cut_h3,
        original_bag_nr == 4L ~ cut_h4,
        TRUE                  ~ as.numeric(DEFAULT_CUT_HEAD)
      ),
      cut_t = case_when(
        original_bag_nr == 1L ~ cut_t1,
        original_bag_nr == 2L ~ cut_t2,
        original_bag_nr == 3L ~ cut_t3,
        original_bag_nr == 4L ~ cut_t4,
        TRUE                  ~ as.numeric(DEFAULT_CUT_TAIL)
      ),
      excluded_flag = case_when(
        original_bag_nr == 1L ~ exclude_b1,
        original_bag_nr == 2L ~ exclude_b2,
        original_bag_nr == 3L ~ exclude_b3,
        original_bag_nr == 4L ~ exclude_b4,
        TRUE                  ~ FALSE
      ),

      measurement_start = datetime_measurement - duration_sec,
      measurement_end   = datetime_measurement,
      final_start       = measurement_start + cut_h,
      final_end         = measurement_end - cut_t,

      # Strict exclusion rule: explicit flag OR chamber rejected OR zero/negative window
      excluded = reject_chamber | excluded_flag | (final_start >= final_end)
    ) %>%
    select(
      chamber_id, original_bag_nr, bag_nr, duration_sec,
      measurement_start, measurement_end,
      cut_h, cut_t, final_start, final_end,
      excluded, reject_chamber, valid_bag_perm
    )
}

# --- 2. OLS Regression Helper (Pure Base R, Fast & Exact) ---------------------

#' Fit OLS linear regression y ~ time_min with full diagnostics
fit_bag_ols <- function(time_min, mean_conc) {
  ok <- !is.na(time_min) & !is.na(mean_conc)
  x  <- time_min[ok]
  y  <- mean_conc[ok]
  n  <- length(x)

  if (n < 2L || length(unique(x)) < 2L) {
    return(list(flux = NA_real_, r2 = NA_real_, se = NA_real_, p_value = NA_real_, n_obs = n))
  }

  fit <- lm(y ~ x)
  sm  <- withCallingHandlers(
    summary(fit),
    warning = function(w) {
      if (grepl("essentially perfect fit", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  cf  <- sm$coefficients
  if (!("x" %in% rownames(cf))) {
    return(list(flux = NA_real_, r2 = NA_real_, se = NA_real_, p_value = NA_real_, n_obs = n))
  }

  list(
    flux    = unname(cf["x", "Estimate"]),
    r2      = if (is.na(sm$r.squared) || is.nan(sm$r.squared)) NA_real_ else unname(sm$r.squared),
    se      = unname(cf["x", "Std. Error"]),
    p_value = unname(cf["x", "Pr(>|t|)"]),
    n_obs   = n
  )
}

# --- 3. Single-Chamber Evaluation (Used by Shiny Plot & Live Preview) ---------

#' Classify Picarro points and compute live bag means + fluxes for ONE chamber
#'
#' Guarantees exact parity between the Shiny plot, the live QC regression card,
#' and the batch export engine.
evaluate_single_chamber <- function(
    labview_day,
    picarro_day,
    chamber_id,
    chamber_settings,
    min_points_per_bag = MIN_POINTS_PER_BAG,
    time_points = TIME_POINTS
) {
  cid <- as.integer(chamber_id)
  lv_cham <- as_tibble(labview_day) %>%
    filter(as.integer(as.numeric(.data$chamber_id)) == cid)

  if (nrow(lv_cham) == 0L || is.null(picarro_day) || nrow(picarro_day) == 0L) {
    return(list(
      points       = tibble(),
      intervals    = tibble(),
      bag_means    = tibble(),
      flux_preview = tibble()
    ))
  }

  intervals <- compute_bag_intervals(lv_cham, chamber_settings) %>%
    mutate(row_id = row_number())

  # Fast interval overlap over the full raw bag windows [measurement_start, measurement_end]
  pi_dt <- as.data.table(picarro_day)
  pi_dt[, `:=`(t1 = as.numeric(date), t2 = as.numeric(date))]
  setkey(pi_dt, t1, t2)

  iv_dt <- data.table(
    row_id = intervals$row_id,
    t1     = as.numeric(intervals$measurement_start),
    t2     = as.numeric(intervals$measurement_end)
  )

  ov <- foverlaps(iv_dt, pi_dt, by.x = c("t1", "t2"), by.y = c("t1", "t2"), nomatch = NULL)
  if (nrow(ov) == 0L) {
    return(list(
      points       = tibble(),
      intervals    = intervals,
      bag_means    = tibble(),
      flux_preview = tibble()
    ))
  }

  points_wide <- as_tibble(ov) %>%
    select(-any_of(c("t1", "t2", "i.t1", "i.t2"))) %>%
    left_join(intervals, by = "row_id") %>%
    mutate(
      status = if_else(
        !excluded & final_start < final_end & date >= final_start & date <= final_end,
        "kept",
        "removed"
      )
    )

  # Enforce min_points_per_bag consistently with batch export
  kept_counts <- points_wide %>%
    filter(status == "kept") %>%
    count(row_id, name = "n_pts_kept")

  points_wide <- points_wide %>%
    left_join(kept_counts, by = "row_id") %>%
    mutate(
      n_pts_kept = coalesce(n_pts_kept, 0L),
      status     = if_else(status == "kept" & n_pts_kept >= min_points_per_bag, "kept", "removed")
    )

  gas_cols <- intersect(c("CO2", "N2O_dry", "CH4_dry", "H2O"), names(points_wide))
  points_long <- points_wide %>%
    pivot_longer(cols = all_of(gas_cols), names_to = "gas", values_to = "conc")

  bag_means <- points_long %>%
    filter(status == "kept") %>%
    group_by(row_id, original_bag_nr, bag_nr, gas) %>%
    summarise(
      mean_conc = mean(conc, na.rm = TRUE),
      n_pts     = sum(!is.na(conc)),
      .groups   = "drop"
    ) %>%
    left_join(
      intervals %>% select(row_id, final_start, final_end, excluded),
      by = "row_id"
    )

  flux_preview <- bag_means %>%
    filter(gas %in% c("CO2", "N2O_dry", "CH4_dry")) %>%
    left_join(time_points, by = "bag_nr") %>%
    group_by(gas) %>%
    summarise(
      res = list(fit_bag_ols(time_min, mean_conc)),
      min_pts_bag = min(n_pts),
      .groups = "drop"
    ) %>%
    mutate(
      flux_ppm_min = map_dbl(res, "flux"),
      r2           = map_dbl(res, "r2"),
      se           = map_dbl(res, "se"),
      p_value      = map_dbl(res, "p_value"),
      nr_bags      = map_int(res, "n_obs")
    ) %>%
    select(gas, flux_ppm_min, r2, se, p_value, nr_bags, min_pts_bag)

  list(
    points       = points_long,
    intervals    = intervals,
    bag_means    = bag_means,
    flux_preview = flux_preview
  )
}

# --- 4. Fast Vectorized Full-Day Flux Calculation -----------------------------

#' Compute OLS gas slopes & diagnostics for ALL chambers of a single day
#'
#' Uses `data.table::foverlaps()` (~10x faster than nested dplyr loops).
#' Returns a list with:
#'   - `emissions`: exact 10-column tibble matching `emissions.csv` schema
#'   - `diagnostics`: per-chamber status (rejected, invalid bag order, SE, p-values)
calculate_day_fluxes <- function(
    analysis_date,
    labview_day,
    picarro_day,
    settings_day = empty_gui_settings(),
    chamber_size = "small",
    min_points_per_bag = MIN_POINTS_PER_BAG,
    time_points = TIME_POINTS,
    drop_invalid_bag_perm = FALSE
) {
  d_chr <- format_iso_date(analysis_date)

  empty_emi <- tibble(
    id_lysi = integer(), date = character(),
    N2O_flux = numeric(), CO2_flux = numeric(), CH4_flux = numeric(),
    r2_N2O = numeric(), r2_CO2 = numeric(), r2_CH4 = numeric(),
    chamber_size = character(), nr_bags = numeric()
  )

  empty_bags <- tibble(
    date = character(), id_lysi = integer(),
    original_bag_nr = integer(), bag_nr = integer(), time_min = numeric(),
    n_pts = integer(), CO2 = numeric(), N2O_dry = numeric(), CH4_dry = numeric(),
    chamber_size = character(), valid_bag_perm = logical()
  )

  ch_size <- if (is.null(chamber_size) || is.na(chamber_size)) "small" else as.character(chamber_size)

  if (is.null(labview_day) || nrow(labview_day) == 0L ||
      is.null(picarro_day) || nrow(picarro_day) == 0L) {
    return(list(emissions = empty_emi, diagnostics = tibble(), bag_means = empty_bags))
  }

  intervals <- compute_bag_intervals(labview_day, settings_day) %>%
    mutate(row_id = row_number())

  bad_perm_chambers <- intervals %>%
    filter(!valid_bag_perm) %>%
    distinct(chamber_id) %>%
    pull(chamber_id)

  if (length(bad_perm_chambers) > 0L) {
    warning(
      sprintf(
        "Date %s: invalid bag_pos permutation in GUI settings for lysimeter(s): %s",
        d_chr, paste(bad_perm_chambers, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  valid_iv <- intervals %>%
    filter(!excluded, final_start < final_end)

  if (drop_invalid_bag_perm) {
    valid_iv <- valid_iv %>% filter(valid_bag_perm)
  }

  if (nrow(valid_iv) == 0L) {
    return(list(
      emissions = empty_emi,
      diagnostics = intervals %>%
        group_by(chamber_id) %>%
        summarise(
          date = d_chr,
          reject_chamber = any(reject_chamber),
          valid_bag_perm = all(valid_bag_perm),
          bags_retained  = 0L,
          .groups = "drop"
        ),
      bag_means = empty_bags
    ))
  }

  pi_dt <- as.data.table(picarro_day)
  pi_dt[, `:=`(t1 = as.numeric(date), t2 = as.numeric(date))]
  setkey(pi_dt, t1, t2)

  iv_dt <- data.table(
    row_id     = valid_iv$row_id,
    chamber_id = valid_iv$chamber_id,
    bag_nr     = valid_iv$bag_nr,
    t1         = as.numeric(valid_iv$final_start),
    t2         = as.numeric(valid_iv$final_end)
  )

  ov <- foverlaps(iv_dt, pi_dt, by.x = c("t1", "t2"), by.y = c("t1", "t2"), nomatch = NULL)
  if (nrow(ov) == 0L) {
    return(list(emissions = empty_emi, diagnostics = tibble(), bag_means = empty_bags))
  }

  bag_means <- ov[
    ,
    .(
      n_pts   = .N,
      CO2     = mean(CO2, na.rm = TRUE),
      N2O_dry = mean(N2O_dry, na.rm = TRUE),
      CH4_dry = mean(CH4_dry, na.rm = TRUE)
    ),
    by = .(row_id, chamber_id, bag_nr)
  ][n_pts >= min_points_per_bag]

  if (nrow(bag_means) == 0L) {
    return(list(emissions = empty_emi, diagnostics = tibble(), bag_means = empty_bags))
  }

  bag_means_out <- as_tibble(bag_means) %>%
    left_join(valid_iv %>% select(row_id, original_bag_nr, valid_bag_perm), by = "row_id") %>%
    left_join(time_points, by = "bag_nr") %>%
    transmute(
      date            = d_chr,
      id_lysi         = as.integer(chamber_id),
      original_bag_nr = as.integer(original_bag_nr),
      bag_nr          = as.integer(bag_nr),
      time_min        = as.numeric(time_min),
      n_pts           = as.integer(n_pts),
      CO2             = as.numeric(CO2),
      N2O_dry         = as.numeric(N2O_dry),
      CH4_dry         = as.numeric(CH4_dry),
      chamber_size    = ch_size,
      valid_bag_perm  = as.logical(valid_bag_perm)
    ) %>%
    arrange(id_lysi, bag_nr)

  long_means <- as_tibble(bag_means) %>%
    pivot_longer(cols = c("CO2", "N2O_dry", "CH4_dry"), names_to = "gas", values_to = "mean_conc") %>%
    left_join(time_points, by = "bag_nr")

  reg_stats <- long_means %>%
    group_by(chamber_id, gas) %>%
    summarise(
      res         = list(fit_bag_ols(time_min, mean_conc)),
      min_pts_bag = min(n_pts),
      .groups     = "drop"
    ) %>%
    mutate(
      flux    = map_dbl(res, "flux"),
      r2      = map_dbl(res, "r2"),
      se      = map_dbl(res, "se"),
      p_value = map_dbl(res, "p_value"),
      n_obs   = map_int(res, "n_obs")
    ) %>%
    filter(!is.na(flux))

  if (nrow(reg_stats) == 0L) {
    return(list(emissions = empty_emi, diagnostics = tibble(), bag_means = bag_means_out))
  }

  wide <- reg_stats %>%
    select(chamber_id, gas, flux, r2, n_obs) %>%
    pivot_wider(
      id_cols     = chamber_id,
      names_from  = gas,
      values_from = c(flux, r2, n_obs),
      names_glue  = "{.value}_{gas}"
    )

  # Ensure all expected columns exist even if one gas was completely NA
  for (col in c("flux_N2O_dry", "flux_CO2", "flux_CH4_dry",
                "r2_N2O_dry", "r2_CO2", "r2_CH4_dry", "n_obs_CO2")) {
    if (!(col %in% names(wide))) wide[[col]] <- NA_real_
  }

  emissions <- wide %>%
    transmute(
      id_lysi      = as.integer(chamber_id),
      date         = d_chr,
      N2O_flux     = as.numeric(flux_N2O_dry),
      CO2_flux     = as.numeric(flux_CO2),
      CH4_flux     = as.numeric(flux_CH4_dry),
      r2_N2O       = as.numeric(r2_N2O_dry),
      r2_CO2       = as.numeric(r2_CO2),
      r2_CH4       = as.numeric(r2_CH4_dry),
      chamber_size = ch_size,
      nr_bags      = as.numeric(n_obs_CO2)
    ) %>%
    arrange(id_lysi) %>%
    select(all_of(EMISSIONS_COLS))

  diagnostics <- reg_stats %>%
    mutate(date = d_chr) %>%
    left_join(
      intervals %>%
        group_by(chamber_id) %>%
        summarise(
          reject_chamber = any(reject_chamber),
          valid_bag_perm = all(valid_bag_perm),
          .groups = "drop"
        ),
      by = "chamber_id"
    ) %>%
    select(date, id_lysi = chamber_id, gas, flux, r2, se, p_value, n_obs, min_pts_bag, reject_chamber, valid_bag_perm)

  list(emissions = emissions, diagnostics = diagnostics, bag_means = bag_means_out)
}

# --- 5. Multi-Day Runner & Ghost-Free Atomic DB Upsert ------------------------

#' Calculate fluxes across a vector of dates from the daily RDS cache
calculate_multi_day_fluxes <- function(
    dates,
    daily_dir,
    settings_db = empty_gui_settings(),
    chamber_size_lookup = tibble(date = as.Date(character()), chamber_size = character()),
    min_points_per_bag = MIN_POINTS_PER_BAG,
    drop_invalid_bag_perm = FALSE,
    progress_cb = NULL
) {
  dates_iso <- sort(unique(format_iso_date(dates)))
  emi_list  <- vector("list", length(dates_iso))
  diag_list <- vector("list", length(dates_iso))
  bag_list  <- vector("list", length(dates_iso))

  for (i in seq_along(dates_iso)) {
    d_chr <- dates_iso[i]
    d_obj <- as.Date(d_chr)
    if (is.function(progress_cb)) progress_cb(i, length(dates_iso), d_chr)

    day_data <- load_day_data(d_obj, daily_dir)
    s_day    <- settings_db %>% filter(date == d_chr)

    ch_size <- "small"
    if (!is.null(chamber_size_lookup) && nrow(chamber_size_lookup) > 0L) {
      hit <- chamber_size_lookup %>% filter(date == d_obj)
      if (nrow(hit) >= 1L) ch_size <- hit$chamber_size[1L]
    }

    res <- calculate_day_fluxes(
      analysis_date         = d_obj,
      labview_day           = day_data$labview_data_processed,
      picarro_day           = day_data$picarro_data_filtered,
      settings_day          = s_day,
      chamber_size          = ch_size,
      min_points_per_bag    = min_points_per_bag,
      drop_invalid_bag_perm = drop_invalid_bag_perm
    )
    emi_list[[i]]  <- res$emissions
    diag_list[[i]] <- res$diagnostics
    bag_list[[i]]  <- res$bag_means
  }

  list(
    emissions   = bind_rows(emi_list) %>% arrange(date, id_lysi),
    diagnostics = bind_rows(diag_list),
    bag_means   = bind_rows(bag_list) %>% arrange(date, id_lysi, bag_nr),
    dates       = dates_iso
  )
}

#' Upsert exported dates into emissions.csv WITHOUT leaving ghost rows behind
#'
#' Fixes Bug A: drops ALL existing rows whose `date %in% exported_dates` before
#' appending `new_emissions`, so rejected chambers are cleanly removed.
upsert_emissions <- function(path_emissions, new_emissions, exported_dates, backup_dir = NULL) {
  exp_dates_chr <- unique(format_iso_date(exported_dates))

  if (file.exists(path_emissions)) {
    old_raw <- readr::read_csv(
      path_emissions,
      col_types = cols(.default = col_character()),
      show_col_types = FALSE
    ) %>%
      select(-any_of("analysis_date"))

    old_typed <- old_raw %>%
      transmute(
        id_lysi      = as.integer(as.numeric(id_lysi)),
        date         = format_iso_date(parse_iso_date_strict(date, allow_na = FALSE)),
        N2O_flux     = as.numeric(N2O_flux),
        CO2_flux     = as.numeric(CO2_flux),
        CH4_flux     = as.numeric(CH4_flux),
        r2_N2O       = as.numeric(r2_N2O),
        r2_CO2       = as.numeric(r2_CO2),
        r2_CH4       = as.numeric(r2_CH4),
        chamber_size = as.character(chamber_size),
        nr_bags      = as.numeric(nr_bags)
      ) %>%
      # CRITICAL: drop EVERY row for any re-exported date (fixes ghost rows!)
      filter(!(date %in% exp_dates_chr))
  } else {
    old_typed <- tibble(
      id_lysi = integer(), date = character(),
      N2O_flux = numeric(), CO2_flux = numeric(), CH4_flux = numeric(),
      r2_N2O = numeric(), r2_CO2 = numeric(), r2_CH4 = numeric(),
      chamber_size = character(), nr_bags = numeric()
    )
  }

  combined <- bind_rows(old_typed, new_emissions) %>%
    select(all_of(EMISSIONS_COLS)) %>%
    arrange(date, id_lysi)

  write_csv_atomic(combined, path_emissions, backup_dir = backup_dir)
  invisible(combined)
}
