# ==============================================================================
# R/stage2_gasfluxes.R — Stage-2 Physical Conversion, MDF & gasfluxes kappa.max
# ==============================================================================
# Integrates Agroscope's `gasfluxes` package (Huppi et al., 2018) on top of the
# QC'd 4-bag plateau concentrations produced by R/flux_engine.R, and fixes two
# downstream issues audited in 25_detection_limit_of_picarro_measurements.R and
# 21_quality_check_measurements.R:
#   1. Removes the spurious (n - 1) factor in SE(slope) = sigma / sqrt(SS_tt)
#      (plus updates chamber heights 0.35 / 0.65 m and standard two-sided MDF).
#   2. Eliminates R^2 <= 0.90 "donut censoring" of N2O fluxes once physical
#      chamber sealing is verified via CO2 R^2 > 0.90 & nr_bags >= 3.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(lubridate)
  library(data.table)
  library(tibble)
  library(gasfluxes)
})

# --- 1. Corrected Minimal Detectable Flux (MDF) Calculator --------------------

#' Compute OLS Minimal Detectable Flux (MDF) for 4-bag closed-chamber Picarro setup
#'
#' Correct OLS slope SE for known instrument noise sigma is:
#'   SE(beta1) = sigma / sqrt(sum((t_i - mean(t))^2))
#' The legacy formula in `00_method/Formulas_Flux.docx` & script 25 divided by an
#' extra `(n - 1)` inside the radical (`sqrt(sigma^2 / ((n - 1) * SS_tt))`),
#' artificially shrinking MDF by sqrt(n - 1) = sqrt(3) = 1.7321x.
compute_flux_mdf <- function(
    sigma_ppb = 4.88,
    time_sec = TIME_POINTS$time_min * 60,
    radius_m = 0.30,
    height_small_m = 0.35,
    height_large_m = 0.65,
    air_density_mol_m3 = 40.81,
    z_crit = stats::qnorm(0.975),
    buggy_n_minus_1 = FALSE
) {
  n <- length(time_sec)
  ss_tt <- sum((time_sec - mean(time_sec))^2)
  denom <- if (buggy_n_minus_1) sqrt((n - 1) * ss_tt) else sqrt(ss_tt)
  se_slope_ppb_s <- sigma_ppb / denom

  # 1 nmol N2O -> 2 * 14.0067 ng N; 86400 s/day * 1e-6 mg/ng
  conv_nmol_to_mgN_day <- 86400 * 2 * 14.0067 / 1e6

  tibble(
    chamber_size      = c("small", "large"),
    height_m          = c(height_small_m, height_large_m),
    sigma_ppb         = sigma_ppb,
    n_bags            = n,
    ss_tt_s2          = ss_tt,
    se_slope_ppb_s    = se_slope_ppb_s,
    z_crit            = z_crit,
    mdf_nmol_m2_s     = se_slope_ppb_s * z_crit * air_density_mol_m3 * height_m,
    mdf_mgN_m2_day    = mdf_nmol_m2_s * conv_nmol_to_mgN_day,
    buggy_n_minus_1   = buggy_n_minus_1
  )
}

# --- 2. Sampling Timestamp & Weather Loader -----------------------------------

#' Load sampling mid-times & nearest weather (air temperature, pressure, rho_air)
#'
#' Unlike legacy 21_quality_check_measurements.R, uses a left_join on `dates`
#' (never an inner join that silently drops dates missing from the Excel log).
load_sampling_weather <- function(dates, probenahmen_xlsx, weather_csv) {
  dates_df <- tibble(date = sort(unique(as.Date(parse_iso_date_strict(dates)))))

  # 1) Read sampling times from Teams Excel sheet if available
  prona_df <- tibble(date = as.Date(character()), mid_time = as.POSIXct(character(), tz = "UTC"))
  if (!is.null(probenahmen_xlsx) && file.exists(probenahmen_xlsx)) {
    raw_pn <- tryCatch({
      suppressWarnings(readxl::read_xlsx(probenahmen_xlsx, skip = 2))
    }, error = function(e) NULL)

    if (!is.null(raw_pn) && nrow(raw_pn) > 1L) {
      raw_pn <- raw_pn[-1L, , drop = FALSE]
      date_col  <- "Tatsächliches Probenahme-Datum"
      start_col <- "Anfangszeit"
      end_col   <- "Abschlusszeit"
      if (all(c(date_col, start_col, end_col) %in% names(raw_pn))) {
        ext_hms <- function(v) {
          if (inherits(v, "POSIXt")) format(v, "%H:%M:%S") else substring(as.character(v), 12L, 19L)
        }
        prona_df <- raw_pn %>%
          transmute(
            date = as.Date(.data[[date_col]]),
            st_chr = ext_hms(.data[[start_col]]),
            et_chr = ext_hms(.data[[end_col]]),
            start_t = lubridate::ymd_hms(paste(format(date, "%Y-%m-%d"), st_chr), tz = "Europe/Zurich", quiet = TRUE),
            end_t   = lubridate::ymd_hms(paste(format(date, "%Y-%m-%d"), et_chr), tz = "Europe/Zurich", quiet = TRUE)
          ) %>%
          filter(!is.na(date), !is.na(start_t), !is.na(end_t)) %>%
          mutate(
            mid_time = lubridate::with_tz(start_t + (end_t - start_t) / 2, tzone = "UTC")
          ) %>%
          distinct(date, .keep_all = TRUE) %>%
          select(date, mid_time)
      }
    }
  }

  joined_dates <- dates_df %>%
    left_join(prona_df, by = "date")

  missing_mid <- is.na(joined_dates$mid_time)
  if (any(missing_mid)) {
    fallback_mid <- lubridate::with_tz(
      lubridate::ymd_hms(paste(format(joined_dates$date[missing_mid], "%Y-%m-%d"), "12:00:00"),
                         tz = "Europe/Zurich"),
      tzone = "UTC"
    )
    joined_dates$mid_time[missing_mid] <- fallback_mid
    message(sprintf(
      "Note: %d sampling date(s) missing mid_time in Probenahmen workbook; used 12:00 Europe/Zurich fallback for weather lookup (%s).",
      sum(missing_mid),
      paste(format(joined_dates$date[missing_mid], "%Y-%m-%d"), collapse = ", ")
    ))
  }

  if (is.null(weather_csv) || !file.exists(weather_csv)) {
    stop("Weather file not found: ", weather_csv, call. = FALSE)
  }

  weather_dt <- data.table::fread(
    weather_csv,
    select = c("datetime", "air_temp_mean", "air_pressure"),
    showProgress = FALSE
  ) %>%
    as_tibble() %>%
    mutate(
      datetime      = as.POSIXct(datetime, tz = "UTC"),
      air_temp_mean = as.numeric(air_temp_mean),
      air_pressure  = as.numeric(air_pressure)
    ) %>%
    filter(!is.na(datetime), !is.na(air_temp_mean), !is.na(air_pressure)) %>%
    mutate(time = as.numeric(datetime)) %>%
    as.data.table()

  data.table::setkey(weather_dt, time)

  q_dt <- joined_dates %>%
    mutate(time = as.numeric(mid_time)) %>%
    as.data.table()

  matched <- weather_dt[q_dt, on = "time", roll = "nearest"] %>%
    as_tibble() %>%
    transmute(
      date               = format_iso_date(date),
      mid_time_utc       = mid_time,
      weather_dt_utc     = datetime,
      time_gap_min       = round(abs(as.numeric(difftime(datetime, mid_time, units = "mins"))), 1),
      air_temp_C         = air_temp_mean,
      air_pressure_hPa   = air_pressure,
      air_temp_K         = air_temp_mean + 273.15,
      air_pressure_Pa    = air_pressure * 100,
      rho_air_mol_m3     = air_pressure_Pa / (8.31446 * air_temp_K)
    )

  matched
}

# --- 3. Stage-2 gasfluxes kappa.max Execution ---------------------------------

#' Fit linear, robust linear & HMR N2O fluxes via `gasfluxes` and apply `kappa.max`
#'
#' @param bag_means_df Output `$bag_means` from `calculate_multi_day_fluxes()`.
#' @param emissions_linear_df Output `$emissions` from `calculate_multi_day_fluxes()` (`ppm/min` slopes).
#' @param weather_df Output from `load_sampling_weather()`.
#' @param mdf_small_nmol Detectable flux threshold for small chambers (`nmol m^-2 s^-1`).
#' @param mdf_large_nmol Detectable flux threshold for large chambers (`nmol m^-2 s^-1`).
run_stage2_n2o_fluxes <- function(
    bag_means_df,
    emissions_linear_df,
    weather_df,
    mdf_small_nmol,
    mdf_large_nmol,
    radius_m = 0.30,
    height_small_m = 0.35,
    height_large_m = 0.65,
    t_meas_sec = max(TIME_POINTS$time_min) * 60
) {
  area_m2 <- pi * radius_m^2

  gf_input <- bag_means_df %>%
    filter(valid_bag_perm, !is.na(N2O_dry), !is.na(time_min)) %>%
    mutate(date = format_iso_date(date), id_lysi = as.integer(id_lysi)) %>%
    left_join(weather_df %>% select(date, rho_air_mol_m3, air_temp_C, air_pressure_hPa), by = "date") %>%
    group_by(date, id_lysi) %>%
    filter(n() >= 3L, dplyr::n_distinct(time_min) >= 3L) %>%
    ungroup() %>%
    mutate(
      height_m   = if_else(chamber_size == "large", height_large_m, height_small_m),
      V          = area_m2 * height_m,
      A          = area_m2,
      # Use hours for gasfluxes() so default HMR starting value k_HMR = log(1.5) is on natural scale
      time_hr    = time_min / 60,
      # Convert ppm (= 1000 nmol/mol) * mol/m^3 -> nmol N2O / m^3 headspace
      C_nmol_m3  = (N2O_dry * 1000) * rho_air_mol_m3,
      flux_id    = paste(date, id_lysi, sep = "_")
    )

  if (nrow(gf_input) == 0L) {
    stop("No valid >=3-bag chamber-runs available for Stage-2 gasfluxes modeling.", call. = FALSE)
  }

  id_meta <- gf_input %>%
    distinct(flux_id, date, id_lysi, chamber_size, height_m, rho_air_mol_m3, air_temp_C, air_pressure_hPa)

  gf_dt <- data.table::as.data.table(gf_input %>% select(flux_id, time_hr, C_nmol_m3, V, A))

  gf_raw <- suppressWarnings(suppressMessages(
    gasfluxes::gasfluxes(
      dat     = gf_dt,
      .id     = "flux_id",
      .V      = "V",
      .A      = "A",
      .times  = "time_hr",
      .C      = "C_nmol_m3",
      methods = c("linear", "robust linear", "HMR"),
      plot    = FALSE,
      verbose = FALSE
    )
  ))

  gf_with_size <- merge(
    gf_raw,
    data.table::as.data.table(id_meta),
    by = "flux_id", all.x = TRUE
  )

  # Apply selectfluxes("kappa.max") per chamber size in matching hourly units,
  # then convert fluxes (nmol m^-2 h^-1 -> nmol m^-2 s^-1) and kappa (h^-1 -> s^-1)
  selected_parts <- list()
  t_meas_hr <- t_meas_sec / 3600
  for (sz in intersect(c("small", "large"), unique(gf_with_size$chamber_size))) {
    f_det <- if (sz == "large") mdf_large_nmol else mdf_small_nmol
    sub_dt <- data.table::copy(gf_with_size[chamber_size == sz])
    sel_dt <- suppressWarnings(
      gasfluxes::selectfluxes(
        sub_dt,
        select   = "kappa.max",
        f.detect = f_det * 3600,
        t.meas   = t_meas_hr
      )
    )
    sel_dt[, f_detect_used := f_det]
    selected_parts[[sz]] <- as_tibble(sel_dt)
  }

  gf_selected <- bind_rows(selected_parts) %>%
    transmute(
      date              = as.character(date),
      id_lysi           = as.integer(id_lysi),
      chamber_size      = as.character(chamber_size),
      height_m          = as.numeric(height_m),
      rho_air_mol_m3    = as.numeric(rho_air_mol_m3),
      air_temp_C        = as.numeric(air_temp_C),
      air_pressure_hPa  = as.numeric(air_pressure_hPa),
      f_detect_nmol     = as.numeric(f_detect_used),
      N2O_linear_nmol   = as.numeric(linear.f0) / 3600,
      N2O_linear_se     = as.numeric(linear.f0.se) / 3600,
      N2O_rlin_nmol     = as.numeric(robust.linear.f0) / 3600,
      N2O_hmr_nmol      = as.numeric(HMR.f0) / 3600,
      HMR_kappa         = as.numeric(HMR.kappa) / 3600,
      kappa_max         = as.numeric(kappa.max) / 3600,
      N2O_kappamax_nmol = as.numeric(flux) / 3600,
      N2O_kappamax_se   = as.numeric(flux.se) / 3600,
      method_selected   = as.character(method),
      HMR_diagnostics   = as.character(HMR.diagnostics)
    )

  # Join physical chamber sealing / CO2 integrity check from linear engine
  lin_meta <- emissions_linear_df %>%
    mutate(date = format_iso_date(date), id_lysi = as.integer(id_lysi)) %>%
    select(date, id_lysi, nr_bags, CO2_flux_ppm_min = CO2_flux, r2_CO2, r2_N2O, r2_CH4)

  gf_selected %>%
    left_join(lin_meta, by = c("date", "id_lysi")) %>%
    mutate(
      CO2_flux_umol = (CO2_flux_ppm_min / 60) * height_m * rho_air_mol_m3,
      co2_intact    = !is.na(nr_bags) & nr_bags >= 3 &
                      !is.na(r2_CO2) & r2_CO2 > 0.90 &
                      !is.na(CO2_flux_ppm_min) & CO2_flux_ppm_min > 0
    ) %>%
    arrange(date, id_lysi)
}
