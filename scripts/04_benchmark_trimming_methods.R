#!/usr/bin/env Rscript
# ==============================================================================
# scripts/04_benchmark_trimming_methods.R — Empirical & Theoretical Manuscript Benchmark
# ==============================================================================
# Evaluates across all 79 measurement days (2,499 chamber-runs, 2.47M Picarro
# readings) whether symmetric concentration-domain value trimming
# (`mean(C, trim = 0.30..0.40)`) is equivalent to causal time-domain lag trimming.
#
# Outputs 3 publication-ready tables into ./sandbox_out/audit/:
#   1. manuscript_table1_gui_intervention_anatomy.csv
#   2. manuscript_table2_bag_order_stat_bias.csv
#   3. manuscript_table3_flux_method_comparison.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(data.table)
  library(tibble)
})

source("R/config.R")
source("R/io_safe.R")
source("R/settings_schema.R")

fast_ols_slope <- function(t_vec, conc_vec) {
  ok <- !is.na(t_vec) & !is.na(conc_vec)
  x  <- t_vec[ok]
  y  <- conc_vec[ok]
  if (length(x) < 3L || length(unique(x)) < 3L) return(NA_real_)
  dx <- x - mean(x)
  dy <- y - mean(y)
  sum(dx * dy) / sum(dx * dx)
}

run_trimming_benchmark <- function(paths = resolve_paths(mode = "sandbox")) {
  t0 <- proc.time()
  message("=== 04_benchmark_trimming_methods.R ===")
  dir.create(paths$audit_dir, recursive = TRUE, showWarnings = FALSE)

  sync_daily_rds_cache(paths$monolithic_rds, paths$daily_rds_dir)
  avail_chr <- format_iso_date(sort(list_available_dates(paths$daily_rds_dir)))
  gui_src   <- read_gui_settings(paths$source_gui_csv)

  # --- Table 1: Anatomy of manual GUI.csv interventions -----------------------
  total_chambers <- 0L
  for (d_chr in avail_chr) {
    b <- load_day_data(d_chr, paths$daily_rds_dir)
    total_chambers <- total_chambers + length(unique(as.integer(b$labview_data_processed$chamber_id)))
  }

  gui_cls <- gui_src %>%
    mutate(
      has_bag_swap  = !(bag_pos1 == 1L & bag_pos2 == 2L & bag_pos3 == 3L & bag_pos4 == 4L),
      n_excl_bags   = exclude_b1 + exclude_b2 + exclude_b3 + exclude_b4,
      has_bag_excl  = !reject_chamber & n_excl_bags > 0L,
      has_fine_trim = ((cut_h1 != DEFAULT_CUT_HEAD | cut_t1 != DEFAULT_CUT_TAIL) & !exclude_b1) |
                      ((cut_h2 != DEFAULT_CUT_HEAD | cut_t2 != DEFAULT_CUT_TAIL) & !exclude_b2) |
                      ((cut_h3 != DEFAULT_CUT_HEAD | cut_t3 != DEFAULT_CUT_TAIL) & !exclude_b3) |
                      ((cut_h4 != DEFAULT_CUT_HEAD | cut_t4 != DEFAULT_CUT_TAIL) & !exclude_b4)
    )

  table1 <- tibble(
    category = c(
      "Total chamber-runs in prepared dataset",
      "Total customized rows in GUI.csv",
      "Partial bag exclusions (1-3 bags excluded)",
      "Whole chamber rejected (all 4 bags excluded)",
      "Bag/tubing order swapped (bag_pos != 1:4)",
      "Any fine head/tail trim tweaked (not excluded)",
      "ONLY fine head/tail trim tweaked (no swap, no exclusion)",
      "Saved in GUI.csv with unmodified defaults (40s/0s, 1-2-3-4)"
    ),
    count = c(
      total_chambers,
      nrow(gui_cls),
      sum(gui_cls$has_bag_excl),
      sum(gui_cls$reject_chamber),
      sum(gui_cls$has_bag_swap),
      sum(gui_cls$has_fine_trim),
      sum(gui_cls$has_fine_trim & !gui_cls$has_bag_swap & gui_cls$n_excl_bags == 0L & !gui_cls$reject_chamber),
      sum(!gui_cls$has_fine_trim & !gui_cls$has_bag_swap & gui_cls$n_excl_bags == 0L & !gui_cls$reject_chamber)
    )
  ) %>%
    mutate(pct_of_all_chambers = round(100 * count / total_chambers, 2))

  write_csv_atomic(table1, file.path(paths$audit_dir, "manuscript_table1_gui_intervention_anatomy.csv"))

  # --- Per-bag estimator extraction across all 79 days ------------------------
  tp_vec <- TIME_POINTS$time_min
  bag_est <- purrr::map_dfr(avail_chr, function(d_chr) {
    b <- load_day_data(d_chr, paths$daily_rds_dir)
    lv <- as_tibble(b$labview_data_processed) %>%
      mutate(
        chamber_id      = as.integer(chamber_id),
        original_bag_nr = as.integer(bag_nr),
        dur_s           = coalesce(as.numeric(measurement_duration_min) * 60, as.numeric(DEFAULT_DURATION_S))
      )
    pi_dt <- as.data.table(b$picarro_data_filtered)
    pi_dt[, `:=`(p_ts = as.numeric(date), t1 = as.numeric(date), t2 = as.numeric(date))]
    setkey(pi_dt, t1, t2)

    gd <- gui_src %>% filter(date == d_chr) %>% group_by(id_lysi) %>% slice_tail(n = 1L) %>% ungroup()
    lv_r <- lv %>%
      left_join(gd, by = c("chamber_id" = "id_lysi")) %>%
      mutate(
        cut_h = case_when(
          original_bag_nr == 1L ~ coalesce(cut_h1, as.numeric(DEFAULT_CUT_HEAD)),
          original_bag_nr == 2L ~ coalesce(cut_h2, as.numeric(DEFAULT_CUT_HEAD)),
          original_bag_nr == 3L ~ coalesce(cut_h3, as.numeric(DEFAULT_CUT_HEAD)),
          TRUE                  ~ coalesce(cut_h4, as.numeric(DEFAULT_CUT_HEAD))
        ),
        cut_t = case_when(
          original_bag_nr == 1L ~ coalesce(cut_t1, as.numeric(DEFAULT_CUT_TAIL)),
          original_bag_nr == 2L ~ coalesce(cut_t2, as.numeric(DEFAULT_CUT_TAIL)),
          original_bag_nr == 3L ~ coalesce(cut_t3, as.numeric(DEFAULT_CUT_TAIL)),
          TRUE                  ~ coalesce(cut_t4, as.numeric(DEFAULT_CUT_TAIL))
        ),
        excl_flag = case_when(
          original_bag_nr == 1L ~ coalesce(exclude_b1, FALSE),
          original_bag_nr == 2L ~ coalesce(exclude_b2, FALSE),
          original_bag_nr == 3L ~ coalesce(exclude_b3, FALSE),
          TRUE                  ~ coalesce(exclude_b4, FALSE)
        ) | coalesce(reject_chamber, FALSE),
        bag_mapped = case_when(
          original_bag_nr == 1L ~ coalesce(bag_pos1, 1L),
          original_bag_nr == 2L ~ coalesce(bag_pos2, 2L),
          original_bag_nr == 3L ~ coalesce(bag_pos3, 3L),
          TRUE                  ~ coalesce(bag_pos4, 4L)
        ),
        t_start = as.numeric(datetime_measurement) - dur_s,
        t_end   = as.numeric(datetime_measurement),
        row_id  = row_number()
      )

    ov <- foverlaps(
      data.table(row_id = lv_r$row_id, t1 = lv_r$t_start, t2 = lv_r$t_end),
      pi_dt, by.x = c("t1", "t2"), by.y = c("t1", "t2"), nomatch = NULL
    )
    if (nrow(ov) == 0L) return(NULL)

    meta_dt <- as.data.table(lv_r %>% select(row_id, chamber_id, original_bag_nr, bag_mapped, dur_s, t_start, t_end, cut_h, cut_t, excl_flag))
    ov <- meta_dt[ov, on = "row_id"]
    ov[, `:=`(rel_s = p_ts - t_start, rem_s = t_end - p_ts)]

    agg <- ov[, {
      km <- (!excl_flag[1]) & (cut_h[1] + cut_t[1] < dur_s[1]) & (rel_s >= cut_h[1]) & (rem_s >= cut_t[1])
      k4 <- rel_s >= DEFAULT_CUT_HEAD
      k6 <- (rel_s >= PLATEAU_CUT_HEAD) & (rem_s >= PLATEAU_CUT_TAIL)
      list(
        chamber_id      = chamber_id[1],
        original_bag_nr = original_bag_nr[1],
        bag_mapped      = bag_mapped[1],
        cut_h           = cut_h[1],
        cut_t           = cut_t[1],
        excl_flag       = excl_flag[1],
        CO2_sd_plat     = if (sum(k6) >= MIN_POINTS_PER_BAG) sd(CO2[k6], na.rm = TRUE) else NA_real_,
        N2O_sd_plat_ppb = if (sum(k6) >= MIN_POINTS_PER_BAG) sd(N2O_dry[k6], na.rm = TRUE) * 1000 else NA_real_,
        CO2_man         = if (sum(km) >= MIN_POINTS_PER_BAG) mean(CO2[km], na.rm = TRUE) else NA_real_,
        CO2_raw_0_180   = mean(CO2, na.rm = TRUE),
        CO2_time_40_180 = if (sum(k4) >= MIN_POINTS_PER_BAG) mean(CO2[k4], na.rm = TRUE) else NA_real_,
        CO2_time_60_175 = if (sum(k6) >= MIN_POINTS_PER_BAG) mean(CO2[k6], na.rm = TRUE) else NA_real_,
        CO2_vtrim_30    = mean(CO2, trim = 0.30, na.rm = TRUE),
        CO2_vtrim_35    = mean(CO2, trim = 0.35, na.rm = TRUE),
        CO2_vtrim_40    = mean(CO2, trim = 0.40, na.rm = TRUE),
        CO2_vmedian     = median(CO2, na.rm = TRUE),
        N2O_man         = if (sum(km) >= MIN_POINTS_PER_BAG) mean(N2O_dry[km], na.rm = TRUE) else NA_real_,
        N2O_raw_0_180   = mean(N2O_dry, na.rm = TRUE),
        N2O_time_40_180 = if (sum(k4) >= MIN_POINTS_PER_BAG) mean(N2O_dry[k4], na.rm = TRUE) else NA_real_,
        N2O_time_60_175 = if (sum(k6) >= MIN_POINTS_PER_BAG) mean(N2O_dry[k6], na.rm = TRUE) else NA_real_,
        N2O_vtrim_30    = mean(N2O_dry, trim = 0.30, na.rm = TRUE),
        N2O_vtrim_35    = mean(N2O_dry, trim = 0.35, na.rm = TRUE),
        N2O_vtrim_40    = mean(N2O_dry, trim = 0.40, na.rm = TRUE),
        N2O_vmedian     = median(N2O_dry, na.rm = TRUE)
      )
    }, by = row_id]
    agg[, date := d_chr]
    as_tibble(agg)
  })

  # --- Table 2: Order-statistics asymmetric carryover bias by bag position ----
  b_clean <- bag_est %>%
    filter(
      !excl_flag, cut_h == DEFAULT_CUT_HEAD, cut_t == DEFAULT_CUT_TAIL,
      bag_mapped == original_bag_nr, !is.na(CO2_time_60_175)
    )

  table2 <- b_clean %>%
    group_by(original_bag_nr) %>%
    summarise(
      n_bags                    = n(),
      median_plateau_sd_CO2_ppm = round(median(CO2_sd_plat, na.rm = TRUE), 3),
      median_plateau_sd_N2O_ppb = round(median(N2O_sd_plat_ppb, na.rm = TRUE), 3),
      CO2_vtrim35_minus_60_175_ppm = round(mean(CO2_vtrim_35 - CO2_time_60_175, na.rm = TRUE), 4),
      CO2_vtrim30_minus_60_175_ppm = round(mean(CO2_vtrim_30 - CO2_time_60_175, na.rm = TRUE), 4),
      N2O_vtrim35_minus_60_175_ppb = round(mean((N2O_vtrim_35 - N2O_time_60_175) * 1000, na.rm = TRUE), 4),
      N2O_vtrim30_minus_60_175_ppb = round(mean((N2O_vtrim_30 - N2O_time_60_175) * 1000, na.rm = TRUE), 4),
      .groups = "drop"
    )

  write_csv_atomic(table2, file.path(paths$audit_dir, "manuscript_table2_bag_order_stat_bias.csv"))

  # --- Table 3: Chamber-level flux comparison across Subsets A-E --------------
  dt_b <- as.data.table(bag_est)
  methods <- c("raw_0_180", "time_40_180", "time_60_175", "vtrim_30", "vtrim_35", "vtrim_40", "vmedian")

  fc <- dt_b[, {
    tm <- .SD$bag_mapped %>% { tp_vec[.] }
    ta <- .SD$original_bag_nr %>% { tp_vec[.] }
    vp <- length(unique(.SD$bag_mapped)) == length(.SD$bag_mapped)

    out <- list(
      has_swap = any(.SD$bag_mapped != .SD$original_bag_nr),
      has_excl = any(.SD$excl_flag),
      has_fine = any((.SD$cut_h != DEFAULT_CUT_HEAD | .SD$cut_t != DEFAULT_CUT_TAIL) & !.SD$excl_flag),
      CO2_man  = if (vp) fast_ols_slope(tm, .SD$CO2_man) else NA_real_,
      N2O_man  = if (vp) fast_ols_slope(tm, .SD$N2O_man) else NA_real_
    )
    for (m in methods) {
      c_col <- .SD[[paste0("CO2_", m)]]
      n_col <- .SD[[paste0("N2O_", m)]]
      out[[paste0("CO2_", m)]]         <- fast_ols_slope(ta, c_col)
      out[[paste0("N2O_", m)]]         <- fast_ols_slope(ta, n_col)
      out[[paste0("CO2_", m, "_iso")]] <- if (vp) fast_ols_slope(tm, ifelse(is.na(.SD$CO2_man), NA_real_, c_col)) else NA_real_
      out[[paste0("N2O_", m, "_iso")]] <- if (vp) fast_ols_slope(tm, ifelse(is.na(.SD$N2O_man), NA_real_, n_col)) else NA_real_
    }
    out
  }, by = .(date, chamber_id)] %>%
    as_tibble() %>%
    filter(!is.na(CO2_man), !is.na(N2O_man))

  score_subset <- function(df, subset_name, suffix = "") {
    purrr::map_dfr(methods, function(m) {
      c_est <- df[[paste0("CO2_", m, suffix)]]
      n_est <- df[[paste0("N2O_", m, suffix)]]
      dc <- c_est - df$CO2_man
      dn <- (n_est - df$N2O_man) * 1000
      tibble(
        subset       = subset_name,
        n_chambers   = nrow(df),
        method       = m,
        CO2_R2       = round(cor(c_est, df$CO2_man, use = "complete.obs")^2, 4),
        CO2_bias_pct = round(100 * mean(dc, na.rm = TRUE) / mean(abs(df$CO2_man), na.rm = TRUE), 3),
        CO2_MAE      = round(mean(abs(dc), na.rm = TRUE), 4),
        CO2_RMSE     = round(sqrt(mean(dc^2, na.rm = TRUE)), 4),
        N2O_R2       = round(cor(n_est, df$N2O_man, use = "complete.obs")^2, 4),
        N2O_bias_pct = round(100 * mean(n_est - df$N2O_man, na.rm = TRUE) / mean(abs(df$N2O_man), na.rm = TRUE), 3),
        N2O_MAE_ppb  = round(mean(abs(dn), na.rm = TRUE), 4),
        N2O_RMSE_ppb = round(sqrt(mean(dn^2, na.rm = TRUE)), 4)
      )
    })
  }

  table3 <- bind_rows(
    score_subset(fc %>% filter(has_fine, !has_swap, !has_excl), "A_Fine_Trim_Only"),
    score_subset(fc %>% filter(!has_swap, !has_excl),           "B_Intact_4_Bag_Chambers"),
    score_subset(fc %>% filter(has_swap | has_excl),            "C_Leaks_Or_Swaps"),
    score_subset(fc,                                            "D_All_Chambers_Unassisted"),
    score_subset(fc,                                            "E_All_Chambers_Pure_Lag_Isolated", suffix = "_iso")
  )

  write_csv_atomic(table3, file.path(paths$audit_dir, "manuscript_table3_flux_method_comparison.csv"))

  dt <- (proc.time() - t0)[["elapsed"]]
  message(sprintf("Benchmark completed in %.2f s. Manuscript tables saved to %s", dt, paths$audit_dir))
  cat("\n--- Table 1: GUI Intervention Anatomy ---\n")
  print(as.data.frame(table1), row.names = FALSE)
  cat("\n--- Table 2: Order-Stat Bias by Bag ---\n")
  print(as.data.frame(table2), row.names = FALSE)
  cat("\n--- Table 3 (Subsets A & E highlight) ---\n")
  print(as.data.frame(table3 %>% filter(subset %in% c("A_Fine_Trim_Only", "E_All_Chambers_Pure_Lag_Isolated"))), row.names = FALSE)

  invisible(list(table1 = table1, table2 = table2, table3 = table3))
}

if (sys.nframe() == 0L) {
  run_trimming_benchmark()
}
