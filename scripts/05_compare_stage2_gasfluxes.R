#!/usr/bin/env Rscript
# ==============================================================================
# scripts/05_compare_stage2_gasfluxes.R — Stage-2 MDF & gasfluxes Benchmark
# ==============================================================================
# Evaluates across all 79 measurement days (32 lysimeters):
#   1. Exact MDF discrepancy from the (n - 1) SE bug + height/z_crit updates.
#   2. "Donut censoring" impact of rejecting intact (CO2 R2 > 0.90) chambers
#      solely because N2O R2 <= 0.90.
#   3. Linear vs gasfluxes("kappa.max") curvature correction with Corrected MDF
#      vs Buggy LOD on chamber-level N2O fluxes and trapezoidal cumulative
#      N2O-N budgets (kg N ha^-1).
#
# Strictly read-only against server files; writes all outputs to ./sandbox_out/.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(readxl)
  library(lubridate)
  library(data.table)
  library(tibble)
  library(gasfluxes)
})

source("R/config.R")
source("R/io_safe.R")
source("R/settings_schema.R")
source("R/flux_engine.R")
source("R/stage2_gasfluxes.R")

# Convert nmol N2O m^-2 s^-1 -> kg N2O-N ha^-1 day^-1:
# nmol/m2/s * (28.0134 g N / mol N2O) * 1e-9 mol/nmol * 1e-3 kg/g * 86400 s/day * 10000 m2/ha
NMOL_N2O_M2_S_TO_KG_N_HA_DAY <- 28.0134e-12 * 86400 * 10000

trapezoid_cum_kg_ha <- function(dates, flux_nmol) {
  ok <- !is.na(dates) & !is.na(flux_nmol)
  if (sum(ok) < 2L) return(NA_real_)
  d <- sort(as.Date(dates[ok]))
  ord <- order(as.Date(dates[ok]))
  f <- flux_nmol[ok][ord] * NMOL_N2O_M2_S_TO_KG_N_HA_DAY
  dt_days <- as.numeric(diff(d))
  sum(((head(f, -1L) + tail(f, -1L)) / 2) * dt_days)
}

run_stage2_comparison <- function(paths = resolve_paths(mode = "sandbox")) {
  t0 <- proc.time()
  message("=== 05_compare_stage2_gasfluxes.R [mode=sandbox] ===")
  dir.create(paths$audit_dir, recursive = TRUE, showWarnings = FALSE)

  if (file.exists(paths$monolithic_rds)) {
    sync_daily_rds_cache(paths$monolithic_rds, paths$daily_rds_dir)
  }

  avail <- list_available_dates(paths$daily_rds_dir)
  gui_src <- read_gui_settings(paths$source_gui_csv)
  ch_lookup <- read_chamber_size_lookup(paths$probenahmen_xlsx)

  # Stage 1: QC'd 4-bag concentrations + linear slopes (drop the 2 legacy bad-perm rows)
  s1 <- suppressWarnings(
    calculate_multi_day_fluxes(
      dates                 = avail,
      daily_dir             = paths$daily_rds_dir,
      settings_db           = gui_src,
      chamber_size_lookup   = ch_lookup,
      drop_invalid_bag_perm = TRUE
    )
  )

  weather_csv <- file.path(dirname(paths$source_emissions_csv), "weather.csv")
  weather_df <- load_sampling_weather(avail, paths$probenahmen_xlsx, weather_csv)

  # --- Table 1: MDF Formula Comparison ----------------------------------------
  mdf_buggy_legacy <- compute_flux_mdf(
    height_small_m = 0.30, height_large_m = 0.60,
    air_density_mol_m3 = 40.81, z_crit = 1.645, buggy_n_minus_1 = TRUE
  ) %>% mutate(spec = "1_Legacy_Buggy_Nminus1_h0.30_z1.645")

  mdf_fixed_1tail <- compute_flux_mdf(
    height_small_m = 0.35, height_large_m = 0.65,
    air_density_mol_m3 = 40.81, z_crit = 1.645, buggy_n_minus_1 = FALSE
  ) %>% mutate(spec = "2_Fixed_SE_ActualH_0.35_z1.645")

  mdf_fixed_2tail <- compute_flux_mdf(
    height_small_m = 0.35, height_large_m = 0.65,
    air_density_mol_m3 = 40.81, z_crit = stats::qnorm(0.975), buggy_n_minus_1 = FALSE
  ) %>% mutate(spec = "3_Standard_Huppi_FixedSE_ActualH_z1.96")

  mdf_table <- bind_rows(mdf_buggy_legacy, mdf_fixed_1tail, mdf_fixed_2tail) %>%
    select(spec, chamber_size, height_m, se_slope_ppb_s, z_crit, mdf_nmol_m2_s, mdf_mgN_m2_day, buggy_n_minus_1)

  write_csv_atomic(mdf_table, file.path(paths$audit_dir, "stage2_mdf_comparison.csv"))

  lod_bug_small <- mdf_buggy_legacy$mdf_nmol_m2_s[mdf_buggy_legacy$chamber_size == "small"]
  lod_bug_large <- mdf_buggy_legacy$mdf_nmol_m2_s[mdf_buggy_legacy$chamber_size == "large"]
  mdf_ok_small  <- mdf_fixed_2tail$mdf_nmol_m2_s[mdf_fixed_2tail$chamber_size == "small"]
  mdf_ok_large  <- mdf_fixed_2tail$mdf_nmol_m2_s[mdf_fixed_2tail$chamber_size == "large"]

  # --- Stage 2 runs: Corrected MDF (z=1.96) vs Buggy LOD ----------------------
  st2_correct <- run_stage2_n2o_fluxes(
    bag_means_df        = s1$bag_means,
    emissions_linear_df = s1$emissions,
    weather_df          = weather_df,
    mdf_small_nmol      = mdf_ok_small,
    mdf_large_nmol      = mdf_ok_large
  )

  st2_buggy_lod <- run_stage2_n2o_fluxes(
    bag_means_df        = s1$bag_means,
    emissions_linear_df = s1$emissions,
    weather_df          = weather_df,
    mdf_small_nmol      = lod_bug_small,
    mdf_large_nmol      = lod_bug_large
  )

  write_csv_atomic(st2_correct, file.path(dirname(paths$emissions_csv), "emissions_stage2_gasfluxes.csv"))

  # Build long 4-pipeline comparison table
  comp <- st2_correct %>%
    select(
      date, id_lysi, chamber_size, nr_bags, r2_CO2, r2_N2O, co2_intact,
      N2O_linear_nmol,
      N2O_kappamax_ok_nmol = N2O_kappamax_nmol,
      method_ok            = method_selected
    ) %>%
    left_join(
      st2_buggy_lod %>%
        select(
          date, id_lysi,
          N2O_kappamax_bug_nmol = N2O_kappamax_nmol,
          method_bug            = method_selected
        ),
      by = c("date", "id_lysi")
    ) %>%
    mutate(
      lod_bug_thresh = if_else(chamber_size == "large", lod_bug_large, lod_bug_small),
      acc_P1 = co2_intact & ((abs(N2O_linear_nmol) <= lod_bug_thresh) | (!is.na(r2_N2O) & r2_N2O > 0.90)),
      acc_P2 = co2_intact,
      acc_P3 = co2_intact,
      acc_P4 = co2_intact,
      flux_P1 = if_else(acc_P1, N2O_linear_nmol, NA_real_),
      flux_P2 = if_else(acc_P2, N2O_linear_nmol, NA_real_),
      flux_P3 = if_else(acc_P3, N2O_kappamax_ok_nmol, NA_real_),
      flux_P4 = if_else(acc_P4, N2O_kappamax_bug_nmol, NA_real_)
    )

  # --- Table 2: Pipeline Summary across all 2,483 valid chamber-runs ----------
  n_total <- nrow(comp)
  n_co2_ok <- sum(comp$co2_intact)

  pipe_summary <- tibble(
    pipeline = c(
      "P1_Legacy_Linear_DonutQC",
      "P2_Linear_CO2Gated_NoDonut",
      "P3_Gasfluxes_kappaMax_CorrectMDF",
      "P4_Gasfluxes_kappaMax_BuggyLOD"
    ),
    chambers_total    = n_total,
    chambers_accepted = c(sum(comp$acc_P1), sum(comp$acc_P2), sum(comp$acc_P3), sum(comp$acc_P4)),
    chambers_rejected_despite_CO2_OK = n_co2_ok - c(sum(comp$acc_P1), sum(comp$acc_P2), sum(comp$acc_P3), sum(comp$acc_P4)),
    n_HMR_selected_intact = c(
      0L,
      0L,
      sum(comp$co2_intact & comp$method_ok == "HMR"),
      sum(comp$co2_intact & comp$method_bug == "HMR")
    ),
    pct_HMR_of_intact = round(100 * n_HMR_selected_intact / n_co2_ok, 2),
    mean_accepted_N2O_nmol = round(c(
      mean(comp$flux_P1, na.rm = TRUE),
      mean(comp$flux_P2, na.rm = TRUE),
      mean(comp$flux_P3, na.rm = TRUE),
      mean(comp$flux_P4, na.rm = TRUE)
    ), 4),
    max_accepted_N2O_nmol = round(c(
      max(comp$flux_P1, na.rm = TRUE),
      max(comp$flux_P2, na.rm = TRUE),
      max(comp$flux_P3, na.rm = TRUE),
      max(comp$flux_P4, na.rm = TRUE)
    ), 3)
  )

  write_csv_atomic(pipe_summary, file.path(paths$audit_dir, "stage2_pipeline_summary.csv"))

  # --- Table 3: Cumulative N2O-N (kg N ha^-1) by Lysimeter & Treatment --------
  cum_by_lysi <- comp %>%
    group_by(id_lysi) %>%
    summarise(
      cum_P1_kgN_ha = trapezoid_cum_kg_ha(date, flux_P1),
      cum_P2_kgN_ha = trapezoid_cum_kg_ha(date, flux_P2),
      cum_P3_kgN_ha = trapezoid_cum_kg_ha(date, flux_P3),
      cum_P4_kgN_ha = trapezoid_cum_kg_ha(date, flux_P4),
      .groups = "drop"
    ) %>%
    left_join(LYSI_METADATA, by = c("id_lysi" = "chamber_id"))

  cum_summary <- cum_by_lysi %>%
    pivot_longer(
      cols = starts_with("cum_"),
      names_to = "pipeline_col",
      values_to = "cum_N2O_kgN_ha"
    ) %>%
    mutate(
      pipeline = recode(
        pipeline_col,
        cum_P1_kgN_ha = "P1_Legacy_Linear_DonutQC",
        cum_P2_kgN_ha = "P2_Linear_CO2Gated_NoDonut",
        cum_P3_kgN_ha = "P3_Gasfluxes_kappaMax_CorrectMDF",
        cum_P4_kgN_ha = "P4_Gasfluxes_kappaMax_BuggyLOD"
      )
    ) %>%
    group_by(soil_type, treatment, pipeline) %>%
    summarise(
      n_lysi = n(),
      mean_kgN_ha = round(mean(cum_N2O_kgN_ha, na.rm = TRUE), 3),
      sd_kgN_ha   = round(sd(cum_N2O_kgN_ha, na.rm = TRUE), 3),
      .groups = "drop"
    ) %>%
    pivot_wider(
      id_cols     = c(soil_type, treatment, n_lysi),
      names_from  = pipeline,
      values_from = c(mean_kgN_ha, sd_kgN_ha)
    ) %>%
    arrange(soil_type, treatment)

  write_csv_atomic(cum_summary, file.path(paths$audit_dir, "stage2_cumulative_N2O_by_treatment.csv"))

  # Also report overall grand mean across all 32 lysimeters for concise interpretation
  grand_means <- cum_by_lysi %>%
    summarise(across(starts_with("cum_"), ~ round(mean(.x, na.rm = TRUE), 3)))

  dt <- (proc.time() - t0)[["elapsed"]]
  message(sprintf("Stage-2 comparison completed in %.2f s.", dt))
  cat("\n=== 1. MDF Formula Comparison ===\n")
  print(as.data.frame(mdf_table), digits = 4, row.names = FALSE)
  cat("\n=== 2. 4-Pipeline Selection & Mean Flux Summary ===\n")
  print(as.data.frame(pipe_summary), row.names = FALSE)
  cat("\n=== 3. Cumulative N2O-N (kg N ha^-1, Aug 2025 - Nov 2026) Grand Mean Across 32 Lysimeters ===\n")
  print(as.data.frame(grand_means), row.names = FALSE)
  cat("\n=== 4. Cumulative N2O-N by Soil x Treatment (mean_kgN_ha) ===\n")
  print(as.data.frame(cum_summary %>% select(soil_type, treatment, starts_with("mean_"))), row.names = FALSE)

  invisible(list(mdf = mdf_table, summary = pipe_summary, cum_by_lysi = cum_by_lysi, cum_summary = cum_summary, comp = comp))
}

if (sys.nframe() == 0L) {
  run_stage2_comparison()
}
