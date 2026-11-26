#!/usr/bin/env Rscript
# ==============================================================================
# scripts/03_audit_production.R — Read-Only Integrity Audit vs Live Server DB
# ==============================================================================
# Compares a deterministic rebuild (in ./sandbox_out/) against the live
# read-only production files (05_Database_Aug25/emissions.csv & emissions_qc.csv)
# and GUI.csv without modifying any file on the Agroscope network drive.
#
# Writes structured audit reports to ./sandbox_out/audit/.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
})

source("R/config.R")
source("R/io_safe.R")
source("R/settings_schema.R")
source("R/flux_engine.R")

run_production_audit <- function(paths = resolve_paths(mode = "sandbox")) {
  message("=== 03_audit_production.R (Strictly Read-Only Against Server) ===")
  dir.create(paths$audit_dir, recursive = TRUE, showWarnings = FALSE)

  if (!file.exists(paths$source_emissions_csv) || !file.exists(paths$source_gui_csv)) {
    stop("Production source files not reachable under: ", paths$data_root, call. = FALSE)
  }

  # Sync daily RDS cache & recompute all RDS dates deterministically using live GUI.csv
  sync_daily_rds_cache(paths$monolithic_rds, paths$daily_rds_dir)
  avail <- list_available_dates(paths$daily_rds_dir)
  gui_src <- read_gui_settings(paths$source_gui_csv)
  ch_lookup <- read_chamber_size_lookup(paths$probenahmen_xlsx)

  rebuilt <- suppressWarnings(
    calculate_multi_day_fluxes(
      dates               = avail,
      daily_dir           = paths$daily_rds_dir,
      settings_db         = gui_src,
      chamber_size_lookup = ch_lookup
    )
  )$emissions %>%
    mutate(date = as.character(date), id_lysi = as.integer(id_lysi))

  prod_emi <- readr::read_csv(paths$source_emissions_csv, show_col_types = FALSE) %>%
    mutate(date = format_iso_date(date), id_lysi = as.integer(id_lysi))

  prod_qc <- if (file.exists(paths$source_emissions_qc)) {
    readr::read_csv(paths$source_emissions_qc, show_col_types = FALSE) %>%
      mutate(date = format_iso_date(date), id_lysi = as.integer(id_lysi)) %>%
      select(id_lysi, date, n2o_qc_flag, quality_flag)
  } else {
    tibble(id_lysi = integer(), date = character(), n2o_qc_flag = character(), quality_flag = numeric())
  }

  # 1. GUI Anomalies (Bug C: invalid bag_pos permutations, e.g. 1,2,3,2)
  gui_anomalies <- audit_gui_settings(gui_src) %>%
    left_join(gui_src, by = c("date", "id_lysi"))

  # 2. Ghost Rows (Bug A: chambers rejected/all-4-cut in GUI.csv still present in prod emissions.csv)
  rejected_keys <- gui_src %>%
    filter(reject_chamber) %>%
    select(date, id_lysi, cut_h1, cut_t1, cut_h2, cut_t2, cut_h3, cut_t3, cut_h4, cut_t4)

  ghost_rows <- prod_emi %>%
    inner_join(rejected_keys, by = c("date", "id_lysi")) %>%
    left_join(prod_qc, by = c("date", "id_lysi")) %>%
    arrange(date, id_lysi)

  # 3. Drifted & Orphan Rows (Bug B + Bug D + RDS mismatch)
  rds_dates_chr <- format_iso_date(avail)
  orphan_dates <- setdiff(unique(prod_emi$date), rds_dates_chr)

  comp <- full_join(
    prod_emi %>% filter(date %in% rds_dates_chr),
    rebuilt,
    by = c("date", "id_lysi"),
    suffix = c("_prod", "_rebuilt")
  ) %>%
    left_join(prod_qc, by = c("date", "id_lysi")) %>%
    mutate(
      is_ghost        = paste(date, id_lysi) %in% paste(ghost_rows$date, ghost_rows$id_lysi),
      diff_CO2        = abs(CO2_flux_prod - CO2_flux_rebuilt),
      diff_N2O        = abs(N2O_flux_prod - N2O_flux_rebuilt),
      diff_nr_bags    = nr_bags_prod != nr_bags_rebuilt,
      discrepancy_type = case_when(
        is_ghost ~ "Bug_A_Ghost_Excluded_Chamber",
        is.na(CO2_flux_rebuilt) & !is.na(CO2_flux_prod) ~ "Only_In_Production",
        !is.na(CO2_flux_rebuilt) & is.na(CO2_flux_prod) ~ "Missing_From_Production",
        !is.na(diff_nr_bags) & diff_nr_bags & date == "2026-02-24" ~ "Bug_B_1pt_Boundary_Leak_cut180",
        (!is.na(diff_CO2) & diff_CO2 > 1e-6) | (!is.na(diff_N2O) & diff_N2O > 1e-8) ~ "Bug_D_RDS_or_ID_Drift",
        TRUE ~ "Match"
      )
    ) %>%
    filter(discrepancy_type != "Match") %>%
    arrange(discrepancy_type, date, id_lysi)

  orphan_rows <- prod_emi %>%
    filter(date %in% orphan_dates) %>%
    left_join(prod_qc, by = c("date", "id_lysi")) %>%
    mutate(discrepancy_type = "Orphan_Date_Not_In_RDS")

  drifted_out <- bind_rows(comp, orphan_rows)

  write_csv_atomic(gui_anomalies, file.path(paths$audit_dir, "audit_gui_anomalies.csv"))
  write_csv_atomic(ghost_rows,    file.path(paths$audit_dir, "audit_ghost_rows.csv"))
  write_csv_atomic(drifted_out,   file.path(paths$audit_dir, "audit_drifted_rows.csv"))

  cat(sprintf("\nProduction Audit Summary (%d RDS days, %d prod rows):\n", length(avail), nrow(prod_emi)))
  cat(sprintf("  1. Invalid bag_pos permutations in GUI.csv : %d\n", nrow(gui_anomalies)))
  cat(sprintf("  2. Ghost rows (rejected, still in DB)      : %d (of which quality_flag==1: %d)\n",
              nrow(ghost_rows), sum(ghost_rows$quality_flag == 1, na.rm = TRUE)))
  cat("  3. Breakdown of all non-matching production rows:\n")
  print(count(drifted_out, discrepancy_type, date), n = 30)
  cat(sprintf("Audit CSVs saved in: %s\n", paths$audit_dir))

  invisible(list(gui_anomalies = gui_anomalies, ghost_rows = ghost_rows, drifted_rows = drifted_out))
}

if (sys.nframe() == 0L) {
  run_production_audit()
}
