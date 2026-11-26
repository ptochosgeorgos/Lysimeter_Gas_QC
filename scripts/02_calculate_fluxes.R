#!/usr/bin/env Rscript
# ==============================================================================
# scripts/02_calculate_fluxes.R — Headless Deterministic Batch Flux Rebuild
# ==============================================================================
# Decouples all scientific flux calculations from Shiny UI clicks.
# Even without running shiny, running this script deterministically rebuilds
# `emissions.csv` from per-day prepared data + `GUI.csv` in ~4 seconds.
#
# Usage:
#   Rscript scripts/02_calculate_fluxes.R --all
#   Rscript scripts/02_calculate_fluxes.R --dates=2026-11-17,2026-11-24
#   Rscript scripts/02_calculate_fluxes.R --all --drop-invalid-perm
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(readxl)
  library(data.table)
  library(tibble)
})

source("R/config.R")
source("R/io_safe.R")
source("R/settings_schema.R")
source("R/flux_engine.R")

run_batch_flux_calculation <- function(
    paths = resolve_paths(),
    dates = NULL,
    drop_invalid_bag_perm = FALSE
) {
  t0 <- proc.time()
  message(sprintf("=== 02_calculate_fluxes.R [mode=%s] ===", paths$mode))

  # Ensure per-day cache is synced from monolithic RDS if available
  if (file.exists(paths$monolithic_rds)) {
    sync_daily_rds_cache(paths$monolithic_rds, paths$daily_rds_dir)
  }

  # In sandbox mode, seed GUI.csv read-only from server if not already present locally
  if (paths$mode == "sandbox" && !file.exists(paths$gui_csv) && file.exists(paths$source_gui_csv)) {
    write_csv_atomic(read_gui_settings(paths$source_gui_csv), paths$gui_csv)
  }

  avail <- list_available_dates(paths$daily_rds_dir)
  if (length(avail) == 0L) {
    stop("No prepared daily .rds files found in: ", paths$daily_rds_dir, call. = FALSE)
  }

  target_dates <- if (is.null(dates)) avail else parse_iso_date_strict(dates)
  missing_dates <- setdiff(format_iso_date(target_dates), format_iso_date(avail))
  if (length(missing_dates) > 0L) {
    stop("Requested date(s) not found in daily RDS cache: ", paste(missing_dates, collapse = ", "), call. = FALSE)
  }

  settings_db <- read_gui_settings(paths$gui_csv)
  gui_issues  <- audit_gui_settings(settings_db)
  if (nrow(gui_issues) > 0L) {
    message(sprintf("Audit notice: %d legacy GUI.csv anomaly row(s) detected:", nrow(gui_issues)))
    print(as.data.frame(gui_issues), row.names = FALSE)
  }

  ch_lookup <- read_chamber_size_lookup(paths$probenahmen_xlsx)

  res <- calculate_multi_day_fluxes(
    dates                 = target_dates,
    daily_dir             = paths$daily_rds_dir,
    settings_db           = settings_db,
    chamber_size_lookup   = ch_lookup,
    drop_invalid_bag_perm = drop_invalid_bag_perm
  )

  # Full rebuild starts clean when all available dates are recalculated
  if (is.null(dates)) {
    write_csv_atomic(res$emissions, paths$emissions_csv, backup_dir = paths$backup_dir)
  } else {
    upsert_emissions(paths$emissions_csv, res$emissions, target_dates, backup_dir = paths$backup_dir)
  }

  dt <- (proc.time() - t0)[["elapsed"]]
  message(sprintf(
    "Completed in %.2f s | Dates: %d | Chamber-rows written: %d | File: %s",
    dt, length(target_dates), nrow(res$emissions), paths$emissions_csv
  ))
  print(table(nr_bags = res$emissions$nr_bags, chamber_size = res$emissions$chamber_size, useNA = "ifany"))

  invisible(res)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  d_arg <- args[grepl("^--dates=", args)]
  dates <- if (length(d_arg) > 0L) {
    strsplit(sub("^--dates=", "", d_arg[1L]), ",")[[1L]]
  } else {
    NULL
  }
  drop_bad <- "--drop-invalid-perm" %in% args
  run_batch_flux_calculation(dates = dates, drop_invalid_bag_perm = drop_bad)
}
