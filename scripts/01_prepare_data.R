#!/usr/bin/env Rscript
# ==============================================================================
# scripts/01_prepare_data.R — Portable Per-Day Raw LabView & Picarro Ingestion
# ==============================================================================
# Reads raw LabView (.csv/.txt) + Picarro (.dat) files via Nachschlagtabelle.xlsx
# and writes compact per-day YYYY-MM-DD.rds files (~1 MB each) atomically.
#
# Usage:
#   Rscript scripts/01_prepare_data.R                  # process new dates only
#   Rscript scripts/01_prepare_data.R --force          # rebuild all dates
#   Rscript scripts/01_prepare_data.R --dates=2026-11-24,2026-11-25
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(readxl)
  library(lubridate)
  library(stringr)
  library(glue)
  library(tibble)
})

source("R/config.R")
source("R/io_safe.R")

parse_excel_serial_or_iso <- function(x) {
  x_chr <- trimws(as.character(x))
  is_num <- grepl("^\\d+(\\.\\d+)?$", x_chr)
  out <- as.Date(rep(NA_character_, length(x_chr)))
  if (any(is_num)) {
    out[is_num] <- as.Date(as.numeric(x_chr[is_num]), origin = "1899-12-30")
  }
  if (any(!is_num & !is.na(x_chr) & nzchar(x_chr))) {
    out[!is_num] <- parse_iso_date_strict(x_chr[!is_num], allow_na = TRUE)
  }
  out
}

read_pica_file <- function(fl) {
  col_sel <- c("DATE", "TIME", "N2O_dry", "CO2", "CH4_dry", "H2O")
  d_raw <- read.table(fl, header = TRUE, stringsAsFactors = FALSE, sep = "")
  d_raw %>%
    select(all_of(col_sel)) %>%
    mutate(
      date    = lubridate::ymd_hms(paste(DATE, TIME), tz = "Europe/Zurich"),
      N2O_dry = as.numeric(N2O_dry),
      CO2     = as.numeric(CO2),
      CH4_dry = as.numeric(CH4_dry),
      H2O     = as.numeric(H2O)
    ) %>%
    select(date, N2O_dry, CO2, CH4_dry, H2O)
}

clean_labview_file <- function(filepath, analysis_date_picarro, dur_min, cham_order) {
  n_chambers <- length(cham_order)
  chamber_map <- tibble(
    pos_numeric = seq_len(n_chambers * 4L),
    chamber_id  = rep(cham_order, each = 4L),
    bag_nr      = rep(1:4, times = n_chambers)
  )

  if (str_detect(filepath, "(?i)\\.csv$")) {
    labview_raw <- readr::read_csv(filepath, show_col_types = FALSE)
    out <- labview_raw %>%
      rename(
        date_str = `Date`, time_str = `Time`, pos = `Pos`,
        n2o = `N2O [ppm]`, co2 = `CO2 [ppm]`, ch4 = `CH4 [ppm]`, flow = `Flow`
      ) %>%
      mutate(
        # Maintain validated 1h LabView clock offset vs Picarro Europe/Zurich
        datetime_measurement     = lubridate::dmy_hms(paste(date_str, time_str), tz = "Europe/Zurich") - lubridate::hours(1),
        pos                      = as.numeric(pos),
        measurement_duration_min = dur_min
      )
  } else {
    raw_lines <- readr::read_lines(filepath)
    regex_pat <- "^\\s*(\\d{2}:\\d{2}:\\d{2})\\s+(\\d{1,3})\\s+(\\d{1,3})\\s+([0-9.-]+)\\s+([0-9.-]+)\\s+([0-9.-]+)\\s+([0-9.-]+)"
    ext <- str_match(raw_lines, regex_pat)
    out <- tibble(
      time_str = ext[, 2], pos = ext[, 3],
      n2o = ext[, 5], co2 = ext[, 6], ch4 = ext[, 7], flow = ext[, 8]
    ) %>%
      filter(!is.na(time_str)) %>%
      mutate(
        date_str                 = format(analysis_date_picarro, "%d.%m.%Y"),
        datetime_measurement     = lubridate::dmy_hms(paste(date_str, time_str), tz = "Europe/Zurich") - lubridate::hours(1),
        pos                      = as.numeric(pos),
        measurement_duration_min = dur_min,
        n2o = as.numeric(n2o), co2 = as.numeric(co2),
        ch4 = as.numeric(ch4), flow = as.numeric(flow)
      )
  }

  out %>%
    filter(!is.na(pos), pos != 0) %>%
    left_join(chamber_map, by = c("pos" = "pos_numeric")) %>%
    filter(!is.na(chamber_id)) %>%
    select(chamber_id, bag_nr, datetime_measurement, measurement_duration_min, n2o, co2, ch4, flow)
}

run_prepare_data <- function(
    paths = resolve_paths(),
    from_date = as.Date("2025-08-01"),
    force_dates = as.Date(character()),
    force_all = FALSE
) {
  message(sprintf("=== 01_prepare_data.R [mode=%s] ===", paths$mode))
  if (!file.exists(paths$lookup_xlsx)) {
    stop("Lookup workbook not found: ", paths$lookup_xlsx, call. = FALSE)
  }

  lookup_raw <- readxl::read_excel(paths$lookup_xlsx, sheet = "Datumstabelle", col_types = "text")
  lookup <- lookup_raw %>%
    rename(
      labview_filename_base     = `Dateiname`,
      sampling_date_chr         = `Date_Collection`,
      analysis_date_picarro_chr = `Date_Analysis`,
      duration_text             = `Samplezeit`,
      chamber_order_str         = `Reihenfolge`
    ) %>%
    filter(!is.na(labview_filename_base)) %>%
    mutate(
      sampling_date         = parse_excel_serial_or_iso(sampling_date_chr),
      analysis_date_picarro = parse_excel_serial_or_iso(analysis_date_picarro_chr),
      duration_min          = readr::parse_number(duration_text),
      labview_filename      = if_else(
        str_detect(labview_filename_base, "(?i)\\.(csv|txt)$"),
        labview_filename_base,
        str_c(labview_filename_base, ".txt")
      ),
      labview_filepath      = file.path(paths$labview_dir, labview_filename),
      chamber_order_vector  = map(chamber_order_str, function(s) {
        if (is.na(s) || !nzchar(trimws(s))) return(1:32)
        suppressWarnings(as.numeric(str_split_1(s, ",")))
      })
    ) %>%
    filter(!is.na(sampling_date), sampling_date >= from_date)

  existing_dates <- list_available_dates(paths$daily_rds_dir)
  if (!force_all && length(existing_dates) > 0L) {
    skip_dates <- setdiff(existing_dates, force_dates)
    lookup <- lookup %>% filter(!(sampling_date %in% skip_dates))
  } else if (length(force_dates) > 0L && !force_all) {
    lookup <- lookup %>% filter(sampling_date %in% force_dates)
  }

  if (nrow(lookup) == 0L) {
    message("All dates already exist in ", paths$daily_rds_dir, ". Nothing to prepare.")
    return(invisible(0L))
  }

  ready <- lookup %>%
    mutate(
      picarro_folder    = file.path(
        paths$picarro_dir,
        format(analysis_date_picarro, "%Y"),
        format(analysis_date_picarro, "%m"),
        format(analysis_date_picarro, "%d")
      ),
      picarro_filepaths = map(picarro_folder, ~ list.files(path = .x, pattern = "\\.dat$", full.names = TRUE)),
      labview_exists    = file.exists(labview_filepath),
      picarro_found     = map_lgl(picarro_filepaths, ~ length(.x) > 0L)
    ) %>%
    filter(labview_exists, picarro_found)

  if (nrow(ready) == 0L) {
    stop("No matching LabView + Picarro raw files found for pending dates.", call. = FALSE)
  }

  raw_tbl <- pmap_dfr(ready, function(sampling_date, labview_filepath, picarro_filepaths,
                                      duration_min, chamber_order_vector, analysis_date_picarro, ...) {
    message(sprintf("  Preparing %s -> %s", format_iso_date(sampling_date), basename(labview_filepath)))
    picarro_df <- map_dfr(picarro_filepaths, read_pica_file)
    labview_df <- clean_labview_file(labview_filepath, analysis_date_picarro, duration_min, chamber_order_vector)

    if (nrow(labview_df) > 0L) {
      tb <- labview_df %>% summarise(min_t = min(datetime_measurement), max_t = max(datetime_measurement))
      pica_filt <- picarro_df %>% filter(date >= (tb$min_t - lubridate::minutes(duration_min)) & date <= tb$max_t)
    } else {
      pica_filt <- picarro_df[0L, ]
    }

    tibble(
      analysis_date          = sampling_date,
      picarro_data_filtered  = list(pica_filt),
      labview_data_processed = list(labview_df)
    )
  })

  dir.create(paths$daily_rds_dir, recursive = TRUE, showWarnings = FALSE)
  n_written <- 0L
  grouped <- raw_tbl %>%
    group_by(analysis_date) %>%
    summarise(
      picarro_data_filtered = list(bind_rows(picarro_data_filtered) %>% distinct() %>% arrange(date)),
      labview_data_processed = list(
        bind_rows(labview_data_processed) %>%
          group_by(chamber_id, bag_nr) %>%
          slice_max(datetime_measurement, n = 1L) %>%
          ungroup() %>%
          left_join(LYSI_METADATA, by = "chamber_id") %>%
          arrange(datetime_measurement)
      ),
      .groups = "drop"
    )

  for (i in seq_len(nrow(grouped))) {
    d_chr <- format_iso_date(grouped$analysis_date[i])
    day_obj <- list(
      analysis_date          = grouped$analysis_date[i],
      picarro_data_filtered  = grouped$picarro_data_filtered[[i]],
      labview_data_processed = grouped$labview_data_processed[[i]]
    )
    save_rds_atomic(day_obj, file.path(paths$daily_rds_dir, paste0(d_chr, ".rds")))
    n_written <- n_written + 1L
  }

  message(sprintf("Done. Wrote %d daily RDS file(s) to %s", n_written, paths$daily_rds_dir))
  invisible(n_written)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  force_all <- "--force" %in% args
  d_arg <- args[grepl("^--dates=", args)]
  force_dates <- if (length(d_arg) > 0L) {
    parse_iso_date_strict(strsplit(sub("^--dates=", "", d_arg[1L]), ",")[[1L]])
  } else {
    as.Date(character())
  }
  run_prepare_data(force_dates = force_dates, force_all = force_all)
}
