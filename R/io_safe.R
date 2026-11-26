# ==============================================================================
# R/io_safe.R — Atomic File Writes, Backups, Strict Date Parsing & Daily Cache
# ==============================================================================
# Protects shared CIFS/SMB network drives against partial writes, truncation,
# ambiguous Excel date swaps, and multi-hundred-MB monolithic RDS loading.
# ==============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(stringr)
  library(tibble)
})

# --- Strict ISO Date Parsing --------------------------------------------------

#' Parse strict ISO-8601 dates (YYYY-MM-DD) without ambiguous dmy/mdy guessing
#'
#' Accepts `Date`, `POSIXt`, or `"YYYY-MM-DD"` strings. Any non-ISO string
#' (e.g. Excel-reformatted `"04/05/2026"`) triggers an explicit error unless
#' `allow_na = TRUE`, preventing silent day/month swaps.
parse_iso_date_strict <- function(x, allow_na = FALSE) {
  if (inherits(x, "Date")) {
    return(x)
  }
  if (inherits(x, "POSIXt")) {
    return(as.Date(x))
  }

  x_chr <- trimws(as.character(x))
  is_empty <- is.na(x_chr) | x_chr == ""
  # Accept YYYY-MM-DD (optionally followed by T... or space timestamp)
  date_part <- substr(x_chr, 1L, 10L)
  valid_fmt <- !is_empty & grepl("^\\d{4}-\\d{2}-\\d{2}$", date_part)

  out <- as.Date(rep(NA_character_, length(x_chr)))
  if (any(valid_fmt)) {
    parsed <- suppressWarnings(as.Date(date_part[valid_fmt], format = "%Y-%m-%d"))
    out[valid_fmt] <- parsed
  }

  bad <- !is_empty & is.na(out)
  if (any(bad) && !allow_na) {
    bad_vals <- paste(unique(head(x_chr[bad], 5L)), collapse = ", ")
    stop(
      sprintf(
        "Non-ISO date value(s) detected: [%s]. Expected strict YYYY-MM-DD format.",
        bad_vals
      ),
      call. = FALSE
    )
  }
  out
}

format_iso_date <- function(x) {
  d <- parse_iso_date_strict(x, allow_na = TRUE)
  ifelse(is.na(d), NA_character_, format(d, "%Y-%m-%d"))
}

# --- Atomic Writes & Rotating Backups -----------------------------------------

#' Create a timestamped backup copy of an existing file and prune old backups
backup_existing_file <- function(path, backup_dir, max_backups = 30L) {
  if (is.null(backup_dir) || !file.exists(path)) {
    return(invisible(NULL))
  }
  dir.create(backup_dir, recursive = TRUE, showWarnings = FALSE)
  stem <- tools::file_path_sans_ext(basename(path))
  ext  <- tools::file_ext(path)
  now  <- Sys.time()
  ms   <- sprintf("%03d", floor((as.numeric(now) %% 1) * 1000))
  ts   <- format(now, "%Y%m%d_%H%M%S")
  seq_id <- 0L
  repeat {
    bak_name <- sprintf("%s_%s_%s_%d_%02d.%s", stem, ts, ms, Sys.getpid(), seq_id, ext)
    bak_path <- file.path(backup_dir, bak_name)
    if (!file.exists(bak_path) || seq_id >= 99L) break
    seq_id <- seq_id + 1L
  }

  ok <- file.copy(path, bak_path, overwrite = FALSE)
  if (!ok) {
    warning("Failed to create backup at: ", bak_path, call. = FALSE)
    return(invisible(NULL))
  }

  # Prune oldest backups beyond max_backups for this file stem
  pattern <- paste0("^", gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", stem), "_\\d{8}_\\d{6}.*\\.", ext, "$")
  existing <- list.files(backup_dir, pattern = pattern, full.names = TRUE)
  if (length(existing) > max_backups) {
    info <- file.info(existing)
    ord  <- order(info$mtime, basename(existing), decreasing = TRUE)
    to_drop <- existing[ord[(max_backups + 1L):length(ord)]]
    unlink(to_drop)
  }
  invisible(bak_path)
}

#' Atomically replace `target_path` from a verified `tmp_path`
atomic_replace <- function(tmp_path, target_path) {
  # On POSIX local FS and modern SMB, file.rename in the same directory is atomic.
  # On Windows or restrictive CIFS mounts, renaming over an existing file can fail,
  # so we fall back cleanly to verified copy + unlink.
  ok <- suppressWarnings(file.rename(tmp_path, target_path))
  if (!ok) {
    ok_copy <- file.copy(tmp_path, target_path, overwrite = TRUE)
    unlink(tmp_path)
    if (!ok_copy) {
      stop("Atomic write failed replacing: ", target_path, call. = FALSE)
    }
  }
  invisible(target_path)
}

#' Write a data frame to CSV atomically with optional rotating backup
write_csv_atomic <- function(df, path, backup_dir = NULL, max_backups = 30L) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp_path <- sprintf("%s.tmp.%d.%s", path, Sys.getpid(), format(Sys.time(), "%Y%m%d%H%M%OS3"))

  on.exit({
    if (file.exists(tmp_path)) unlink(tmp_path)
  }, add = TRUE)

  readr::write_csv(df, tmp_path, na = "NA")

  if (!file.exists(tmp_path) || (nrow(df) > 0L && file.info(tmp_path)$size == 0L)) {
    stop("Aborted CSV write: temporary file is missing or empty: ", tmp_path, call. = FALSE)
  }

  if (!is.null(backup_dir) && file.exists(path)) {
    backup_existing_file(path, backup_dir, max_backups = max_backups)
  }

  atomic_replace(tmp_path, path)
  invisible(path)
}

#' Save an R object to RDS atomically
save_rds_atomic <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp_path <- sprintf("%s.tmp.%d.%s", path, Sys.getpid(), format(Sys.time(), "%Y%m%d%H%M%OS3"))

  on.exit({
    if (file.exists(tmp_path)) unlink(tmp_path)
  }, add = TRUE)

  saveRDS(obj, tmp_path)

  if (!file.exists(tmp_path) || file.info(tmp_path)$size == 0L) {
    stop("Aborted RDS write: temporary file is missing or empty: ", tmp_path, call. = FALSE)
  }

  atomic_replace(tmp_path, path)
  invisible(path)
}

# --- Chamber Size Metadata Lookup (from Gasemission_Probenahmen.xlsx) ---------

#' Read chamber size ("small" / "large") per sampling date from Teams Excel log
#'
#' Eliminates the fragile hardcoded `dates_with_large_chamber` vector.
#' Falls back gracefully to an empty tibble if the workbook is unavailable.
read_chamber_size_lookup <- function(probenahmen_xlsx) {
  empty <- tibble(date = as.Date(character()), chamber_size = character())
  if (is.null(probenahmen_xlsx) || !file.exists(probenahmen_xlsx)) {
    return(empty)
  }

  tryCatch({
    raw <- suppressWarnings(readxl::read_xlsx(probenahmen_xlsx, skip = 2))
    if (nrow(raw) <= 1L) return(empty)
    raw <- raw[-1L, , drop = FALSE]

    date_col   <- "Tatsächliches Probenahme-Datum"
    method_col <- "Messmethode / Kammer"
    if (!all(c(date_col, method_col) %in% names(raw))) {
      return(empty)
    }

    raw %>%
      transmute(
        date = as.Date(.data[[date_col]]),
        method_raw = tolower(trimws(as.character(.data[[method_col]])))
      ) %>%
      filter(!is.na(date)) %>%
      mutate(
        chamber_size = case_when(
          str_detect(method_raw, "gross|groß|large") ~ "large",
          str_detect(method_raw, "klein|small")      ~ "small",
          TRUE                                       ~ NA_character_
        )
      ) %>%
      filter(!is.na(chamber_size)) %>%
      distinct(date, .keep_all = TRUE) %>%
      select(date, chamber_size)
  }, error = function(e) {
    warning("Could not read chamber sizes from Probenahmen workbook: ", e$message, call. = FALSE)
    empty
  })
}

# --- Per-Day Lazy RDS Data Store (Solves Monolithic RAM Scaling Wall) ---------

#' Split/sync the monolithic `prepared_data_all_days.rds` into per-day `.rds` files
#'
#' Each daily file (`YYYY-MM-DD.rds`) is ~1 MB, allowing Shiny to load ONLY the
#' selected day into RAM instead of keeping all years in memory.
#' Tracks source file mtime so updates from `01_prepare_data.R` trigger a refresh.
sync_daily_rds_cache <- function(monolithic_rds_path, daily_dir, force = FALSE) {
  if (!file.exists(monolithic_rds_path)) {
    stop("Monolithic prepared RDS not found: ", monolithic_rds_path, call. = FALSE)
  }
  dir.create(daily_dir, recursive = TRUE, showWarnings = FALSE)

  marker_file <- file.path(daily_dir, ".sync_meta.rds")
  src_info    <- file.info(monolithic_rds_path)
  src_sig     <- list(mtime = as.numeric(src_info$mtime), size = as.numeric(src_info$size))

  if (!force && file.exists(marker_file)) {
    old_sig <- tryCatch(readRDS(marker_file), error = function(e) NULL)
    existing_days <- list.files(daily_dir, pattern = "^\\d{4}-\\d{2}-\\d{2}\\.rds$")
    if (identical(old_sig, src_sig) && length(existing_days) > 0L) {
      return(invisible(length(existing_days)))
    }
  }

  message("Syncing per-day RDS cache from ", basename(monolithic_rds_path), " ...")
  all_days <- readRDS(monolithic_rds_path)
  if (!all(c("analysis_date", "picarro_data_filtered", "labview_data_processed") %in% names(all_days))) {
    stop("Unexpected schema in monolithic RDS: ", monolithic_rds_path, call. = FALSE)
  }

  valid_dates <- character()
  for (i in seq_len(nrow(all_days))) {
    d_chr <- format_iso_date(all_days$analysis_date[i])
    valid_dates <- c(valid_dates, d_chr)
    day_obj <- list(
      analysis_date          = as.Date(d_chr),
      picarro_data_filtered  = all_days$picarro_data_filtered[[i]],
      labview_data_processed = all_days$labview_data_processed[[i]]
    )
    save_rds_atomic(day_obj, file.path(daily_dir, paste0(d_chr, ".rds")))
  }

  # Remove stale daily files if a date was deleted from the monolithic RDS
  on_disk <- list.files(daily_dir, pattern = "^\\d{4}-\\d{2}-\\d{2}\\.rds$", full.names = TRUE)
  keep_files <- file.path(daily_dir, paste0(valid_dates, ".rds"))
  stale <- setdiff(on_disk, keep_files)
  if (length(stale) > 0L) unlink(stale)

  save_rds_atomic(src_sig, marker_file)
  message("Synced ", length(valid_dates), " daily RDS files into ", daily_dir)
  invisible(length(valid_dates))
}

#' List available measurement dates from per-day cache (sorted descending)
list_available_dates <- function(daily_dir) {
  if (!dir.exists(daily_dir)) return(as.Date(character()))
  files <- list.files(daily_dir, pattern = "^\\d{4}-\\d{2}-\\d{2}\\.rds$")
  if (length(files) == 0L) return(as.Date(character()))
  sort(as.Date(sub("\\.rds$", "", files)), decreasing = TRUE)
}

#' Load a single day's LabView + Picarro data (~1 MB) from per-day cache
load_day_data <- function(target_date, daily_dir) {
  d_chr <- format_iso_date(target_date)
  path  <- file.path(daily_dir, paste0(d_chr, ".rds"))
  if (!file.exists(path)) {
    stop("Prepared data for date ", d_chr, " not found in: ", daily_dir, call. = FALSE)
  }
  readRDS(path)
}
