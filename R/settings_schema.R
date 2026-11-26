# ==============================================================================
# R/settings_schema.R — GUI.csv Schema, Legacy Migration & Input Validation
# ==============================================================================
# Backwards-compatible with the legacy 14-column GUI.csv while adding:
#   - Explicit boolean exclusion per bag (exclude_b1..4) and whole chamber
#     (reject_chamber), eliminating the fragile `cut_h = 180` slider hack.
#   - Strict validation of bag_pos1..4 permutations (preventing typos like 1,2,3,2).
#   - Full audit provenance: note, updated_by, updated_at (UTC ISO-8601).
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

GUI_SCHEMA_COLS <- c(
  "date", "id_lysi",
  "cut_h1", "cut_t1", "cut_h2", "cut_t2",
  "cut_h3", "cut_t3", "cut_h4", "cut_t4",
  "bag_pos1", "bag_pos2", "bag_pos3", "bag_pos4",
  "exclude_b1", "exclude_b2", "exclude_b3", "exclude_b4",
  "reject_chamber",
  "note", "updated_by", "updated_at"
)

#' Create a canonical 1-row default settings tibble for a (date, id_lysi) pair
default_chamber_settings <- function(date, id_lysi) {
  tibble(
    date           = format_iso_date(date),
    id_lysi        = as.integer(id_lysi),
    cut_h1         = as.numeric(DEFAULT_CUT_HEAD),
    cut_t1         = as.numeric(DEFAULT_CUT_TAIL),
    cut_h2         = as.numeric(DEFAULT_CUT_HEAD),
    cut_t2         = as.numeric(DEFAULT_CUT_TAIL),
    cut_h3         = as.numeric(DEFAULT_CUT_HEAD),
    cut_t3         = as.numeric(DEFAULT_CUT_TAIL),
    cut_h4         = as.numeric(DEFAULT_CUT_HEAD),
    cut_t4         = as.numeric(DEFAULT_CUT_TAIL),
    bag_pos1       = 1L,
    bag_pos2       = 2L,
    bag_pos3       = 3L,
    bag_pos4       = 4L,
    exclude_b1     = FALSE,
    exclude_b2     = FALSE,
    exclude_b3     = FALSE,
    exclude_b4     = FALSE,
    reject_chamber = FALSE,
    note           = "",
    updated_by     = NA_character_,
    updated_at     = NA_character_
  )
}

#' Empty canonical settings tibble
empty_gui_settings <- function() {
  tibble(
    date           = character(),
    id_lysi        = integer(),
    cut_h1         = numeric(), cut_t1 = numeric(),
    cut_h2         = numeric(), cut_t2 = numeric(),
    cut_h3         = numeric(), cut_t3 = numeric(),
    cut_h4         = numeric(), cut_t4 = numeric(),
    bag_pos1       = integer(), bag_pos2 = integer(),
    bag_pos3       = integer(), bag_pos4 = integer(),
    exclude_b1     = logical(), exclude_b2 = logical(),
    exclude_b3     = logical(), exclude_b4 = logical(),
    reject_chamber = logical(),
    note           = character(),
    updated_by     = character(),
    updated_at     = character()
  )
}

parse_logical_safe <- function(x) {
  if (is.logical(x)) return(ifelse(is.na(x), FALSE, x))
  x_chr <- toupper(trimws(as.character(x)))
  x_chr %in% c("TRUE", "T", "1", "YES")
}

#' Normalize raw GUI.csv (legacy 14-column OR modern 22-column) to canonical schema
normalize_gui_settings <- function(raw_df, legacy_duration_sec = DEFAULT_DURATION_S) {
  if (is.null(raw_df) || nrow(raw_df) == 0L) {
    return(empty_gui_settings())
  }

  df <- as_tibble(raw_df)

  # Legacy column repair: chamber_id -> id_lysi
  if ("chamber_id" %in% names(df) && !("id_lysi" %in% names(df))) {
    df <- rename(df, id_lysi = chamber_id)
  } else if ("chamber_id" %in% names(df)) {
    df <- select(df, -chamber_id)
  }

  required_legacy <- c(
    "date", "id_lysi",
    "cut_h1", "cut_t1", "cut_h2", "cut_t2", "cut_h3", "cut_t3", "cut_h4", "cut_t4",
    "bag_pos1", "bag_pos2", "bag_pos3", "bag_pos4"
  )
  missing_req <- setdiff(required_legacy, names(df))
  if (length(missing_req) > 0L) {
    stop("GUI settings table is missing required column(s): ", paste(missing_req, collapse = ", "), call. = FALSE)
  }

  df <- df %>%
    mutate(
      date    = format_iso_date(parse_iso_date_strict(date, allow_na = FALSE)),
      id_lysi = as.integer(as.numeric(id_lysi)),
      across(c(cut_h1, cut_t1, cut_h2, cut_t2, cut_h3, cut_t3, cut_h4, cut_t4), as.numeric),
      across(c(bag_pos1, bag_pos2, bag_pos3, bag_pos4), ~ as.integer(as.numeric(.x)))
    ) %>%
    filter(!is.na(date), !is.na(id_lysi))

  # Backwards compatibility: infer explicit exclude flags if absent in legacy CSV
  has_excl <- all(paste0("exclude_b", 1:4) %in% names(df))
  if (has_excl) {
    df <- df %>%
      mutate(across(c(exclude_b1, exclude_b2, exclude_b3, exclude_b4), parse_logical_safe))
  } else {
    df <- df %>%
      mutate(
        exclude_b1 = (cut_h1 + cut_t1) >= legacy_duration_sec,
        exclude_b2 = (cut_h2 + cut_t2) >= legacy_duration_sec,
        exclude_b3 = (cut_h3 + cut_t3) >= legacy_duration_sec,
        exclude_b4 = (cut_h4 + cut_t4) >= legacy_duration_sec
      )
  }

  if ("reject_chamber" %in% names(df)) {
    df <- df %>% mutate(reject_chamber = parse_logical_safe(reject_chamber))
  } else {
    df <- df %>% mutate(reject_chamber = exclude_b1 & exclude_b2 & exclude_b3 & exclude_b4)
  }

  if (!("note" %in% names(df)))       df$note       <- ""
  if (!("updated_by" %in% names(df))) df$updated_by <- NA_character_
  if (!("updated_at" %in% names(df))) df$updated_at <- NA_character_

  df %>%
    mutate(
      note       = coalesce(as.character(note), ""),
      updated_by = as.character(updated_by),
      updated_at = as.character(updated_at)
    ) %>%
    select(all_of(GUI_SCHEMA_COLS)) %>%
    # Keep last row if duplicate keys existed in a damaged CSV
    group_by(date, id_lysi) %>%
    slice_tail(n = 1L) %>%
    ungroup() %>%
    arrange(date, id_lysi)
}

#' Read and normalize GUI.csv (returns empty canonical tibble if file doesn't exist)
read_gui_settings <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    return(empty_gui_settings())
  }
  raw <- readr::read_csv(path, col_types = cols(.default = col_character()), show_col_types = FALSE)
  normalize_gui_settings(raw)
}

#' Validate a 1-row chamber settings entry before saving
#'
#' Catches:
#'  - Invalid date or lysimeter ID
#'  - Non-permutation bag positions (e.g. c(1, 2, 3, 2) or NA)
#'  - Negative cut values or empty windows on non-excluded bags
validate_chamber_settings <- function(entry, duration_sec = DEFAULT_DURATION_S) {
  errors <- character()

  if (is.null(entry) || nrow(entry) != 1L) {
    return(list(ok = FALSE, errors = "Settings entry must be a single row."))
  }

  d_parsed <- parse_iso_date_strict(entry$date, allow_na = TRUE)
  if (is.na(d_parsed)) {
    errors <- c(errors, "Invalid date: expected strict YYYY-MM-DD.")
  }

  id <- suppressWarnings(as.integer(entry$id_lysi))
  if (is.na(id) || !(id %in% 1:32)) {
    errors <- c(errors, "Invalid lysimeter ID: must be an integer between 1 and 32.")
  }

  pos <- suppressWarnings(as.integer(c(entry$bag_pos1, entry$bag_pos2, entry$bag_pos3, entry$bag_pos4)))
  if (any(is.na(pos)) || !setequal(pos, 1:4)) {
    errors <- c(
      errors,
      sprintf(
        "Invalid bag order (%s): positions must be an exact permutation of 1, 2, 3, 4 (no duplicates or blanks).",
        paste(ifelse(is.na(pos), "NA", pos), collapse = ", ")
      )
    )
  }

  cuts_h <- as.numeric(c(entry$cut_h1, entry$cut_h2, entry$cut_h3, entry$cut_h4))
  cuts_t <- as.numeric(c(entry$cut_t1, entry$cut_t2, entry$cut_t3, entry$cut_t4))
  excls  <- parse_logical_safe(c(entry$exclude_b1, entry$exclude_b2, entry$exclude_b3, entry$exclude_b4))
  rej    <- parse_logical_safe(entry$reject_chamber)

  if (any(is.na(cuts_h)) || any(is.na(cuts_t)) || any(cuts_h < 0) || any(cuts_t < 0)) {
    errors <- c(errors, "Cut points must be non-negative numbers.")
  } else if (!rej) {
    for (b in 1:4) {
      if (!excls[b] && (cuts_h[b] + cuts_t[b] >= duration_sec)) {
        errors <- c(
          errors,
          sprintf(
            "Bag %d has cut_head (%g s) + cut_tail (%g s) >= duration (%g s). Use the 'Exclude' checkbox instead of cutting to 0 s.",
            b, cuts_h[b], cuts_t[b], duration_sec
          )
        )
      }
    }
  }

  list(ok = length(errors) == 0L, errors = errors)
}

#' Audit all rows of a GUI settings table for legacy anomalies (e.g. duplicate bag_pos)
audit_gui_settings <- function(settings_df) {
  if (nrow(settings_df) == 0L) {
    return(tibble(date = character(), id_lysi = integer(), issue = character()))
  }

  issues <- vector("list", nrow(settings_df))
  for (i in seq_len(nrow(settings_df))) {
    row <- settings_df[i, , drop = FALSE]
    pos <- c(row$bag_pos1, row$bag_pos2, row$bag_pos3, row$bag_pos4)
    if (any(is.na(pos)) || !setequal(pos, 1:4)) {
      issues[[i]] <- tibble(
        date    = row$date,
        id_lysi = row$id_lysi,
        issue   = sprintf("Invalid bag_pos permutation: (%s)", paste(pos, collapse = ","))
      )
    }
  }
  bind_rows(issues)
}

#' Validate, stamp audit metadata, and atomically upsert one setting row into GUI.csv
upsert_gui_setting <- function(
    path,
    entry,
    backup_dir = NULL,
    duration_sec = DEFAULT_DURATION_S,
    user = Sys.info()[["user"]]
) {
  v <- validate_chamber_settings(entry, duration_sec = duration_sec)
  if (!v$ok) {
    stop(paste(v$errors, collapse = "\n"), call. = FALSE)
  }

  entry_clean <- normalize_gui_settings(entry, legacy_duration_sec = duration_sec) %>%
    mutate(
      updated_by = as.character(user),
      updated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    )

  existing <- read_gui_settings(path)
  updated <- existing %>%
    filter(!(date == entry_clean$date & id_lysi == entry_clean$id_lysi)) %>%
    bind_rows(entry_clean) %>%
    arrange(date, id_lysi)

  write_csv_atomic(updated, path, backup_dir = backup_dir)
  invisible(updated)
}
