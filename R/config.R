# ==============================================================================
# R/config.R — Single Source of Truth for Paths, Modes, and Physical Constants
# ==============================================================================
# Centralizes all environment-dependent paths and experimental constants so
# no script or UI module hardcodes OOD-only mount paths or magic numbers.
# ==============================================================================

suppressPackageStartupMessages({
  library(tibble)
  library(dplyr)
})

# --- Physical & Experimental Constants ----------------------------------------

# Bag midpoint sampling times [min] for the 4-bag closed-chamber multiplexer
# protocol (3.0 min interval + 0.5 min bag filling => midpoints 3.25..14.5 min;
# consistent with Ruth's agroscope_flux&conc_calc_ppm_v5.R).
TIME_POINTS <- tibble(
  bag_nr   = 1:4,
  time_min = c(3.25, 7.00, 10.75, 14.50)
)

DEFAULT_CUT_HEAD   <- 40L
DEFAULT_CUT_TAIL   <- 0L
PLATEAU_CUT_HEAD   <- 60L
PLATEAU_CUT_TAIL   <- 5L
DEFAULT_BAG_POS    <- 1:4
DEFAULT_DURATION_S <- 180L

# Minimum retained Picarro readings per bag required to compute a valid bag mean.
# Empirical check across 79 production days showed min valid bag = 56 points
# (median = 191). Requiring >= 5 guards against 1-point boundary leaks while
# preserving any realistic manual trim.
MIN_POINTS_PER_BAG <- 5L

# Canonical 32-lysimeter experimental design lookup
LYSI_METADATA <- tibble(chamber_id = 1:32) %>%
  mutate(
    soil_type = if_else(chamber_id %% 2 == 1L, "High", "Low"),
    treatment = case_when(
      chamber_id %in% c(1L, 2L, 6L, 9L, 10L, 18L, 21L, 27L)  ~ "Null",
      chamber_id %in% c(5L, 7L, 15L, 20L, 22L, 23L, 24L, 26L) ~ "Optimized",
      chamber_id %in% c(8L, 11L, 12L, 13L, 28L, 29L, 31L, 32L) ~ "Inhibitor",
      chamber_id %in% c(3L, 4L, 14L, 16L, 17L, 19L, 25L, 30L) ~ "Conventional",
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(soil_type, treatment) %>%
  mutate(replicate = row_number()) %>%
  ungroup()

# Exact 10-column schema expected by downstream 21_quality_check_measurements.R
EMISSIONS_COLS <- c(
  "id_lysi", "date",
  "N2O_flux", "CO2_flux", "CH4_flux",
  "r2_N2O", "r2_CO2", "r2_CH4",
  "chamber_size", "nr_bags"
)

# --- Portable Path Detection --------------------------------------------------

#' Auto-detect the Agroscope 2024_32er_Lysimeter data root across OS / hosts
#'
#' Checks `LYSI_DATA_ROOT` env var first, then standard Agroscope OOD, Linux
#' CIFS, and Windows FOLA mount points. Returns `NULL` if none exist (e.g. CI).
detect_lysi_data_root <- function() {
  env_root <- Sys.getenv("LYSI_DATA_ROOT", unset = "")
  if (nzchar(env_root) && dir.exists(path.expand(env_root))) {
    return(normalizePath(path.expand(env_root), winslash = "/", mustWork = FALSE))
  }

  candidates <- c(
    # Agroscope Open OnDemand (OOD) RStudio Server
    "~/mnt/Data-Work-RE/27_Natural_Resources-RE/273_GSF_Work/NährstoffManagementSysteme/Drittmittelprojekte/2024_32er_Lysimeter",
    # Local Linux CIFS mount
    "~/mnt/agroscope/Data-Work/27_Natural_Resources-RE/273_GSF_Work/NährstoffManagementSysteme/Drittmittelprojekte/2024_32er_Lysimeter",
    # Windows FOLA drive
    "O:/Data-Work/27_Natural_Resources-RE/273_GSF_Work/NährstoffManagementSysteme/Drittmittelprojekte/2024_32er_Lysimeter"
  )

  for (cand in candidates) {
    expanded <- path.expand(cand)
    if (dir.exists(expanded)) {
      return(normalizePath(expanded, winslash = "/", mustWork = FALSE))
    }
  }
  NULL
}

#' Resolve all input/output paths for a given execution mode
#'
#' Modes:
#' - `"sandbox"` (DEFAULT): reads raw/prepared data read-only from the server,
#'   writes ALL outputs (`GUI.csv`, `emissions.csv`, backups, per-day cache) to
#'   `./sandbox_out/`. Impossible to touch live production data.
#' - `"mp"`: writes outputs to Marc's personal `Gasmessung_MP/` folder on server.
#' - `"production"`: writes directly to live `Gasmessung/01_raw_data/GUI.csv`
#'   and `05_Database_Aug25/emissions.csv` (explicit opt-in only).
resolve_paths <- function(
    mode = Sys.getenv("LYSI_APP_MODE", unset = "sandbox"),
    data_root = detect_lysi_data_root(),
    local_root = getwd()
) {
  mode <- match.arg(tolower(mode), choices = c("sandbox", "mp", "production"))

  if (is.null(data_root)) {
    stop(
      "Could not locate 2024_32er_Lysimeter folder.\n",
      "Mount the Agroscope network drive or set Sys.setenv(LYSI_DATA_ROOT = '/path/to/2024_32er_Lysimeter').",
      call. = FALSE
    )
  }

  gas_root <- file.path(data_root, "03_Measurements", "Gasmessung")
  raw_root <- file.path(gas_root, "01_raw_data")
  db_root  <- file.path(data_root, "05_Database_Aug25")

  # Read-only canonical input sources
  src <- list(
    data_root             = data_root,
    gas_root              = gas_root,
    labview_dir           = file.path(raw_root, "LabView"),
    picarro_dir           = file.path(raw_root, "Picarro"),
    lookup_xlsx           = file.path(raw_root, "Nachschlagtabelle.xlsx"),
    probenahmen_xlsx      = file.path(raw_root, "Gasmessung_Probenahme_fromTeams", "Gasemission_Probenahmen.xlsx"),
    monolithic_rds        = file.path(raw_root, "prepared_data_all_days.rds"),
    source_gui_csv        = file.path(raw_root, "GUI.csv"),
    source_emissions_csv  = file.path(db_root, "emissions.csv"),
    source_emissions_qc   = file.path(db_root, "emissions_qc.csv")
  )

  if (mode == "sandbox") {
    out_dir <- file.path(local_root, "sandbox_out")
    out <- list(
      mode           = "sandbox",
      gui_csv        = file.path(out_dir, "GUI.csv"),
      emissions_csv  = file.path(out_dir, "emissions.csv"),
      daily_rds_dir  = file.path(out_dir, "prepared_days"),
      backup_dir     = file.path(out_dir, "backups"),
      audit_dir      = file.path(out_dir, "audit")
    )
  } else if (mode == "mp") {
    mp_root <- file.path(data_root, "03_Measurements", "Gasmessung_MP")
    out <- list(
      mode           = "mp",
      gui_csv        = file.path(mp_root, "01_raw_data", "GUI.csv"),
      emissions_csv  = file.path(mp_root, "emissions.csv"),
      daily_rds_dir  = file.path(mp_root, "01_raw_data", "prepared_days"),
      backup_dir     = file.path(mp_root, "01_raw_data", "backups"),
      audit_dir      = file.path(mp_root, "audit")
    )
  } else {
    out <- list(
      mode           = "production",
      gui_csv        = file.path(raw_root, "GUI.csv"),
      emissions_csv  = file.path(db_root, "emissions.csv"),
      daily_rds_dir  = file.path(raw_root, "prepared_days"),
      backup_dir     = file.path(raw_root, "backups"),
      audit_dir      = file.path(raw_root, "audit")
    )
  }

  c(src, out)
}
