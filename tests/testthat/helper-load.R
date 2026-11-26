proj_root <- if (file.exists("R/config.R")) {
  normalizePath(".", winslash = "/", mustWork = TRUE)
} else if (file.exists("../../R/config.R")) {
  normalizePath("../..", winslash = "/", mustWork = TRUE)
} else {
  stop("Cannot locate project root containing R/config.R")
}

source(file.path(proj_root, "R", "config.R"))
source(file.path(proj_root, "R", "io_safe.R"))
source(file.path(proj_root, "R", "settings_schema.R"))
source(file.path(proj_root, "R", "flux_engine.R"))
source(file.path(proj_root, "R", "anomaly_screening.R"))
source(file.path(proj_root, "R", "stage2_gasfluxes.R"))
