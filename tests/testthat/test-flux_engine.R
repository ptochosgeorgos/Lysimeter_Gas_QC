make_synthetic_chamber_data <- function(
    date_chr = "2026-06-01",
    dur_min = 3,
    slope_co2 = 2.0,
    slope_n2o = 0.004,
    slope_ch4 = -0.01,
    reversed_bags = FALSE,
    exact_boundary_point = FALSE
) {
  base_t <- as.POSIXct(paste0(date_chr, " 10:00:00"), tz = "Europe/Zurich")
  dur_s  <- dur_min * 60
  bag_ends <- base_t + (1:4) * dur_s

  lv <- tibble::tibble(
    chamber_id               = 1L,
    bag_nr                   = 1:4,
    datetime_measurement     = bag_ends,
    measurement_duration_min = dur_min
  )

  # Target true concentrations at t_min = (3.25, 7.00, 10.75, 14.50)
  tp <- TIME_POINTS$time_min
  if (reversed_bags) tp <- rev(tp)

  co2_vals <- 420 + slope_co2 * tp
  n2o_vals <- 0.340 + slope_n2o * tp
  ch4_vals <- 2.00 + slope_ch4 * tp

  rows <- vector("list", 4L)
  for (b in 1:4) {
    t_s <- bag_ends[b] - dur_s
    # 1 Hz readings from t_start + 1s .. bag_end - 1s (and optionally exact boundary)
    offs <- seq(1, dur_s - 1, by = 1)
    if (exact_boundary_point && b == 4L) {
      offs <- c(offs, dur_s)
    }
    ts <- t_s + offs
    # Inject synthetic first-30s lag artifact that is completely removed by cut_h = 40
    lag_bump <- ifelse(offs <= 30, 100, 0)
    rows[[b]] <- tibble::tibble(
      date    = ts,
      CO2     = co2_vals[b] + lag_bump,
      N2O_dry = n2o_vals[b] + lag_bump * 0.001,
      CH4_dry = ch4_vals[b],
      H2O     = 1.2
    )
  }

  list(labview = lv, picarro = dplyr::bind_rows(rows))
}

test_that("Bug B regression: exact boundary timestamp is NOT leaked when cut_h = 180", {
  syn <- make_synthetic_chamber_data(exact_boundary_point = TRUE)
  s_row <- default_chamber_settings("2026-06-01", 1L)
  s_row$cut_h4 <- 180
  s_row$cut_t4 <- 0
  s_row$exclude_b4 <- FALSE # test strict inequality even without flag

  res_batch <- calculate_day_fluxes("2026-06-01", syn$labview, syn$picarro, s_row)$emissions
  res_ui    <- evaluate_single_chamber(syn$labview, syn$picarro, 1L, s_row)

  expect_equal(res_batch$nr_bags, 3)
  expect_equal(unique(res_ui$flux_preview$nr_bags), 3L)
  expect_false(4L %in% res_ui$bag_means$original_bag_nr)
})

test_that("Bug A regression: upsert_emissions completely removes rejected chambers without ghost rows", {
  tmp_dir <- tempfile("ghost_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  emi_path <- file.path(tmp_dir, "emissions.csv")
  bak_dir  <- file.path(tmp_dir, "backups")

  syn <- make_synthetic_chamber_data()
  # Export initially accepted chamber
  res_init <- calculate_day_fluxes("2026-06-01", syn$labview, syn$picarro, empty_gui_settings())$emissions
  upsert_emissions(emi_path, res_init, "2026-06-01", backup_dir = bak_dir)
  expect_equal(nrow(readr::read_csv(emi_path, show_col_types = FALSE)), 1L)

  # Reject whole chamber and re-export same date
  s_rej <- default_chamber_settings("2026-06-01", 1L)
  s_rej$reject_chamber <- TRUE
  res_rej <- calculate_day_fluxes("2026-06-01", syn$labview, syn$picarro, s_rej)$emissions
  expect_equal(nrow(res_rej), 0L)

  upsert_emissions(emi_path, res_rej, "2026-06-01", backup_dir = bak_dir)
  after <- readr::read_csv(emi_path, show_col_types = FALSE)
  expect_equal(nrow(after), 0L)
})

test_that("Bug E regression: handles 4-min durations and guarantees UI preview == batch export parity", {
  syn4 <- make_synthetic_chamber_data(dur_min = 4, slope_co2 = 3.5, slope_n2o = 0.008)
  s_def <- default_chamber_settings("2026-06-01", 1L)

  batch <- calculate_day_fluxes("2026-06-01", syn4$labview, syn4$picarro, s_def, chamber_size = "large")$emissions
  ui_ev <- evaluate_single_chamber(syn4$labview, syn4$picarro, 1L, s_def)

  expect_equal(batch$CO2_flux, 3.5, tolerance = 1e-10)
  expect_equal(batch$N2O_flux, 0.008, tolerance = 1e-10)
  expect_equal(batch$r2_CO2, 1.0, tolerance = 1e-12)
  expect_equal(batch$chamber_size, "large")
  expect_equal(batch$nr_bags, 4)

  ui_co2 <- ui_ev$flux_preview$flux_ppm_min[ui_ev$flux_preview$gas == "CO2"]
  expect_equal(ui_co2, batch$CO2_flux, tolerance = 1e-12)
})

test_that("Bag swap 4-3-2-1 recovers exact positive slope and flags reversed raw signal in screening", {
  syn_rev <- make_synthetic_chamber_data(slope_co2 = 2.5, reversed_bags = TRUE)

  # Uncorrected raw run shows negative slope -> anomaly screening flags POSSIBLE SWAP
  scr_raw <- screen_day_chambers("2026-06-01", syn_rev$labview, syn_rev$picarro, empty_gui_settings())
  expect_equal(scr_raw$qc_alert, "POSSIBLE SWAP (CO2 < 0)")
  expect_true(scr_raw$is_flagged)

  # Remap 4-3-2-1 restores exact +2.5 slope and R2 = 1
  s_fix <- default_chamber_settings("2026-06-01", 1L)
  s_fix$bag_pos1 <- 4L; s_fix$bag_pos2 <- 3L; s_fix$bag_pos3 <- 2L; s_fix$bag_pos4 <- 1L
  batch_fix <- calculate_day_fluxes("2026-06-01", syn_rev$labview, syn_rev$picarro, s_fix)$emissions
  expect_equal(batch_fix$CO2_flux, 2.5, tolerance = 1e-10)
  expect_equal(batch_fix$r2_CO2, 1.0, tolerance = 1e-12)

  scr_fix <- screen_day_chambers("2026-06-01", syn_rev$labview, syn_rev$picarro, s_fix)
  expect_equal(scr_fix$qc_alert, "OK (EDITED)")
  expect_false(scr_fix$is_flagged)
})
