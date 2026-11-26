test_that("compute_flux_mdf matches exact OLS SE theory via Monte Carlo and isolates sqrt(n-1) bug", {
  set.seed(20261126)
  t_sec <- TIME_POINTS$time_min * 60
  sigma_ppb <- 4.88
  n_sim <- 20000L

  # Analytical SE formula check vs buggy sqrt((n-1) * SS_tt)
  mdf_ok  <- compute_flux_mdf(sigma_ppb = sigma_ppb, time_sec = t_sec, buggy_n_minus_1 = FALSE)
  mdf_bug <- compute_flux_mdf(sigma_ppb = sigma_ppb, time_sec = t_sec, buggy_n_minus_1 = TRUE)

  expect_equal(mdf_ok$se_slope_ppb_s / mdf_bug$se_slope_ppb_s, rep(sqrt(3), 2), tolerance = 1e-12)
  expect_equal(mdf_ok$mdf_nmol_m2_s, c(0.27157, 0.50434), tolerance = 1e-4)

  # Empirical Monte Carlo check: simulate pure zero-flux Gaussian noise
  x_c <- t_sec - mean(t_sec)
  ss_tt <- sum(x_c^2)
  y_mat <- matrix(rnorm(4L * n_sim, mean = 0, sd = sigma_ppb), nrow = 4L)
  slopes <- as.numeric(crossprod(x_c, y_mat)) / ss_tt

  expect_equal(sd(slopes), mdf_ok$se_slope_ppb_s[1L], tolerance = 0.03 * mdf_ok$se_slope_ppb_s[1L])
})

test_that("gasfluxes kappa.max recovers true initial flux f0 on concave HMR curve while guarding noise", {
  # Construct exact Hutchinson-Mosier curve above MDF:
  # C(t) = C0 + (phi - C0) * (1 - exp(-kappa * t)), initial slope = kappa * (phi - C0)
  rho_air <- 40.81
  radius  <- 0.30
  h       <- 0.35
  A       <- pi * radius^2
  V       <- A * h
  t_sec   <- TIME_POINTS$time_min * 60

  true_f0_nmol <- 6.0
  kappa_true   <- 0.0015 # s^-1
  dCdt_0_ppb_s <- true_f0_nmol / (rho_air * h)
  phi_minus_C0 <- (dCdt_0_ppb_s / kappa_true) * rho_air # nmol / m^3 amplitude
  C0_nmol_m3   <- 340 * rho_air

  C_curve <- C0_nmol_m3 + phi_minus_C0 * (1 - exp(-kappa_true * t_sec))

  dt_curve <- data.table::data.table(
    flux_id   = rep("hmr_curve_1", 4L),
    time_hr   = t_sec / 3600,
    C_nmol_m3 = C_curve,
    V         = V,
    A         = A
  )

  # Add a second pure-noise zero-flux curve with small flux < MDF to test kappa.max guard
  set.seed(42)
  C_noise <- C0_nmol_m3 + rnorm(4L, mean = 0, sd = 4.88 * rho_air)
  dt_noise <- data.table::data.table(
    flux_id   = rep("zero_noise_2", 4L),
    time_hr   = t_sec / 3600,
    C_nmol_m3 = C_noise,
    V         = V,
    A         = A
  )

  gf_in <- data.table::rbindlist(list(dt_curve, dt_noise))
  gf_res <- suppressWarnings(suppressMessages(
    gasfluxes::gasfluxes(
      dat = gf_in, .id = "flux_id", .V = "V", .A = "A",
      .times = "time_hr", .C = "C_nmol_m3",
      methods = c("linear", "robust linear", "HMR"),
      plot = FALSE, verbose = FALSE
    )
  ))

  mdf <- compute_flux_mdf(z_crit = qnorm(0.975))$mdf_nmol_m2_s[1L]
  sel <- suppressWarnings(
    gasfluxes::selectfluxes(gf_res, select = "kappa.max", f.detect = mdf * 3600, t.meas = max(t_sec) / 3600)
  )

  row_curve <- sel[flux_id == "hmr_curve_1"]
  # Linear OLS severely underestimates concave initial flux (>25% negative bias)
  expect_lt(row_curve$linear.f0 / 3600, true_f0_nmol * 0.75)
  # kappa.max picks HMR and recovers true f0 within 5%
  expect_equal(row_curve$method, "HMR")
  expect_equal(row_curve$flux / 3600, true_f0_nmol, tolerance = 0.05 * true_f0_nmol)

  # Near-zero noisy chamber falls back to linear / robust linear (does not blow up)
  row_noise <- sel[flux_id == "zero_noise_2"]
  expect_true(row_noise$method %in% c("linear", "robust linear"))
})
