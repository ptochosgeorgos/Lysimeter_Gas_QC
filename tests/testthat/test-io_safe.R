test_that("parse_iso_date_strict accepts ISO strings and rejects ambiguous non-ISO formats", {
  expect_equal(parse_iso_date_strict("2026-11-26"), as.Date("2026-11-26"))
  expect_equal(parse_iso_date_strict("2026-11-26T12:00:00Z"), as.Date("2026-11-26"))
  expect_error(parse_iso_date_strict("26.11.2026"), "Non-ISO")
  expect_error(parse_iso_date_strict("11/26/2026"), "Non-ISO")
  expect_true(is.na(parse_iso_date_strict("not-a-date", allow_na = TRUE)))
})

test_that("write_csv_atomic creates rotating backups and prunes oldest beyond max_backups", {
  tmp_dir <- tempfile("io_safe_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  csv_path <- file.path(tmp_dir, "data.csv")
  bak_dir  <- file.path(tmp_dir, "backups")

  df1 <- tibble::tibble(a = 1:3, b = c("x", "y", "z"))
  write_csv_atomic(df1, csv_path, backup_dir = bak_dir, max_backups = 2L)
  expect_true(file.exists(csv_path))
  expect_equal(length(list.files(bak_dir)), 0L)

  for (k in 2:5) {
    Sys.sleep(0.05)
    dfk <- tibble::tibble(a = k, b = paste0("v", k))
    write_csv_atomic(dfk, csv_path, backup_dir = bak_dir, max_backups = 2L)
  }

  baks <- list.files(bak_dir)
  expect_equal(length(baks), 2L)
  expect_equal(readr::read_csv(csv_path, show_col_types = FALSE)$a, 5)
})
