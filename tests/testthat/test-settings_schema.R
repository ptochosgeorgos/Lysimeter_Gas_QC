test_that("Legacy 14-column GUI.csv migrates exclusions and chamber rejections cleanly", {
  legacy_raw <- tibble::tibble(
    date = c("2026-02-03", "2026-02-24", "2026-03-10"),
    chamber_id = c("1", "2", "5"),
    cut_h1 = c("180", "40", "40"), cut_t1 = c("0", "0", "0"),
    cut_h2 = c("180", "40", "40"), cut_t2 = c("0", "0", "0"),
    cut_h3 = c("180", "40", "40"), cut_t3 = c("0", "0", "0"),
    cut_h4 = c("180", "180", "40"), cut_t4 = c("0", "0", "0"),
    bag_pos1 = c("1", "1", "4"), bag_pos2 = c("2", "2", "3"),
    bag_pos3 = c("3", "3", "2"), bag_pos4 = c("4", "4", "1")
  )

  norm <- normalize_gui_settings(legacy_raw)
  expect_equal(names(norm), GUI_SCHEMA_COLS)
  expect_equal(norm$id_lysi, c(1L, 2L, 5L))
  expect_true(norm$reject_chamber[1])
  expect_equal(c(norm$exclude_b1[2], norm$exclude_b2[2], norm$exclude_b3[2], norm$exclude_b4[2]),
               c(FALSE, FALSE, FALSE, TRUE))
  expect_false(norm$reject_chamber[2])
  expect_equal(c(norm$bag_pos1[3], norm$bag_pos2[3], norm$bag_pos3[3], norm$bag_pos4[3]), c(4L, 3L, 2L, 1L))
})

test_that("validate_chamber_settings rejects invalid bag permutations, dates, IDs, and 180s slider abuse", {
  base_row <- default_chamber_settings("2026-11-26", 12L)
  expect_true(validate_chamber_settings(base_row)$ok)

  # Duplicate bag_pos (Bug C: 1, 2, 3, 2)
  dup_pos <- base_row
  dup_pos$bag_pos4 <- 2L
  v_dup <- validate_chamber_settings(dup_pos)
  expect_false(v_dup$ok)
  expect_match(paste(v_dup$errors, collapse = " "), "permutation")

  # NA bag_pos
  na_pos <- base_row
  na_pos$bag_pos2 <- NA_integer_
  expect_false(validate_chamber_settings(na_pos)$ok)

  # Non-ISO date
  bad_date <- base_row
  bad_date$date <- "04/05/2026"
  expect_false(validate_chamber_settings(bad_date)$ok)

  # Invalid lysimeter ID
  bad_id <- base_row
  bad_id$id_lysi <- 33L
  expect_false(validate_chamber_settings(bad_id)$ok)

  # Full cut without Exclude checkbox
  bad_cut <- base_row
  bad_cut$cut_h1 <- 180
  bad_cut$cut_t1 <- 0
  bad_cut$exclude_b1 <- FALSE
  v_cut <- validate_chamber_settings(bad_cut)
  expect_false(v_cut$ok)
  expect_match(paste(v_cut$errors, collapse = " "), "Exclude")

  # Valid full cut when exclude_b1 = TRUE
  bad_cut$exclude_b1 <- TRUE
  expect_true(validate_chamber_settings(bad_cut)$ok)

  # Valid swap 4-3-2-1
  swap <- base_row
  swap$bag_pos1 <- 4L; swap$bag_pos2 <- 3L; swap$bag_pos3 <- 2L; swap$bag_pos4 <- 1L
  expect_true(validate_chamber_settings(swap)$ok)
})

test_that("upsert_gui_setting stamps audit metadata and preserves existing rows atomically", {
  tmp_dir <- tempfile("gui_test_")
  dir.create(tmp_dir, recursive = TRUE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  gui_path <- file.path(tmp_dir, "GUI.csv")
  bak_dir  <- file.path(tmp_dir, "backups")

  e1 <- default_chamber_settings("2026-11-26", 1L)
  e1$note <- "Bag 2 leak"
  e1$exclude_b2 <- TRUE

  upsert_gui_setting(gui_path, e1, backup_dir = bak_dir, user = "tester")
  res1 <- read_gui_settings(gui_path)
  expect_equal(nrow(res1), 1L)
  expect_equal(res1$updated_by, "tester")
  expect_true(nzchar(res1$updated_at))
  expect_equal(res1$note, "Bag 2 leak")

  e2 <- default_chamber_settings("2026-11-26", 2L)
  upsert_gui_setting(gui_path, e2, backup_dir = bak_dir, user = "tester2")
  res2 <- read_gui_settings(gui_path)
  expect_equal(nrow(res2), 2L)
  expect_gte(length(list.files(bak_dir)), 1L)
})
