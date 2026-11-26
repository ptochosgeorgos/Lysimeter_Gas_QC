# ==============================================================================
# R/anomaly_screening.R — Day-Level Anomaly Detection for Guided QC Triage
# ==============================================================================
# Screens all 32 lysimeters of a measurement day so technicians can inspect
# flagged anomalies first instead of clicking through ~90%+ intact chambers.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
})

#' Screen all chambers of a single day and flag suspect runs for priority QC
#'
#' Always returns one row per chamber present in `labview_day`, including
#' rejected chambers (so operators can review or un-reject them in the overview).
screen_day_chambers <- function(
    analysis_date,
    labview_day,
    picarro_day,
    settings_day = empty_gui_settings(),
    chamber_size = "small",
    min_points_per_bag = MIN_POINTS_PER_BAG,
    time_points = TIME_POINTS
) {
  d_chr <- format_iso_date(analysis_date)

  if (is.null(labview_day) || nrow(labview_day) == 0L) {
    return(tibble())
  }

  intervals <- compute_bag_intervals(labview_day, settings_day)

  bag_summary <- intervals %>%
    arrange(chamber_id, original_bag_nr) %>%
    group_by(chamber_id) %>%
    summarise(
      bag_order = paste(
        bag_nr[order(original_bag_nr)],
        collapse = "-"
      ),
      excluded_bags = {
        ex <- original_bag_nr[excluded_flag_or_cut(excluded, reject_chamber)]
        if (length(ex) == 0L) "none" else paste(sort(unique(ex)), collapse = ",")
      },
      reject_chamber = any(reject_chamber),
      valid_bag_perm = all(valid_bag_perm),
      .groups = "drop"
    )

  flux_res <- suppressWarnings(
    calculate_day_fluxes(
      analysis_date         = d_chr,
      labview_day           = labview_day,
      picarro_day           = picarro_day,
      settings_day          = settings_day,
      chamber_size          = chamber_size,
      min_points_per_bag    = min_points_per_bag,
      time_points           = time_points,
      drop_invalid_bag_perm = FALSE
    )
  )$emissions

  settings_meta <- if (!is.null(settings_day) && nrow(settings_day) > 0L) {
    settings_day %>%
      group_by(id_lysi) %>%
      slice_tail(n = 1L) %>%
      ungroup() %>%
      transmute(
        id_lysi       = as.integer(id_lysi),
        edited_in_gui = TRUE,
        note          = coalesce(as.character(note), ""),
        updated_by    = as.character(updated_by),
        updated_at    = as.character(updated_at)
      )
  } else {
    tibble(
      id_lysi       = integer(),
      edited_in_gui = logical(),
      note          = character(),
      updated_by    = character(),
      updated_at    = character()
    )
  }

  bag_summary %>%
    rename(id_lysi = chamber_id) %>%
    left_join(LYSI_METADATA, by = c("id_lysi" = "chamber_id")) %>%
    left_join(flux_res, by = "id_lysi") %>%
    left_join(settings_meta, by = "id_lysi") %>%
    mutate(
      date          = d_chr,
      edited_in_gui = coalesce(edited_in_gui, FALSE),
      note          = coalesce(note, ""),
      nr_bags       = coalesce(nr_bags, 0),
      excluded_bags = if_else(reject_chamber, "ALL", excluded_bags),
      qc_alert = case_when(
        reject_chamber                                                           ~ "REJECTED",
        !valid_bag_perm                                                          ~ "INVALID BAG ORDER",
        !is.na(CO2_flux) & CO2_flux < -0.5 & !is.na(r2_CO2) & r2_CO2 > 0.80      ~ "POSSIBLE SWAP (CO2 < 0)",
        is.na(CO2_flux) | CO2_flux < 0 | is.na(r2_CO2) | r2_CO2 <= 0.90          ~ "CHECK: CO2 R2 <= 0.90 / NEG",
        is.na(nr_bags) | nr_bags < 3                                             ~ "CHECK: < 3 BAGS",
        edited_in_gui                                                            ~ "OK (EDITED)",
        TRUE                                                                     ~ "OK"
      ),
      is_flagged = qc_alert %in% c(
        "INVALID BAG ORDER",
        "POSSIBLE SWAP (CO2 < 0)",
        "CHECK: CO2 R2 <= 0.90 / NEG",
        "CHECK: < 3 BAGS"
      )
    ) %>%
    select(
      id_lysi, soil_type, treatment, replicate,
      qc_alert, is_flagged, nr_bags,
      CO2_flux, r2_CO2, N2O_flux, r2_N2O, CH4_flux, r2_CH4,
      bag_order, excluded_bags, edited_in_gui, note, updated_by, updated_at
    ) %>%
    arrange(desc(is_flagged), id_lysi)
}

# Helper for cleaner excluded_bags summary when whole chamber is rejected
excluded_flag_or_cut <- function(excluded, reject_chamber) {
  excluded & !reject_chamber
}
