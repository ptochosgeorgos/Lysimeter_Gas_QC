# ==============================================================================
# R/plotting.R — Visual QC Plotting (Strictly Coupled to flux_engine.R Output)
# ==============================================================================
# Plots the EXACT `evaluate_single_chamber()` result, making Plot vs. Export
# divergence impossible by construction.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

GAS_COLORS <- c(
  "CO2"     = "#1f2937",
  "CH4_dry" = "#15803d",
  "N2O_dry" = "#dc2626",
  "H2O"     = "#2563eb"
)

GAS_LABELS <- c(
  "CO2"     = "CO\u2082 [ppm]",
  "N2O_dry" = "N\u2082O (dry) [ppm]",
  "CH4_dry" = "CH\u2084 (dry) [ppm]",
  "H2O"     = "H\u2082O [%]"
)

#' Render 4-gas stacked QC diagnostic plot for one lysimeter chamber
plot_chamber_qc <- function(eval_res, analysis_date, chamber_id, chamber_meta = NULL, rejected = FALSE) {
  pts   <- eval_res$points
  iv    <- eval_res$intervals
  means <- eval_res$bag_means

  if (is.null(pts) || nrow(pts) == 0L) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = "No Picarro data found in chamber time window.", size = 5) +
        theme_void()
    )
  }

  # Order facets consistently
  gas_order <- intersect(c("CO2", "N2O_dry", "CH4_dry", "H2O"), unique(pts$gas))
  pts <- pts %>% mutate(gas = factor(gas, levels = gas_order))
  if (nrow(means) > 0L) {
    means <- means %>% mutate(gas = factor(gas, levels = gas_order))
  }

  kept_iv <- iv %>% filter(!excluded, final_start < final_end)
  excl_iv <- iv %>% filter(excluded)

  sub_parts <- character()
  if (!is.null(chamber_meta) && nrow(chamber_meta) >= 1L) {
    sub_parts <- c(
      sub_parts,
      sprintf("Soil: %s | Treatment: %s | Rep: %s",
              chamber_meta$soil_type[1L], chamber_meta$treatment[1L], chamber_meta$replicate[1L])
    )
  }
  if (isTRUE(rejected)) {
    sub_parts <- c(sub_parts, "CHAMBER REJECTED (excluded from export)")
  } else if (nrow(excl_iv) > 0L) {
    sub_parts <- c(sub_parts, sprintf("Excluded bag(s): %s", paste(excl_iv$original_bag_nr, collapse = ", ")))
  }

  p <- ggplot(pts, aes(x = date, y = conc)) +
    {
      if (nrow(excl_iv) > 0L) {
        geom_rect(
          data = excl_iv,
          aes(xmin = measurement_start, xmax = measurement_end, ymin = -Inf, ymax = Inf),
          inherit.aes = FALSE,
          fill = "#ef4444",
          alpha = 0.08
        )
      }
    } +
    geom_point(aes(color = gas, shape = factor(bag_nr), alpha = status), size = 1.6) +
    {
      if (nrow(kept_iv) > 0L) {
        list(
          geom_vline(data = kept_iv, aes(xintercept = final_start), color = "grey45", linetype = "dotted"),
          geom_vline(data = kept_iv, aes(xintercept = final_end),   color = "grey45", linetype = "dotted")
        )
      }
    } +
    {
      if (nrow(means) > 0L) {
        geom_segment(
          data = means,
          aes(x = final_start, xend = final_end, y = mean_conc, yend = mean_conc),
          color = "black", linewidth = 1.15, alpha = 0.85
        )
      }
    } +
    scale_color_manual(values = GAS_COLORS, guide = "none") +
    scale_shape_manual(values = c("1" = 16, "2" = 17, "3" = 15, "4" = 18), name = "Assigned Bag #") +
    scale_alpha_manual(values = c("kept" = 0.85, "removed" = 0.12), name = "Point Status") +
    facet_wrap(~ gas, ncol = 1, scales = "free_y", labeller = as_labeller(GAS_LABELS)) +
    labs(
      x        = "Picarro Timestamp (Europe/Zurich)",
      y        = "Concentration",
      title    = sprintf("Lysimeter %s  |  %s", chamber_id, format_iso_date(analysis_date)),
      subtitle = paste(sub_parts, collapse = "  —  ")
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position  = "top",
      strip.text       = element_text(face = "bold", hjust = 0),
      panel.grid.minor = element_blank(),
      plot.subtitle    = element_text(color = if (isTRUE(rejected)) "#b91c1c" else "grey35",
                                      face  = if (isTRUE(rejected)) "bold" else "plain")
    )

  p
}
