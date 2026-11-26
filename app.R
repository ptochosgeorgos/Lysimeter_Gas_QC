# ==============================================================================
# app.R — Standalone Shiny QC Application for 32-Lysimeter Gas Fluxes
# ==============================================================================
# Replaces the brittle Quarto (`server: shiny`) wrapper (`app_old.qmd`).
# Compatible with local RStudio ("Run App"), Agroscope OOD, and Shiny Server.
#
# Execution mode is controlled via `LYSI_APP_MODE` env var:
#   - "sandbox" (DEFAULT): writes ONLY to ./sandbox_out/ (never touches server)
#   - "mp"               : writes to 03_Measurements/Gasmessung_MP/
#   - "production"       : writes to live Gasmessung/01_raw_data/GUI.csv &
#                          05_Database_Aug25/emissions.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(DT)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(readxl)
  library(lubridate)
  library(ggplot2)
  library(data.table)
  library(stringr)
  library(tibble)
})

# Locate project root cleanly whether launched via runApp() or Rscript
app_root <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)

source(file.path(app_root, "R", "config.R"),            local = TRUE)
source(file.path(app_root, "R", "io_safe.R"),           local = TRUE)
source(file.path(app_root, "R", "settings_schema.R"),   local = TRUE)
source(file.path(app_root, "R", "flux_engine.R"),       local = TRUE)
source(file.path(app_root, "R", "plotting.R"),          local = TRUE)
source(file.path(app_root, "R", "anomaly_screening.R"), local = TRUE)

paths <- resolve_paths(local_root = app_root)

# Seed local sandbox from read-only server snapshots without ever modifying server
if (paths$mode == "sandbox") {
  dir.create(dirname(paths$gui_csv), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(paths$gui_csv) && file.exists(paths$source_gui_csv)) {
    write_csv_atomic(read_gui_settings(paths$source_gui_csv), paths$gui_csv)
  }
  if (!file.exists(paths$emissions_csv) && file.exists(paths$source_emissions_csv)) {
    raw_src_emi <- readr::read_csv(
      paths$source_emissions_csv,
      col_types = cols(.default = col_character()),
      show_col_types = FALSE
    )
    write_csv_atomic(raw_src_emi, paths$emissions_csv)
  }
}

# Sync lazy per-day RDS cache (~1 MB/day instead of loading entire multi-year RDS)
if (file.exists(paths$monolithic_rds)) {
  sync_daily_rds_cache(paths$monolithic_rds, paths$daily_rds_dir)
}

available_dates_init <- list_available_dates(paths$daily_rds_dir)
if (length(available_dates_init) == 0L) {
  stop(
    "No prepared daily RDS files found in: ", paths$daily_rds_dir,
    "\nRun scripts/01_prepare_data.R or sync from prepared_data_all_days.rds.",
    call. = FALSE
  )
}

chamber_size_lookup <- read_chamber_size_lookup(paths$probenahmen_xlsx)

# --- UI -----------------------------------------------------------------------

mode_badge_class <- switch(
  paths$mode,
  sandbox    = "bg-info text-dark",
  mp         = "bg-warning text-dark",
  production = "bg-danger text-white"
)

ui <- bslib::page_sidebar(
  title = tags$div(
    class = "d-flex align-items-center gap-3 w-100",
    tags$span("Lysimeter Gas Flux QC", class = "fw-bold"),
    tags$span(toupper(paths$mode), class = paste("badge", mode_badge_class)),
    tags$small(
      class = "text-muted ms-auto d-none d-lg-inline",
      sprintf("GUI: %s | DB: %s", paths$gui_csv, paths$emissions_csv)
    )
  ),
  theme = bslib::bs_theme(version = 5, bootswatch = "flatly"),
  sidebar = bslib::sidebar(
    width = 390,
    open = "always",

    selectInput(
      "selected_date",
      "Measurement Date",
      choices  = format_iso_date(available_dates_init),
      selected = format_iso_date(available_dates_init[1L])
    ),

    tags$div(
      class = "row g-2 align-items-end mb-2",
      tags$div(
        class = "col-6",
        selectInput("selected_chamber", "Lysimeter", choices = NULL)
      ),
      tags$div(
        class = "col-6 pb-3 d-flex gap-1",
        actionButton("prev_chamber", "Prev", class = "btn-outline-secondary btn-sm flex-fill"),
        actionButton("next_chamber", "Next", class = "btn-outline-secondary btn-sm flex-fill"),
        actionButton("next_flagged", "Flagged", class = "btn-outline-warning btn-sm flex-fill",
                     title = "Jump to next flagged chamber on this date")
      )
    ),

    tags$hr(class = "my-2"),

    # Primary fault & bag-swap controls
    tags$div(
      class = "p-2 mb-2 border rounded bg-light",
      tags$div(class = "fw-semibold small text-uppercase text-muted mb-1", "Chamber & Bag Status"),
      checkboxInput("reject_chamber", "Reject Entire Chamber (exclude from export)", value = FALSE),
      tags$div(
        class = "row g-1",
        tags$div(class = "col-6", checkboxInput("exclude_b1", "Exclude Bag 1", FALSE)),
        tags$div(class = "col-6", checkboxInput("exclude_b2", "Exclude Bag 2", FALSE)),
        tags$div(class = "col-6", checkboxInput("exclude_b3", "Exclude Bag 3", FALSE)),
        tags$div(class = "col-6", checkboxInput("exclude_b4", "Exclude Bag 4", FALSE))
      )
    ),

    tags$div(
      class = "mb-2",
      tags$div(
        class = "d-flex justify-content-between align-items-center mb-1",
        tags$span("Bag Position Remap", class = "fw-semibold small text-uppercase text-muted"),
        tags$div(
          class = "d-flex gap-1",
          actionButton("reset_bag_order", "1-2-3-4", class = "btn-outline-secondary btn-sm py-0 px-2"),
          actionButton("reverse_bag_order", "4-3-2-1", class = "btn-outline-warning btn-sm py-0 px-2")
        )
      ),
      tags$div(
        class = "row g-1",
        tags$div(class = "col-3", numericInput("bag_pos1", "Raw 1", 1L, min = 1L, max = 4L, step = 1L)),
        tags$div(class = "col-3", numericInput("bag_pos2", "Raw 2", 2L, min = 1L, max = 4L, step = 1L)),
        tags$div(class = "col-3", numericInput("bag_pos3", "Raw 3", 3L, min = 1L, max = 4L, step = 1L)),
        tags$div(class = "col-3", numericInput("bag_pos4", "Raw 4", 4L, min = 1L, max = 4L, step = 1L))
      ),
      uiOutput("validation_msg")
    ),

    textInput(
      "note",
      "Audit Note",
      value = "",
      placeholder = "e.g., Bag 4 leaked; hoses reversed 4-3-2-1"
    ),

    # Secondary time-trim sliders tucked into an expandable accordion
    bslib::accordion(
      id = "adv_trim_acc",
      open = FALSE,
      class = "mb-2",
      bslib::accordion_panel(
        title = "Fine Time-Trim Sliders (Optional)",
        tags$div(
          class = "d-flex gap-1 mb-2",
          actionButton("preset_default_trim", "Default (40s / 0s)", class = "btn-outline-secondary btn-sm flex-fill"),
          actionButton("preset_plateau_trim", "Plateau (60s / 5s)", class = "btn-outline-info btn-sm flex-fill")
        ),
        sliderInput("cut_h1", "Head Bag 1 [s]", min = 0, max = 180, value = DEFAULT_CUT_HEAD, step = 1),
        sliderInput("cut_t1", "Tail Bag 1 [s]", min = 0, max = 180, value = DEFAULT_CUT_TAIL, step = 1),
        sliderInput("cut_h2", "Head Bag 2 [s]", min = 0, max = 180, value = DEFAULT_CUT_HEAD, step = 1),
        sliderInput("cut_t2", "Tail Bag 2 [s]", min = 0, max = 180, value = DEFAULT_CUT_TAIL, step = 1),
        sliderInput("cut_h3", "Head Bag 3 [s]", min = 0, max = 180, value = DEFAULT_CUT_HEAD, step = 1),
        sliderInput("cut_t3", "Tail Bag 3 [s]", min = 0, max = 180, value = DEFAULT_CUT_TAIL, step = 1),
        sliderInput("cut_h4", "Head Bag 4 [s]", min = 0, max = 180, value = DEFAULT_CUT_HEAD, step = 1),
        sliderInput("cut_t4", "Tail Bag 4 [s]", min = 0, max = 180, value = DEFAULT_CUT_TAIL, step = 1)
      )
    ),

    actionButton("save_cuts", "Save Chamber Settings", class = "btn-primary w-100 mb-2"),

    tags$hr(class = "my-2"),
    tags$div(class = "fw-semibold small text-uppercase text-muted mb-1", "Database Export"),
    selectizeInput(
      "export_dates",
      "Dates to Calculate & Export",
      choices  = format_iso_date(available_dates_init),
      multiple = TRUE,
      options  = list(placeholder = "Select measurement date(s)...")
    ),
    tags$div(
      class = "d-flex gap-1 mb-2",
      actionButton("select_new_dates", "Select New", class = "btn-outline-secondary btn-sm flex-fill"),
      actionButton("select_all_dates", "Select All", class = "btn-outline-secondary btn-sm flex-fill")
    ),
    actionButton("export_data", "Calculate & Save Fluxes", class = "btn-success w-100")
  ),

  bslib::navset_card_tab(
    id = "main_tabs",
    bslib::nav_panel(
      title = "Day Overview (32 Lysimeters)",
      value = "tab_overview",
      uiOutput("day_summary_strip"),
      tags$p(class = "text-muted small mb-2", "Click any row to inspect & edit that lysimeter in Chamber Visual QC."),
      DT::DTOutput("day_overview_table")
    ),
    bslib::nav_panel(
      title = "Chamber Visual QC",
      value = "tab_chamber",
      bslib::card(
        bslib::card_header("Live OLS Flux Preview (Identical to Batch Export Engine)"),
        tableOutput("live_flux_table"),
        uiOutput("audit_footer")
      ),
      bslib::card(
        full_screen = TRUE,
        plotOutput("main_plot", height = "680px")
      )
    )
  )
)

# --- SERVER -------------------------------------------------------------------

server <- function(input, output, session) {

  gui_db <- reactiveVal(read_gui_settings(paths$gui_csv))

  # Compute dates present in prepared daily cache vs emissions.csv for smart pre-selection
  get_new_dates <- function() {
    all_dates <- format_iso_date(list_available_dates(paths$daily_rds_dir))
    dates_in_db <- character()
    if (file.exists(paths$emissions_csv)) {
      db_dates <- readr::read_csv(
        paths$emissions_csv,
        col_select = "date",
        col_types = cols(.default = col_character()),
        show_col_types = FALSE
      )
      if (nrow(db_dates) > 0L) {
        dates_in_db <- unique(format_iso_date(parse_iso_date_strict(db_dates$date, allow_na = TRUE)))
      }
    }
    setdiff(all_dates, dates_in_db)
  }

  observe({
    new_d <- get_new_dates()
    if (length(new_d) > 0L) {
      updateSelectizeInput(session, "export_dates", selected = new_d)
      showNotification(sprintf("%d unexported date(s) auto-selected.", length(new_d)), type = "message", duration = 4)
    }
  })

  observeEvent(input$select_new_dates, {
    updateSelectizeInput(session, "export_dates", selected = get_new_dates())
  })
  observeEvent(input$select_all_dates, {
    all_d <- format_iso_date(list_available_dates(paths$daily_rds_dir))
    updateSelectizeInput(session, "export_dates", selected = all_d)
  })

  # Load ONLY the currently selected day (~1 MB) into RAM
  day_bundle <- reactive({
    req(input$selected_date)
    load_day_data(input$selected_date, paths$daily_rds_dir)
  })

  # Day-level anomaly table
  day_screening <- reactive({
    b <- day_bundle()
    d_chr <- format_iso_date(b$analysis_date)
    s_day <- gui_db() %>% filter(date == d_chr)

    ch_size <- "small"
    if (nrow(chamber_size_lookup) > 0L) {
      hit <- chamber_size_lookup %>% filter(date == as.Date(d_chr))
      if (nrow(hit) >= 1L) ch_size <- hit$chamber_size[1L]
    }

    screen_day_chambers(
      analysis_date = d_chr,
      labview_day   = b$labview_data_processed,
      picarro_day   = b$picarro_data_filtered,
      settings_day  = s_day,
      chamber_size  = ch_size
    )
  })

  # Update chamber dropdown when date changes, defaulting to first flagged chamber if any
  observeEvent(input$selected_date, {
    b <- day_bundle()
    chambers <- sort(unique(as.integer(b$labview_data_processed$chamber_id)))
    if (length(chambers) == 0L) return()

    scr <- day_screening()
    flagged_ids <- scr %>% filter(is_flagged) %>% pull(id_lysi)
    initial_sel <- if (length(flagged_ids) > 0L) flagged_ids[1L] else chambers[1L]

    updateSelectInput(
      session,
      "selected_chamber",
      choices  = chambers,
      selected = as.character(initial_sel)
    )
  })

  # Chamber duration for slider max limits (handles non-3-min protocols!)
  current_duration_sec <- reactive({
    req(input$selected_chamber)
    b <- day_bundle()
    lv <- b$labview_data_processed %>%
      filter(as.integer(chamber_id) == as.integer(input$selected_chamber))
    if ("measurement_duration_min" %in% names(lv) && nrow(lv) > 0L) {
      d_s <- suppressWarnings(as.numeric(lv$measurement_duration_min[1L]) * 60)
      if (!is.na(d_s) && d_s > 0) return(as.integer(round(d_s)))
    }
    DEFAULT_DURATION_S
  })

  # Navigation buttons
  observeEvent(input$prev_chamber, {
    req(input$selected_chamber)
    chambers <- sort(unique(as.integer(day_bundle()$labview_data_processed$chamber_id)))
    idx <- match(as.integer(input$selected_chamber), chambers)
    if (!is.na(idx) && idx > 1L) {
      updateSelectInput(session, "selected_chamber", selected = as.character(chambers[idx - 1L]))
    }
  })

  observeEvent(input$next_chamber, {
    req(input$selected_chamber)
    chambers <- sort(unique(as.integer(day_bundle()$labview_data_processed$chamber_id)))
    idx <- match(as.integer(input$selected_chamber), chambers)
    if (!is.na(idx) && idx < length(chambers)) {
      updateSelectInput(session, "selected_chamber", selected = as.character(chambers[idx + 1L]))
    }
  })

  observeEvent(input$next_flagged, {
    scr <- day_screening()
    flagged <- sort(scr %>% filter(is_flagged) %>% pull(id_lysi))
    if (length(flagged) == 0L) {
      showNotification("No flagged anomalies remaining on this date.", type = "message", duration = 2)
      return()
    }
    curr <- suppressWarnings(as.integer(input$selected_chamber))
    nxt <- flagged[flagged > curr]
    target <- if (length(nxt) > 0L) nxt[1L] else flagged[1L]
    updateSelectInput(session, "selected_chamber", selected = as.character(target))
    bslib::nav_select("main_tabs", "tab_chamber", session = session)
  })

  # Click row in Day Overview -> jump straight to Chamber Visual QC
  observeEvent(input$day_overview_table_rows_selected, {
    sel_row <- input$day_overview_table_rows_selected
    req(length(sel_row) == 1L)
    scr <- day_screening()
    if (sel_row <= nrow(scr)) {
      target_id <- scr$id_lysi[sel_row]
      updateSelectInput(session, "selected_chamber", selected = as.character(target_id))
      bslib::nav_select("main_tabs", "tab_chamber", session = session)
    }
  })

  # Populate UI controls from GUI.csv whenever (selected_date, selected_chamber, gui_db) changes
  observeEvent(list(input$selected_date, input$selected_chamber, gui_db()), {
    req(input$selected_date, input$selected_chamber)
    d_chr <- format_iso_date(input$selected_date)
    cid   <- as.integer(input$selected_chamber)
    dur_s <- current_duration_sec()

    match_row <- gui_db() %>% filter(date == d_chr, id_lysi == cid)
    s <- if (nrow(match_row) >= 1L) tail(match_row, 1L) else default_chamber_settings(d_chr, cid)

    updateCheckboxInput(session, "reject_chamber", value = isTRUE(s$reject_chamber))
    updateCheckboxInput(session, "exclude_b1", value = isTRUE(s$exclude_b1))
    updateCheckboxInput(session, "exclude_b2", value = isTRUE(s$exclude_b2))
    updateCheckboxInput(session, "exclude_b3", value = isTRUE(s$exclude_b3))
    updateCheckboxInput(session, "exclude_b4", value = isTRUE(s$exclude_b4))

    updateNumericInput(session, "bag_pos1", value = s$bag_pos1)
    updateNumericInput(session, "bag_pos2", value = s$bag_pos2)
    updateNumericInput(session, "bag_pos3", value = s$bag_pos3)
    updateNumericInput(session, "bag_pos4", value = s$bag_pos4)

    updateTextInput(session, "note", value = coalesce(s$note, ""))

    updateSliderInput(session, "cut_h1", max = dur_s, value = min(s$cut_h1, dur_s))
    updateSliderInput(session, "cut_t1", max = dur_s, value = min(s$cut_t1, dur_s))
    updateSliderInput(session, "cut_h2", max = dur_s, value = min(s$cut_h2, dur_s))
    updateSliderInput(session, "cut_t2", max = dur_s, value = min(s$cut_t2, dur_s))
    updateSliderInput(session, "cut_h3", max = dur_s, value = min(s$cut_h3, dur_s))
    updateSliderInput(session, "cut_t3", max = dur_s, value = min(s$cut_t3, dur_s))
    updateSliderInput(session, "cut_h4", max = dur_s, value = min(s$cut_h4, dur_s))
    updateSliderInput(session, "cut_t4", max = dur_s, value = min(s$cut_t4, dur_s))
  }, ignoreInit = TRUE)

  # Quick presets
  observeEvent(input$reset_bag_order, {
    for (k in 1:4) updateNumericInput(session, paste0("bag_pos", k), value = k)
  })
  observeEvent(input$reverse_bag_order, {
    rev_vals <- 4:1
    for (k in 1:4) updateNumericInput(session, paste0("bag_pos", k), value = rev_vals[k])
  })
  observeEvent(input$preset_default_trim, {
    for (k in 1:4) {
      updateSliderInput(session, paste0("cut_h", k), value = DEFAULT_CUT_HEAD)
      updateSliderInput(session, paste0("cut_t", k), value = DEFAULT_CUT_TAIL)
    }
  })
  observeEvent(input$preset_plateau_trim, {
    for (k in 1:4) {
      updateSliderInput(session, paste0("cut_h", k), value = PLATEAU_CUT_HEAD)
      updateSliderInput(session, paste0("cut_t", k), value = PLATEAU_CUT_TAIL)
    }
  })

  # Current 1-row settings entry constructed from active UI inputs
  current_ui_entry <- reactive({
    req(input$selected_date, input$selected_chamber)
    tibble(
      date           = format_iso_date(input$selected_date),
      id_lysi        = as.integer(input$selected_chamber),
      cut_h1         = as.numeric(input$cut_h1), cut_t1 = as.numeric(input$cut_t1),
      cut_h2         = as.numeric(input$cut_h2), cut_t2 = as.numeric(input$cut_t2),
      cut_h3         = as.numeric(input$cut_h3), cut_t3 = as.numeric(input$cut_t3),
      cut_h4         = as.numeric(input$cut_h4), cut_t4 = as.numeric(input$cut_t4),
      bag_pos1       = suppressWarnings(as.integer(input$bag_pos1)),
      bag_pos2       = suppressWarnings(as.integer(input$bag_pos2)),
      bag_pos3       = suppressWarnings(as.integer(input$bag_pos3)),
      bag_pos4       = suppressWarnings(as.integer(input$bag_pos4)),
      exclude_b1     = isTRUE(input$exclude_b1),
      exclude_b2     = isTRUE(input$exclude_b2),
      exclude_b3     = isTRUE(input$exclude_b3),
      exclude_b4     = isTRUE(input$exclude_b4),
      reject_chamber = isTRUE(input$reject_chamber),
      note           = coalesce(as.character(input$note), ""),
      updated_by     = NA_character_,
      updated_at     = NA_character_
    )
  })

  current_validation <- reactive({
    validate_chamber_settings(current_ui_entry(), duration_sec = current_duration_sec())
  })

  output$validation_msg <- renderUI({
    v <- current_validation()
    if (v$ok) return(NULL)
    tags$div(
      class = "alert alert-danger py-1 px-2 mt-1 mb-0 small",
      HTML(paste(htmltools::htmlEscape(v$errors), collapse = "<br>"))
    )
  })

  # Single reactive evaluation feeding BOTH plot and live regression preview
  chamber_eval <- reactive({
    req(input$selected_chamber)
    b <- day_bundle()
    evaluate_single_chamber(
      labview_day      = b$labview_data_processed,
      picarro_day      = b$picarro_data_filtered,
      chamber_id       = as.integer(input$selected_chamber),
      chamber_settings = current_ui_entry()
    )
  })

  # Outputs: Day Overview
  output$day_summary_strip <- renderUI({
    scr <- day_screening()
    if (nrow(scr) == 0L) return(NULL)
    n_tot  <- nrow(scr)
    n_flag <- sum(scr$is_flagged, na.rm = TRUE)
    n_rej  <- sum(scr$qc_alert == "REJECTED", na.rm = TRUE)
    n_edit <- sum(scr$edited_in_gui, na.rm = TRUE)
    tags$div(
      class = "d-flex flex-wrap gap-2 mb-2",
      tags$span(sprintf("Chambers: %d", n_tot), class = "badge bg-secondary"),
      tags$span(
        sprintf("Flagged Anomalies: %d", n_flag),
        class = if (n_flag > 0L) "badge bg-warning text-dark" else "badge bg-success"
      ),
      tags$span(sprintf("Edited in GUI: %d", n_edit), class = "badge bg-info text-dark"),
      tags$span(sprintf("Rejected: %d", n_rej), class = "badge bg-danger")
    )
  })

  output$day_overview_table <- DT::renderDT({
    scr <- day_screening()
    if (nrow(scr) == 0L) return(NULL)

    disp <- scr %>%
      transmute(
        Lysimeter   = id_lysi,
        Soil        = soil_type,
        Treatment   = treatment,
        Status      = qc_alert,
        Bags        = nr_bags,
        `CO2 Slope` = round(CO2_flux, 3),
        `CO2 R2`    = round(r2_CO2, 3),
        `N2O Slope` = signif(N2O_flux, 3),
        `N2O R2`    = round(r2_N2O, 3),
        Order       = bag_order,
        Excluded    = excluded_bags,
        Note        = note
      )

    DT::datatable(
      disp,
      selection = "single",
      rownames  = FALSE,
      options   = list(pageLength = 32, dom = "ft", scrollX = TRUE)
    ) %>%
      DT::formatStyle(
        "Status",
        backgroundColor = DT::styleEqual(
          c("REJECTED", "INVALID BAG ORDER", "POSSIBLE SWAP (CO2 < 0)",
            "CHECK: CO2 R2 <= 0.90 / NEG", "CHECK: < 3 BAGS", "OK (EDITED)", "OK"),
          c("#f8d7da", "#f8d7da", "#ffe5b4", "#fff3cd", "#fff3cd", "#cff4fc", "#d1e7dd")
        )
      )
  })

  # Outputs: Live OLS Preview & Diagnostic Plot
  output$live_flux_table <- renderTable({
    ev <- chamber_eval()
    fp <- ev$flux_preview
    if (nrow(fp) == 0L) {
      return(tibble(Message = "No valid bags retained for OLS regression."))
    }
    fp %>%
      transmute(
        Gas           = c("CO2" = "CO2", "N2O_dry" = "N2O", "CH4_dry" = "CH4")[gas],
        `Slope [ppm/min]` = signif(flux_ppm_min, 4),
        `R2`          = round(r2, 4),
        SE            = signif(se, 3),
        `p-value`     = signif(p_value, 3),
        `Bags`        = nr_bags,
        `Min Pts/Bag` = min_pts_bag,
        `CO2 R2 Check` = if_else(
          gas == "CO2",
          if_else(!is.na(r2) & r2 > 0.90 & flux_ppm_min >= 0, "PASS", "FAIL"),
          "—"
        )
      )
  }, striped = TRUE, bordered = TRUE, spacing = "xs", width = "100%")

  output$audit_footer <- renderUI({
    req(input$selected_date, input$selected_chamber)
    m <- gui_db() %>%
      filter(date == format_iso_date(input$selected_date), id_lysi == as.integer(input$selected_chamber))
    if (nrow(m) == 0L) {
      return(tags$small(class = "text-muted", "Not yet customized in GUI.csv (using default 40s / 0s settings)."))
    }
    row <- tail(m, 1L)
    tags$small(
      class = "text-muted",
      sprintf(
        "Saved in GUI.csv | by: %s | at: %s",
        coalesce(row$updated_by, "legacy"),
        coalesce(row$updated_at, "pre-refactor")
      )
    )
  })

  output$main_plot <- renderPlot({
    req(input$selected_date, input$selected_chamber)
    cid <- as.integer(input$selected_chamber)
    meta <- LYSI_METADATA %>% filter(chamber_id == cid)
    plot_chamber_qc(
      eval_res      = chamber_eval(),
      analysis_date = input$selected_date,
      chamber_id    = cid,
      chamber_meta  = meta,
      rejected      = isTRUE(input$reject_chamber)
    )
  })

  # Save Chamber Settings -> atomic upsert to GUI.csv
  observeEvent(input$save_cuts, {
    entry <- current_ui_entry()
    v <- validate_chamber_settings(entry, duration_sec = current_duration_sec())
    if (!v$ok) {
      showNotification(paste(v$errors, collapse = " "), type = "error", duration = 8)
      return()
    }

    tryCatch({
      updated <- upsert_gui_setting(
        path         = paths$gui_csv,
        entry        = entry,
        backup_dir   = paths$backup_dir,
        duration_sec = current_duration_sec()
      )
      gui_db(updated)
      showNotification(
        sprintf("Saved settings for Lysimeter %d (%s).", entry$id_lysi, entry$date),
        type = "message",
        duration = 3
      )
    }, error = function(e) {
      showNotification(paste("Save failed:", e$message), type = "error", duration = 10)
    })
  })

  # Calculate & Save Fluxes -> headless flux_engine + ghost-free atomic upsert
  observeEvent(input$export_data, {
    sel_dates <- input$export_dates
    if (length(sel_dates) == 0L) {
      showNotification("Select at least one date to export.", type = "warning", duration = 4)
      return()
    }

    withProgress(message = "Calculating fluxes...", value = 0, {
      res <- tryCatch({
        calculate_multi_day_fluxes(
          dates               = sel_dates,
          daily_dir           = paths$daily_rds_dir,
          settings_db         = gui_db(),
          chamber_size_lookup = chamber_size_lookup,
          progress_cb = function(i, n, d_chr) {
            incProgress(1 / n, detail = sprintf("%s (%d/%d)", d_chr, i, n))
          }
        )
      }, error = function(e) {
        showNotification(paste("Calculation failed:", e$message), type = "error", duration = 10)
        NULL
      })
      req(!is.null(res))

      tryCatch({
        upsert_emissions(
          path_emissions = paths$emissions_csv,
          new_emissions  = res$emissions,
          exported_dates = sel_dates,
          backup_dir     = paths$backup_dir
        )
        showNotification(
          sprintf("Exported %d chamber-rows across %d date(s) to %s.",
                  nrow(res$emissions), length(sel_dates), basename(paths$emissions_csv)),
          type = "message",
          duration = 6
        )
      }, error = function(e) {
        showNotification(paste("Export write failed:", e$message), type = "error", duration = 10)
      })
    })
  })
}

shinyApp(ui = ui, server = server)
