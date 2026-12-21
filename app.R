# Prefer English for R and package diagnostics in the app and its workers.
Sys.setenv(LANGUAGE = "en")

library(shiny)
library(bslib)
library(ggplot2)
library(DT)
library(zip)

# Resolve all bundled resources relative to the application directory.
# Connect Cloud starts app.R from this directory, so no Mac-specific path is needed.
APP_DIR <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)

source(file.path(APP_DIR, "R", "graphics_devices.R"), local = TRUE)
source(file.path(APP_DIR, "R", "helpers.R"), local = TRUE)
source(file.path(APP_DIR, "R", "home_editor.R"), local = TRUE)
source(file.path(APP_DIR, "R", "page_editor.R"), local = TRUE)
source(file.path(APP_DIR, "R", "view_files.R"), local = TRUE)
source(file.path(APP_DIR, "R", "run_analysis.R"), local = TRUE)
source(file.path(APP_DIR, "R", "protein_query.R"), local = TRUE)
source(file.path(APP_DIR, "R", "query_heatmap.R"), local = TRUE)
source(file.path(APP_DIR, "R", "query_excel.R"), local = TRUE)

options(shiny.maxRequestSize = 100 * 1024^2)

# Server-wide analysis queue. Every analysis starts two extra R processes and needs a lot of memory,
# so running several at once on one server can exhaust it and kill every session. Only
# PATHWAYSTAGER_MAX_CONCURRENT analyses (default 1) run at a time; the others wait in arrival order.
# The queue is shared by all sessions in this R process.
ANALYSIS_QUEUE <- new.env(parent = emptyenv())
ANALYSIS_QUEUE$running <- character()
ANALYSIS_QUEUE$waiting <- character()
ANALYSIS_QUEUE$max_running <- local({
  n <- suppressWarnings(as.integer(Sys.getenv("PATHWAYSTAGER_MAX_CONCURRENT", "1")))
  if (is.na(n) || n < 1L) 1L else n
})
# TRUE when `id` may start now; otherwise `id` is (kept) in the waiting line.
analysis_queue_acquire <- function(id) {
  q <- ANALYSIS_QUEUE
  if (id %in% q$running) return(TRUE)
  if (!id %in% q$waiting) q$waiting <- c(q$waiting, id)
  if (length(q$running) < q$max_running && identical(q$waiting[1], id)) {
    q$waiting <- q$waiting[-1]
    q$running <- c(q$running, id)
    return(TRUE)
  }
  FALSE
}
analysis_queue_position <- function(id) match(id, ANALYSIS_QUEUE$waiting)
analysis_queue_release <- function(id) {
  ANALYSIS_QUEUE$running <- setdiff(ANALYSIS_QUEUE$running, id)
  ANALYSIS_QUEUE$waiting <- setdiff(ANALYSIS_QUEUE$waiting, id)
  invisible(NULL)
}

# Shorten a long failure message for the on-screen notification, keeping its first line and its end,
# where the actual error is. The full message is still written to the server log.
shorten_failure_message <- function(text, head_chars = 400L, tail_chars = 2000L) {
  if (nchar(text) <= head_chars + tail_chars + 50L) return(text)
  paste0(substr(text, 1L, head_chars), "\n…\n", substr(text, nchar(text) - tail_chars + 1L, nchar(text)))
}

PAGE_EDITOR_ENABLED <- identical(Sys.getenv("PATHWAYSTAGER_LOCAL_PAGE_EDITOR"), "1")
home_settings <- read_home_settings(APP_DIR)

ui <- page_navbar(
  title = uiOutput("home_brand_display", inline = TRUE),
  window_title = "PathwayStageR",
  id = "main_nav",
  theme = bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#58736A",
    secondary = "#DCE5E1",
    base_font = font_google("Inter"),
    heading_font = font_google("Inter")
  ),

  nav_panel(
    "Home",
    uiOutput("home_page")
  ),

  nav_panel(
    "Analysis",
    uiOutput("analysis_runtime_notice"),
    layout_sidebar(
      sidebar = sidebar(
        width = 340,
        h4("1. Analysis settings"),
        selectInput(
          "analysis_type",
          "Pathway source",
          choices = c("IPA" = "ipa", "Reactome" = "reactome"),
          selected = "ipa"
        ),

        conditionalPanel(
          condition = "input.analysis_type == 'reactome'",
          radioButtons(
            "reactome_input_type",
            "Reactome input",
            choices = c(
              "Significant Protein ID or Gene" = "identifiers",
              "Reactome website pathway result" = "pathway_result"
            ),
            selected = "identifiers"
          )
        ),

        div(
          class = "species-note",
          tags$b("Species handling"),
          tags$p(
            "Species handling follows the selected workflow. ",
            "IPA results are analyzed exactly as exported, without changing the species used in IPA. ",
            "Reactome website results must be generated with “Project to human” selected, whereas Protein ID/Gene inputs are automatically submitted using Reactome projection to human."
          )
        ),

        numericInput(
          "p_cutoff",
          "Pathway P-value cutoff",
          value = 0.05,
          min = 0,
          max = 1,
          step = 0.01
        ),
        numericInput("fc_cutoff", "Minimum |log2FC| for candidates", value = 1, min = 0, step = 0.1),
        numericInput("protein_p_cutoff", "Protein P-value cutoff for candidates", value = 0.05, min = 0, max = 1, step = .01),
        numericInput("top_n", "Top candidates per comparison", value = 10, min = 1, max = 100, step = 1),
        tags$small("|log2FC|: 1 means a twofold change. Protein cutoffs select candidates; queries retain all input rows; non-candidate queries receive E/S/A scores with P(p)=0. Click Run analysis to apply new settings."),

        tags$fieldset(
          class = "score-weight-panel",
          tags$legend("Scoring weights"),
          p(class = "score-weight-default",
            strong("Default: 50% molecular · 50% pathway"),
            tags$br(), "E, S and A each receive 50/3% of the total."),
          checkboxInput("individual_weights", "Set E, S and A individually", value = FALSE),
          div(
            class = "score-weight-section",
            textOutput("molecular_weight_heading"),
            conditionalPanel(
              condition = "!input.individual_weights",
              numericInput("weight_molecular", "Molecular weight (%)", value = 50,
                           min = 0, max = 100, step = "any"),
              textOutput("equal_component_weights")
            ),
            conditionalPanel(
              condition = "input.individual_weights",
              numericInput("weight_e", "E · Effect size (%)", default_score_weights()[["E"]], min = 0, max = 100, step = "any"),
              numericInput("weight_s", "S · Significance (%)", default_score_weights()[["S"]], min = 0, max = 100, step = "any"),
              numericInput("weight_a", "A · Abundance (%)", default_score_weights()[["A"]], min = 0, max = 100, step = "any")
            )
          ),
          div(
            class = "score-weight-section",
            textOutput("pathway_weight_heading"),
            tags$small("Calculated automatically from the remaining weight.")
          ),
          tags$small(textOutput("score_weight_status"))
        ),
        checkboxGroupInput(
          "outputs",
          "Output formats",
          choices = c(
            "Excel" = "xlsx",
            "PNG" = "png",
            "PDF" = "pdf",
            "SVG" = "svg"
          ),
          selected = c("xlsx", "png", "pdf", "svg")
        ),
        hr(),
        h4("2. Upload files"),
        uiOutput("upload_guidance"),
        fileInput(
          "input_files",
          NULL,
          multiple = FALSE,
          accept = ".xlsx"
        ),
        uiOutput("example_download_button"),
        hr(),
        actionButton("run_analysis", "Run analysis", class = "btn btn-primary w-100"),
        uiOutput("status_badge")
      ),

      card(
        class = "uploaded-files-card",
        full_screen = TRUE,
        card_header("Uploaded files"),
        DTOutput("uploaded_files_table")
      ),
      card(
        class = "overall-preview-card",
        full_screen = TRUE,
        card_header("Figure viewer · one figure per page"),
        uiOutput("overall_preview_ui")
      ),
      card(
        class = "download-results-card",
        card_header("Download results"),
        p("The ZIP file contains the selected Excel, PNG, PDF, and SVG outputs."),
        uiOutput("download_results_ui")
      )
    )
  ),

  nav_panel(
    "Protein Query",
    value = "Protein query",
    div(class = "docs-wrap protein-query-form",
      h2("Explore your proteins"),
      p("Run an analysis first. Search gene names, protein names, gene IDs or protein IDs from that workbook. Separate entries with new lines, commas or semicolons; keep spaces inside protein names."),
      textAreaInput("protein_query_text", "Name / ID / list", rows = 5, width = "100%",
        placeholder = "ATG5\nBECN1\nP42574"),
      fileInput("protein_query_file", "Or upload a list (TXT, CSV or TSV; first column)", accept = c(".txt", ".csv", ".tsv"), width = "100%"),
      actionButton("query_proteins", "Search uploaded data", class = "btn btn-primary"),
      uiOutput("query_status"),
      DTOutput("query_matches"),
      selectInput("query_page", "Figure page (up to 12 proteins per page)", choices = "1", width = "100%"),
      h4("All queried proteins: final score heatmap"),
      p("All matched proteins across every comparison. Grey cells indicate unavailable scores."),
      uiOutput("query_heatmap_container"),
      tags$hr(),
      uiOutput("query_plot_container"),
      uiOutput("query_download"),
      h4("Numeric results"), DTOutput("query_table"))
  ),

  nav_panel(
    "User Guide",
    div(
      class = "docs-wrap",
      h2("User Guide"),
      p("PathwayStageR is a web-based tool for comparing functional categories and individual pathways across contrasts, linking pathway changes to molecular evidence, and prioritizing candidate molecules for experimental validation."),

      h3("1. Choose an input workflow"),
      tags$ul(
        tags$li(strong("IPA"), " — Upload the Canonical Pathways export for each comparison. Keep the exported columns and header rows. Species settings come from your upstream IPA analysis."),
        tags$li(strong("Reactome website pathway result"), " — In Reactome, select “Project to human” and download the ALL/TOTAL pathway export for each comparison. Keep the export columns. PathwayStageR uses the supplied enrichment results."),
        tags$li(strong("Reactome significant Protein ID or Gene"), " — Supply a list of already filtered identifiers for each comparison using the identifier example. PathwayStageR submits each list to Reactome with human projection and uses human R-HSA pathways.")
      ),

      h3("2. Prepare one Excel workbook"),
      p("In Analysis, select your workflow and download its example workbook. Use it as the template. Keep required column headers, column order, and header rows as shown. Change comparison and sample labels to match your experiment while keeping the example’s naming pattern."),
      tags$ul(
        tags$li(strong("Comparison sheets"), " — Use one worksheet per comparison. Name each sheet after the contrast, such as ", tags$code("A_vs_B"), "."),
        tags$li(
          id = "guide-differential-statistics",
          strong("Differential statistics."), " Use the ", tags$code("Log2FC_P"),
          " worksheet for all three input modes. Place the column headers in row 1 and keep ",
          tags$code("ID"), " and ", tags$code("Name"),
          " exactly as shown in the example. For each comparison, include a pair of columns such as ",
          tags$code("Log2FC_A_vs_B"), " and ", tags$code("Pvalue_A_vs_B"),
          ". The suffix ", tags$code("A_vs_B"), " must match the corresponding comparison worksheet name exactly."
        ),
        tags$li(strong("Abundance"), " — In ", tags$code("abundance"), ", put sample group labels in row 1. Put ", tags$code("ID"), ", ", tags$code("Name"), ", and the sample column names in row 2. Enter numeric abundance values from row 3 onward. Leave missing numeric cells blank.")
      ),
      p("PathwayStageR uses the supplied log2FC, p values, and abundance. Missing measurements are left as missing. Blank p values, and p values outside 0 to 1, do not contribute to the significance score; a p value of 0 receives the maximum significance score."),

      h3("3. Set thresholds and run analysis"),
      tags$ul(
        tags$li(strong("Pathway P-value cutoff"), " — Sets which pathways count as significant for downstream summaries and figures. The default is 0.05."),
        tags$li(strong("Candidate filters"), " — The default minimum absolute log2FC is 1 and the default protein p-value cutoff is 0.05. Candidate selection requires a complete score and applies these filters within each comparison."),
        tags$li(strong("Top candidates per comparison"), " — Selects up to N candidates independently in each comparison. The clustered heatmap shows the union of those selections. The default is 10."),
        tags$li(strong("Output formats"), " — Select Excel, PNG, PDF, or SVG for the full results package.")
      ),
      p("Upload the workbook and click Run analysis. Run the analysis again after changing thresholds, Top N, or the scoring weights."),

      h3("4. Read and download results"),
      p("Start with the pathway overviews to compare functional categories. Open the pathway detail page to compare individual pathways ordered by their patterns of significance across contrasts. Use the protein overview and detail pages to see which molecules support the pathway patterns, then open the candidate heatmap."),
      p("The candidate score combines effect size (E), significance (S), abundance (A), and pathway support (P). The default is 50% molecular evidence and 50% pathway support. With the default equal split, E, S and A divide the molecular weight equally, and P receives the remaining weight. For example, 70% molecular evidence gives 70 × (E + S + A) / 3 + 30 × P. Select Set E, S and A individually to edit their weights. Their sum must be at most 100%. P automatically receives the remaining weight. Candidate eligibility and evidence requirements are the same in both modes."),
      div(
        class = "guide-score-equation",
        HTML(paste0(
          '<math xmlns="http://www.w3.org/1998/Math/MathML" display="block">',
          '<mrow><mtext>Final score</mtext><mo>=</mo>',
          '<msub><mi>w</mi><mi>E</mi></msub><mi>E</mi><mo>+</mo><msub><mi>w</mi><mi>S</mi></msub><mi>S</mi>',
          '<mo>+</mo><msub><mi>w</mi><mi>A</mi></msub><mi>A</mi><mo>+</mo><msub><mi>w</mi><mi>P</mi></msub><mi>P</mi></mrow></math>'
        ))
      ),
      p("Use the figure viewer to download the current figure or all available preview figures. Download the full results ZIP for the selected output files."),

      h3("5. Look up proteins or genes in your data"),
      p("After an analysis completes, open Protein Query. Enter one or more names or IDs, or upload a TXT, CSV, or TSV list with the identifiers in the first column. Separate pasted entries with line breaks, commas, or semicolons. Keep spaces inside names. If a name matches multiple entries in your workbook, the match report shows all of them."),
      p("Compare log2FC and p values across contrasts, see how abundance varies across sample groups, and check where each molecule ranks by abundance in your dataset. The score heatmap shows PathwayStageR scores across comparisons. Grey cells indicate unavailable scores."),
      p("Search includes entries outside the Top N. An entry outside the pathway-linked scoring set can receive a supplemental score from effect size, significance, and abundance when all three are available. The results ZIP is prepared automatically after each search; click Download results (ZIP) once the figures and Excel calculations are ready.")
    )
  ),

  footer = div(
    class = "footer-note",
    "PathwayStageR · Multi-group pathway alignment and visualization · version 1.0.0 (2026-12-18)"
  ),
  header = tags$head(
    tags$link(rel = "stylesheet", type = "text/css", href = "custom.css"),
    tags$script(src = "page-editor.js", defer = NA),
    if (PAGE_EDITOR_ENABLED) tags$meta(name = "pathwaystager-page-editor", content = "enabled"),
    tags$style(HTML("
      .upload-guidance {
        padding: 12px 14px;
        margin-bottom: 12px;
        border-left: 4px solid #58736A;
        background: #F5F8F7;
        border-radius: 4px;
      }
      .upload-guidance p { margin-bottom: 7px; }
      .required-note { color: #9C3D35; font-weight: 700; }
      .example-title { font-weight: 700; margin-bottom: 8px; }
      .species-note {
        padding: 12px 14px;
        margin: 4px 0 14px 0;
        border-left: 4px solid #58736A;
        background: #EEF4F1;
        border-radius: 6px;
      }
      .species-note p { margin: 6px 0 0 0; font-size: 0.92rem; }
      .docs-info-card {
        padding: 18px 20px;
        margin: 18px 0 26px 0;
        background: #EEF4F1;
        border: 1px solid #D4E1DC;
        border-left: 5px solid #58736A;
        border-radius: 10px;
      }
      .docs-info-card h4 { margin-top: 0; }
      .species-workflow-grid {
        display: grid;
        grid-template-columns: repeat(3, minmax(0, 1fr));
        gap: 14px;
        margin-top: 14px;
      }
      .species-workflow-card {
        background: #FFFFFF;
        border: 1px solid #D4E1DC;
        border-radius: 9px;
        padding: 15px 16px;
      }
      .species-workflow-card h5 {
        margin: 0 0 8px 0;
        font-weight: 700;
        color: #405D54;
      }
      .species-workflow-card p { margin: 0; }
      @media (max-width: 1000px) {
        .species-workflow-grid { grid-template-columns: 1fr; }
      }
      .methods-box {
        padding: 18px 20px;
        background: #F7F8F8;
        border: 1px solid #DDE2E0;
        border-radius: 10px;
      }
      .methods-box p { margin-bottom: 0; }
      .docs-wrap h2 { margin-top: 34px; }
      .docs-wrap h3 { margin-top: 26px; }
    "))
  )
)

server <- function(input, output, session) {

  output$home_brand_display <- renderUI(home_brand(home_settings))
  output$home_page <- renderUI(home_page(home_settings))
  session$onFlushed(function() {
    session$sendCustomMessage("page-edits", read_page_edits(APP_DIR))
  }, once = TRUE)
  if (PAGE_EDITOR_ENABLED) {
    observeEvent(input$save_page_edits, {
      tryCatch({
        save_page_edits(input$save_page_edits, APP_DIR)
        session$sendCustomMessage("page-editor-status", "Saved to the app folder.")
      }, error = function(e) {
        session$sendCustomMessage("page-editor-status", conditionMessage(e))
      })
    })
  }

  analysis_result <- reactiveVal(NULL)
  analysis_status <- reactiveVal(NULL)
  work_dir <- reactiveVal(NULL)

  # Every browser session receives an isolated writable directory.
  # All uploads, pipeline outputs, previews, and ZIP files stay inside it.
  session_root <- tempfile(
    pattern = paste0("PathwayStageR_", gsub("[^A-Za-z0-9]", "", session$token), "_"),
    tmpdir = tempdir()
  )
  dir.create(session_root, recursive = TRUE, showWarnings = FALSE)
  run_number <- reactiveVal(0L)

  ## Each session gets its own static-resource prefix.
  ## Preview images and the prepared ZIP are served directly by Shiny's
  ## static file handler instead of renderImage()/downloadHandler().
  resource_prefix <- paste0(
    "pathwaystager_session_",
    gsub("[^A-Za-z0-9]", "", session$token)
  )
  resource_registered <- reactiveVal(FALSE)

  selected_workflow <- reactive({
    if (identical(input$analysis_type, "ipa")) {
      "ipa"
    } else {
      req(input$reactome_input_type)
      if (identical(input$reactome_input_type, "identifiers")) {
        "reactome_identifiers"
      } else {
        "reactome_pathway_result"
      }
    }
  })

  workflow_upload <- list(
    ipa = list(
      title = "IPA Canonical Pathways",
      description = paste(
        "Upload the Canonical Pathways export from IPA for each comparison.",
        "Keep the exported columns and header rows. PathwayStageR uses the species settings from the IPA export."
      ),
      download_label = "Download IPA example",
      workbook = "Input_IPA.xlsx",
      filename = "Input_IPA_example.xlsx"
    ),
    reactome_identifiers = list(
      title = "Reactome Protein ID or Gene",
      description = paste(
        "Upload your filtered protein IDs or gene symbols, with one worksheet per comparison.",
        "PathwayStageR submits each list to Reactome using Project to human."
      ),
      download_label = "Download Reactome Protein ID or Gene example",
      workbook = "Input_Reactome_protein_or_gene.xlsx",
      filename = "Input_Reactome_protein_or_gene_example.xlsx"
    ),
    reactome_pathway_result = list(
      title = "Reactome Pathway Result",
      description = paste(
        "In Reactome, select Project to human and export the ALL/TOTAL pathway results for each comparison.",
        "Keep the exported columns and header rows. PathwayStageR uses the enrichment results you upload."
      ),
      download_label = "Download Reactome pathway result example",
      workbook = "Input_Reactome_pathway.xlsx",
      filename = "Input_Reactome_pathway_result_example.xlsx"
    )
  )

  output$upload_guidance <- renderUI({
    workflow <- selected_workflow()
    info <- workflow_upload[[workflow]]
    div(
      id = paste0("upload_guidance_", workflow),
      class = "upload-guidance",
      tags$b(info$title),
      tags$p(info$description),
      tags$p(class = "required-note",
             "Follow the matching example workbook. Keep the required column headers and header rows as shown. Include the differential statistics and abundance worksheets in the same file.")
    )
  })

  output$example_download_button <- renderUI({
    workflow <- selected_workflow()
    tagList(
      div(class = "example-title", "Download example input"),
      downloadButton(
        paste0("download_example_", workflow),
        workflow_upload[[workflow]]$download_label,
        class = "btn btn-outline-secondary w-100"
      )
    )
  })

  observeEvent(input$go_analysis, {
    nav_select("main_nav", "Analysis")
  })

  output$uploaded_files_table <- renderDT({
    if (is.null(input$input_files)) {
      return(datatable(
        data.frame(Message = "No files uploaded yet."),
        options = list(
          dom = "t",
          paging = FALSE,
          searching = FALSE,
          ordering = FALSE,
          info = FALSE,
          autoWidth = TRUE,
          scrollX = TRUE
        ),
        rownames = FALSE
      ))
    }

    datatable(
      data.frame(
        File = input$input_files$name,
        Size_MB = round(input$input_files$size / 1024^2, 2),
        Type = input$input_files$type
      ),
      options = list(
        dom = "t",
        paging = FALSE,
        searching = FALSE,
        ordering = FALSE,
        info = FALSE,
        autoWidth = TRUE,
        scrollX = TRUE
      ),
      rownames = FALSE
    )
  })

  output$analysis_runtime_notice <- renderUI({
    if (identical(analysis_status(), "Queued")) {
      position <- queue_position()
      return(div(
        class = "analysis-runtime-notice",
        role = "status",
        tags$strong("Waiting for another analysis to finish"),
        tags$p(paste0(
          "To keep the server stable, analyses run one at a time. Yours starts automatically",
          if (is.finite(position)) paste0(" (place in line: ", position, ")"), ". Keep this page open."
        ))
      ))
    }
    if (!identical(analysis_status(), "Running")) return(NULL)

    div(
      class = "analysis-runtime-notice",
      role = "status",
      tags$strong("Analysis is running"),
      tags$p("Estimated analysis time: 10–30 minutes, depending on dataset size.")
    )
  })

  output$status_badge <- renderUI({
    status <- analysis_status()
    if (is.null(status)) return(NULL)
    cls <- if (status == "Completed") {
      "status-success"
    } else if (status == "Failed") {
      "status-failed"
    } else if (status %in% c("Running", "Queued")) {
      "status-running"
    } else {
      "status-idle"
    }
    div(class = paste("status-pill mt-3", cls), status)
  })

  active_analysis <- reactiveVal(NULL)

  score_weight_mode <- reactive(if (isTRUE(input$individual_weights)) "individual" else "grouped")
  score_weights_input <- reactive({
    if (score_weight_mode() == "grouped") {
      return(grouped_score_weights(input$weight_molecular))
    }
    individual_score_weights(input$weight_e, input$weight_s, input$weight_a)
  })

  # While "Set E, S and A individually" is off, keep the hidden E/S/A inputs equal to the split of the
  # molecular weight, so they already hold it when the box is ticked. Updating them on the tick instead
  # overwrote anything typed before the server answered, and the run then used the equal split.
  observeEvent(input$weight_molecular, {
    if (isTRUE(input$individual_weights)) return()
    weights <- tryCatch(grouped_score_weights(input$weight_molecular), error = function(e) NULL)
    if (is.null(weights)) return()
    for (component in c("E", "S", "A")) {
      updateNumericInput(session, paste0("weight_", tolower(component)), value = weights[[component]])
    }
  }, ignoreInit = TRUE)

  display_weights <- reactive(tryCatch(score_weights_input(), error = function(e) numeric()))
  weight_percent <- function(value) {
    if (length(value) != 1L || !is.finite(value)) return("—")
    paste0(format(value, digits = 6, trim = TRUE), "%")
  }
  output$molecular_weight_heading <- renderText({
    weights <- display_weights()
    molecular <- sum(weights[c("E", "S", "A")])
    paste0("Molecular evidence (E + S + A) · ", weight_percent(molecular))
  })
  output$pathway_weight_heading <- renderText({
    paste0("Pathway support (P) · ", weight_percent(unname(display_weights()["P"])))
  })
  output$equal_component_weights <- renderText({
    component <- weight_percent(unname(display_weights()["E"]))
    paste0("E: ", component, "  ·  S: ", component, "  ·  A: ", component, " (equal split)")
  })
  output$score_weight_status <- renderText({
    tryCatch({
      validate_score_weights(score_weights_input())
      "Total: 100%"
    }, error = conditionMessage)
  })

  report_analysis_failure <- function(error, session_dir, stage) {
    failure <- paste0(stage, ": ", conditionMessage(error))
    message("[PathwayStageR] ", failure)
    for (log_name in c("worker_stdout.log", "worker_stderr.log")) {
      log_path <- file.path(session_dir, log_name)
      if (!file.exists(log_path)) next
      lines <- tryCatch(readLines(log_path, warn = FALSE), error = function(e) character())
      if (length(lines)) {
        message("[PathwayStageR] ", log_name, ":\n",
                paste(utils::tail(lines, 40L), collapse = "\n"))
      }
    }
    analysis_status("Failed")
    showNotification(div(style = "white-space: pre-wrap; max-height: 60vh; overflow-y: auto;",
                         shorten_failure_message(failure)),
                     type = "error", duration = NULL)
  }

  # Analysis waiting for a free slot in the server-wide queue (see ANALYSIS_QUEUE in the app header).
  pending_analysis <- reactiveVal(NULL)
  queue_position <- reactiveVal(NA_integer_)
  queue_id <- session$token

  observeEvent(input$run_analysis, {
    req(is.null(isolate(active_analysis())), is.null(isolate(pending_analysis())))
    if (is.null(input$input_files)) {
      showNotification("Analysis not started: upload your Excel workbook (.xlsx) first.",
                       type = "error", duration = 15)
      return()
    }

    # Check the cutoffs here, before the run waits in the queue (the worker checks them again).
    bad_setting <- function(x, lo, hi, integer = FALSE) {
      length(x) != 1L || !is.numeric(x) || !is.finite(x) || x < lo || x > hi || (integer && x != floor(x))
    }
    setting_problems <- c(
      if (bad_setting(input$p_cutoff, .Machine$double.xmin, 1)) "Pathway P-value cutoff must be greater than 0 and at most 1.",
      if (bad_setting(input$fc_cutoff, 0, 1e6)) "Minimum |log2FC| must be 0 or greater.",
      if (bad_setting(input$protein_p_cutoff, .Machine$double.xmin, 1)) "Candidate P-value cutoff must be greater than 0 and at most 1.",
      if (bad_setting(input$top_n, 1, 100, TRUE)) "Top candidates per comparison must be a whole number from 1 to 100."
    )
    if (length(setting_problems)) {
      showNotification(paste(c("Analysis not started:", setting_problems), collapse = " "),
                       type = "error", duration = 15)
      return()
    }

    weights <- tryCatch(validate_score_weights(score_weights_input()), error = identity)
    if (inherits(weights, "error")) {
      showNotification(paste("Analysis not started:", conditionMessage(weights)), type = "error", duration = 15)
      return()
    }

    analysis_result(NULL)
    reset_query_export()
    query_result(NULL)
    query_bundle(NULL)

    # Free what the previous run held before starting a new one: its static path, its files
    # (the unpacked output and the ZIP can take more than 1 GB) and the memory of its results.
    if (isTRUE(isolate(resource_registered()))) {
      suppressWarnings(try(shiny::removeResourcePath(resource_prefix), silent = TRUE))
      resource_registered(FALSE)
    }
    work_dir(NULL)
    unlink(list.files(session_root, pattern = "^run_[0-9]+$", full.names = TRUE), recursive = TRUE, force = TRUE)
    gc()

    current_run <- isolate(run_number()) + 1L
    run_number(current_run)
    session_dir <- file.path(session_root, sprintf("run_%03d", current_run))
    input_dir <- file.path(session_dir, "input")
    output_dir <- file.path(session_dir, "output")

    prepared <- tryCatch({
      dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
      dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
      copy_uploaded_files(input$input_files, input_dir)
      validate_uploaded_files(list.files(input_dir, full.names = TRUE))
      list(
        session_dir = session_dir,
        output_dir = output_dir,
        analysis_args = list(
          input_dir = input_dir,
          output_dir = output_dir,
          analysis_type = selected_workflow(),
          p_cutoff = input$p_cutoff,
          fc_cutoff = input$fc_cutoff,
          protein_p_cutoff = input$protein_p_cutoff,
          top_n = input$top_n,
          score_weights_pct = weights,
          output_formats = input$outputs
        )
      )
    }, error = identity)
    if (inherits(prepared, "error")) {
      report_analysis_failure(prepared, session_dir, "Analysis preparation failed")
      return()
    }
    analysis_status("Queued")
    pending_analysis(prepared)
  })

  # Start the pending analysis as soon as the queue has a free slot.
  observe({
    prepared <- pending_analysis()
    req(prepared)
    if (!analysis_queue_acquire(queue_id)) {
      queue_position(analysis_queue_position(queue_id))
      invalidateLater(2000, session)
      return()
    }
    pending_analysis(NULL)
    queue_position(NA_integer_)
    analysis_status("Running")
    session_dir <- prepared$session_dir

    job <- tryCatch({
      callr::r_bg(
        function(app_dir, analysis_args) {
          # Load only the analysis code in the worker. It never starts Shiny.
          message("Analysis worker started with ", R.version.string)
          source(file.path(app_dir, "R", "graphics_devices.R"), local = TRUE)
          source(file.path(app_dir, "R", "helpers.R"), local = TRUE)
          source(file.path(app_dir, "R", "view_files.R"), local = TRUE)
          source(file.path(app_dir, "R", "run_analysis.R"), local = TRUE)
          tryCatch({
            do.call(run_pathway_analysis_web, analysis_args)
          }, error = function(e) {
            list(status = "error", message = conditionMessage(e))
          })
        },
        args = list(app_dir = APP_DIR, analysis_args = prepared$analysis_args),
        wd = APP_DIR,
        stdout = file.path(session_dir, "worker_stdout.log"),
        stderr = file.path(session_dir, "worker_stderr.log"),
        supervise = TRUE,
        cleanup_tree = TRUE
      )
    }, error = identity)

    if (inherits(job, "error")) {
      analysis_queue_release(queue_id)
      report_analysis_failure(job, session_dir, "Analysis worker launch failed")
      return()
    }
    active_analysis(list(process = job, output_dir = prepared$output_dir))
  })

  observe({
    job <- active_analysis()
    req(job)
    if (job$process$is_alive()) {
      invalidateLater(400, session)
      return()
    }

    active_analysis(NULL)
    analysis_queue_release(queue_id)
    output_dir <- job$output_dir
    result <- tryCatch({
      worker_result <- tryCatch(job$process$get_result(), error = function(e) {
        status <- job$process$get_exit_status()
        stop(if (identical(as.integer(status), -9L))
               "The server stopped the analysis, most likely because it ran out of memory. Try again when no other analysis is running, select only the output formats you need (PDF and SVG take the most), or ask the administrator to raise the server memory. ",
             "Could not retrieve the R worker result (exit status: ", status, "). ", conditionMessage(e), call. = FALSE)
      })
      if (identical(worker_result$status, "error")) stop(worker_result$message, call. = FALSE)
      result <- worker_result
      bundle <- if (!is.null(result$query_bundle_file)) readRDS(result$query_bundle_file) else NULL
      ## Register the persistent session output directory as a static path.
      ## This avoids reactive-context and temporary-file failures during
      ## preview and download.
      if (isTRUE(isolate(resource_registered()))) {
        suppressWarnings(try(shiny::removeResourcePath(resource_prefix), silent = TRUE))
        resource_registered(FALSE)
      }
      shiny::addResourcePath(
        prefix = resource_prefix,
        directoryPath = normalizePath(output_dir, winslash = "/", mustWork = TRUE)
      )
      resource_registered(TRUE)

      preview_files <- result$overall_preview_files
      preview_urls <- character()
      if (!is.null(preview_files) && length(preview_files) > 0) {
        for (nm in names(preview_files)) {
          preview_urls[nm] <- paste0(
            "/", resource_prefix, "/_web_preview/",
            utils::URLencode(basename(preview_files[[nm]]), reserved = TRUE)
          )
        }
      }
      result$overall_preview_urls <- preview_urls
      result$overview_source_urls <- vapply(result$overview_source_files, function(path) {
        paste0("/", resource_prefix, "/_web_preview/",
          utils::URLencode(basename(path), reserved = TRUE))
      }, character(1))
      result$result_zip_url <- paste0(
        "/", resource_prefix, "/",
        utils::URLencode(basename(result$result_zip_file), reserved = TRUE)
      )


      analysis_result(result)
      query_bundle(bundle)
      work_dir(output_dir)
      result
    }, error = identity)

    if (inherits(result, "error")) {
      report_analysis_failure(result, dirname(output_dir), "Analysis failed")
      return()
    }
    analysis_status("Completed")
    showNotification("Analysis completed successfully.", type = "message")
  })

  preview_keys <- c("pathway_overall", "pathway_circle", "pathway_category",
    "protein_overall", "protein_category", "protein_candidates")
  preview_titles <- reactive({
    result <- analysis_result()
    category <- if (!is.null(result$preview_category)) as.character(result$preview_category$Category[1]) else "selected category"
    c(pathway_overall = "Pathway overview — rectangles",
      pathway_circle = "Pathway overview — circles",
      pathway_category = paste0("Pathway detail — ", category),
      protein_overall = "Protein overview",
      protein_category = paste0("Protein detail — ", category),
      protein_candidates = paste0("Top ", result$run_parameters$top_n, " candidate proteins"))
  })
  current_preview_key <- reactive({
    key <- input$preview_figure
    if (is.null(key) || !key %in% preview_keys) preview_keys[1] else key
  })
  output$overall_preview_ui <- renderUI({
    result <- analysis_result()
    if (is.null(result)) return(div(class = "empty-state", "Run an analysis to view figures."))
    titles <- preview_titles()
    tagList(
      div(class = "figure-pagination",
        actionButton("preview_previous", "Previous page"),
        selectInput("preview_figure", NULL,
          choices = stats::setNames(preview_keys, paste0(seq_along(preview_keys), "/6 · ", titles[preview_keys])),
          selected = preview_keys[1], width = "100%"),
        actionButton("preview_next", "Next page")),
      uiOutput("single_preview"),
      div(class="figure-downloads",
        downloadButton("download_current_figure", "Download this figure"),
        downloadButton("download_all_view_figures", "Download all View figures (ZIP)")))
  })
  observeEvent(input$preview_previous, {
    position <- match(current_preview_key(), preview_keys)
    updateSelectInput(session, "preview_figure", selected = preview_keys[(position - 2L) %% length(preview_keys) + 1L])
  })
  observeEvent(input$preview_next, {
    position <- match(current_preview_key(), preview_keys)
    updateSelectInput(session, "preview_figure", selected = preview_keys[position %% length(preview_keys) + 1L])
  })
  output$single_preview <- renderUI({
    result <- analysis_result()
    req(result)
    key <- current_preview_key()
    title <- preview_titles()[[key]]
    files <- result$overall_preview_files
    if (!key %in% names(files)) files <- result$overview_source_files
    if (!key %in% names(files)) return(div(class="single-figure-view",h5(title),
      div(class="alert alert-warning",if(!is.null(result$preview_category$Reason) && nzchar(result$preview_category$Reason[1])) result$preview_category$Reason[1] else "This figure was not generated. Check the analysis log.")))
    uri <- tryCatch(web_image_uri(files[[key]]),error=function(e)e)
    if (inherits(uri,"error")) return(div(class="single-figure-view",h5(title),
      div(class="alert alert-danger",paste("Could not load this figure:",conditionMessage(uri)))))
    div(class="single-figure-view",h5(title),
      tags$img(src=uri,alt=title,class="single-figure-image",
        onerror="this.style.display='none';this.nextElementSibling.hidden=false;"),
      div(class="alert alert-danger",hidden=NA,"The browser could not display the image. Download this figure to inspect it."))
  })

  output$download_current_figure <- downloadHandler(
    filename = function() {
      req(analysis_result())
      key <- current_preview_key()
      files <- analysis_result()$overview_source_files
      extension <- if (key %in% names(files)) tools::file_ext(files[[key]]) else "png"
      paste0(key,".",extension)
    },
    content = function(file) {
      result <- analysis_result()
      req(result)
      key <- current_preview_key()
      validate(need(key %in% names(result$overview_source_files), "This figure is unavailable."))
      source <- result$overview_source_files[[key]]
      validate(need(file.exists(source), "This figure is unavailable."))
      file.copy(source, file, overwrite = TRUE)
    })

  output$download_all_view_figures <- downloadHandler(
    filename = function() "View_all_figures.zip",
    content = function(file) {
      result <- analysis_result()
      req(result)
      files <- result$overview_source_files
      files <- files[names(files) %in% preview_keys & file.exists(files)]
      validate(need(length(files)>0,"No View figures are available."))
      folder <- tempfile("view_figures_")
      dir.create(folder)
      on.exit(unlink(folder,recursive=TRUE,force=TRUE),add=TRUE)
      titles <- preview_titles()
      manifest <- data.frame(Page=seq_along(preview_keys),Figure=unname(titles[preview_keys]),
        Status=ifelse(preview_keys %in% names(files),"Included","Unavailable"))
      for(key in names(files)) {
        destination <- file.path(folder,paste0(sprintf("%02d",match(key,preview_keys)),"_",key,".",tools::file_ext(files[[key]])))
        if(!file.copy(files[[key]],destination,overwrite=TRUE)) stop("Could not include figure: ",key)
      }
      utils::write.csv(manifest,file.path(folder,"View_figure_index.csv"),row.names=FALSE)
      zip::zipr(file,files=list.files(folder,full.names=TRUE),root=folder)
    })

  example_download <- function(info) {
    force(info)
    example_path <- file.path(APP_DIR, "example_data", info$workbook)
    downloadHandler(
      filename = info$filename,
      content = function(file) {
        if (!file.copy(example_path, file, overwrite = TRUE)) {
          stop("Could not copy example workbook: ", example_path)
        }
      },
      contentType = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
    )
  }
  for (workflow in names(workflow_upload)) {
    output[[paste0("download_example_", workflow)]] <- example_download(workflow_upload[[workflow]])
  }

  output$download_results_ui <- renderUI({
    result <- analysis_result()

    if (is.null(result) || is.null(result$result_zip_url)) {
      return(
        tags$button(
          type = "button",
          class = "btn btn-success w-100 disabled",
          disabled = "disabled",
          icon("download"),
          " Download complete results"
        )
      )
    }

    validate(
      need(file.exists(result$result_zip_file), "The prepared result ZIP is missing."),
      need(file.info(result$result_zip_file)$size > 0, "The prepared result ZIP is empty.")
    )

    tags$a(
      href = result$result_zip_url,
      download = paste0(
        "PathwayStageR_structured_results_",
        format(Sys.Date(), "%Y%m%d"),
        ".zip"
      ),
      class = "btn btn-success w-100",
      role = "button",
      icon("download"),
      " Download complete results"
    )
  })

  query_bundle <- reactiveVal(NULL)
  query_result <- reactiveVal(NULL)
  observeEvent(input$query_proteins, {
    req(analysis_result(), query_bundle())
    reset_query_export()
    tryCatch({
      terms <- c(input$protein_query_text, read_query_upload(input$protein_query_file))
      result <- resolve_protein_query(query_bundle(), terms)
      query_result(result)
      pages <- max(1, ceiling(length(result$ids) / 12))
      updateSelectInput(session, "query_page", choices = as.character(seq_len(pages)), selected = "1")
      # Build the download ZIP right away, so the user only has to click Download.
      if (length(result$ids)) start_query_export()
    }, error = function(e) {
      query_result(NULL)
      showNotification(conditionMessage(e), type = "error", duration = NULL)
    })
  })
  output$query_status <- renderUI({
    if (is.null(query_bundle())) {
      if (is.null(analysis_result())) return(p("Run an analysis before searching."))
      return(p("This run did not generate a molecule query index. Check the differential results and abundance sheets."))
    }
    b <- query_bundle()
    weights <- saved_score_weights(b$parameters)
    weight_label <- paste(paste0(names(weights), " ", format(weights, digits = 6, trim = TRUE), "%"), collapse = ", ")
    note <- paste0("Run settings: pathway P < ", b$parameters$pathway_p,
      "; protein P < ", b$parameters$protein_p, "; |log2FC| >= ", b$parameters$abs_log2fc,
      "; Top ", b$parameters$top_n,
      "; weights ", weight_label, ".")
    r <- query_result()
    if (is.null(r)) return(p(note))
    tagList(p(note), p(paste(length(r$ids), "matched proteins;",
      sum(r$matches$Status == "Not found"), "unmatched entries.")),
      p("Candidates retain their original scores. Other uploaded proteins receive E/S/A scores with P(p)=0, using the original candidate Q95 scale. Final-score ranks are not displayed. Missing evidence remains NA."))
  })
  output$query_matches <- renderDT({
    req(query_result())
    datatable(query_result()$matches, rownames = FALSE, options = list(scrollX = TRUE, pageLength = 10))
  })
  output$query_table <- renderDT({
    req(query_result())
    d <- query_result()$scores
    datatable(query_display_table(d), rownames=FALSE,
      options=list(scrollX=TRUE,pageLength=15,autoWidth=TRUE)) |>
      DT::formatSignif(columns=c("log2FC","P_value","Final_score"),digits=5)

  })
  query_preview_file <- reactive({
    req(query_result(), query_bundle(), analysis_result())
    current <- query_page_slice(query_result()$ids, input$query_page)
    if (!length(current$ids)) return(list(error = "No exact matches. Check the match report above."))
    directory <- file.path(analysis_result()$output_dir, "_query_figures")
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    path <- tempfile(pattern = paste0("query_page_", current$page, "_"), tmpdir = directory, fileext = ".svg")
    tryCatch({
      export_query_svg(query_bundle(), query_result(), current$ids, path)
      list(file = path, page = current$page, pages = current$pages)
    }, error = function(e) {
      if (file.exists(path)) unlink(path)
      message("Protein query figure failed: ", conditionMessage(e))
      list(error = paste0("Protein figure could not be generated: ", conditionMessage(e)))
    })
  })
  output$query_plot_container <- renderUI({
    req(query_result())
    preview <- query_preview_file()
    if (!is.null(preview$error)) return(div(class = "alert alert-danger", role = "alert", preview$error))
    uri <- tryCatch(web_image_uri(preview$file),error=function(e)e)
    if (inherits(uri,"error")) return(div(class="alert alert-danger",conditionMessage(uri)))
    div(class="query-image-preview",
      tags$p(paste0("Page ",preview$page," / ",preview$pages)),
      tags$img(src=uri,alt=paste("Protein query page",preview$page),
        style="display:block;width:100%;height:auto;",
        onerror="this.style.display='none';this.nextElementSibling.hidden=false;"),
      div(class="alert alert-danger",hidden=NA,"The browser could not display this protein image."))
  })
  query_heatmap_preview <- reactive({
    req(query_result(),query_bundle(),analysis_result())
    if (!length(query_result()$ids)) return(list(error="No matched proteins to display."))
    directory <- file.path(analysis_result()$output_dir,"_query_figures")
    dir.create(directory,recursive=TRUE,showWarnings=FALSE)
    path <- tempfile("query_heatmap_",tmpdir=directory,fileext=".svg")
    tryCatch({
      export_query_heatmap(query_bundle(),query_result(),path,"svg")
      list(file=path,size=query_heatmap_size(query_bundle(),query_result()))
    },error=function(e) {
      if(file.exists(path)) unlink(path)
      list(error=paste("Heatmap could not be generated:",conditionMessage(e)))
    })
  })
  output$query_heatmap_container <- renderUI({
    req(query_result())
    preview <- query_heatmap_preview()
    if(!is.null(preview$error)) return(div(class="alert alert-warning",preview$error))
    uri <- tryCatch(web_image_uri(preview$file),error=function(e)e)
    if(inherits(uri,"error")) return(div(class="alert alert-danger",conditionMessage(uri)))
    div(style="overflow:auto;max-height:800px;border:1px solid #e1e7e2;background:white;",
      tags$img(src=uri,alt="Final scores for all queried proteins across comparisons",
        style=paste0("display:block;max-width:none;width:",round(preview$size[["width"]]*96),"px;height:auto;")))
  })
  query_export_job <- reactiveVal(NULL)
  query_export_url <- reactiveVal(NULL)
  query_export_error <- reactiveVal(NULL)

  reset_query_export <- function() {
    job <- isolate(query_export_job())
    if (!is.null(job)) {
      if (job$process$is_alive()) {
        tryCatch(job$process$kill_tree(), error = function(e) {
          message("Could not stop query export: ", conditionMessage(e))
          try(job$process$kill(), silent = TRUE)
        })
      }
      unlink(job$folder, recursive = TRUE)
    }
    query_export_job(NULL)
    query_export_url(NULL)
    query_export_error(NULL)
  }

  output$query_download <- renderUI({
    req(query_result(), length(query_result()$ids) > 0)
    if (!is.null(query_export_job())) {
      return(tags$button(type = "button", class = "btn btn-default", disabled = NA, role = "status",
                         icon("spinner", class = "fa-spin"), " Preparing download..."))
    }
    if (!is.null(query_export_url())) {
      return(tags$a(
        href = query_export_url(),
        download = "Protein_query_results.zip",
        class = "btn btn-default",
        "Download results (ZIP)"
      ))
    }
    tagList(
      if (!is.null(query_export_error())) {
        div(class = "alert alert-danger", role = "alert", query_export_error())
      },
      actionButton("retry_query_export", "Retry preparing the download")
    )
  })

  # Export the current query (Excel with formulas, figures, heatmap) to a ZIP in a background R process.
  start_query_export <- function() {
    result <- isolate(query_result())
    analysis <- isolate(analysis_result())
    if (is.null(result) || is.null(analysis) || !length(result$ids) ||
        !is.null(isolate(query_export_job())) || !is.null(isolate(query_export_url()))) return(invisible(NULL))
    query_export_error(NULL)
    folder <- tempfile("query_export_", tmpdir = analysis$output_dir)
    archive <- file.path(folder, "Protein_query_results.zip")
    process <- tryCatch({
      if (!dir.create(folder)) stop("Could not create the query export directory.")
      callr::r_bg(
        function(app_dir, bundle_file, result, archive) {
          for (script in c("graphics_devices.R", "helpers.R", "protein_query.R",
                           "query_heatmap.R", "query_excel.R")) {
            source(file.path(app_dir, "R", script), local = TRUE)
          }
          export_query_results_zip(readRDS(bundle_file), result, archive)
          TRUE
        },
        args = list(app_dir = APP_DIR, bundle_file = analysis$query_bundle_file,
                    result = result, archive = archive),
        wd = APP_DIR,
        supervise = TRUE,
        cleanup_tree = TRUE
      )
    }, error = identity)
    if (inherits(process, "error")) {
      unlink(folder, recursive = TRUE)
      message("Could not start Protein Query export: ", conditionMessage(process))
      query_export_error(paste("Could not start the ZIP export:", conditionMessage(process)))
      return()
    }
    query_export_job(list(process = process, folder = folder, archive = archive))
  }
  observeEvent(input$retry_query_export, {
    reset_query_export()
    start_query_export()
  })

  observe({
    job <- query_export_job()
    req(job)
    if (job$process$is_alive()) {
      invalidateLater(400, session)
      return()
    }
    query_export_job(NULL)
    failure <- tryCatch({
      job$process$get_result()
      size <- file.info(job$archive)$size
      if (is.na(size) || size <= 0) stop("The export did not create a ZIP file.")
      NULL
    }, error = identity)
    if (inherits(failure, "error")) {
      unlink(job$folder, recursive = TRUE)
      message("Protein Query ZIP export failed: ", conditionMessage(failure))
      query_export_error(paste("Could not prepare the results ZIP:", conditionMessage(failure)))
      return()
    }
    query_export_url(paste0("/", resource_prefix, "/", basename(job$folder),
                            "/Protein_query_results.zip"))
  })

  session$onSessionEnded(function() {
    analysis_queue_release(queue_id)
    reset_query_export()
    job <- isolate(active_analysis())
    if (!is.null(job)) {
      # Kill the worker and its pipeline subprocess before deleting their files.
      tryCatch(job$process$kill_tree(), error = function(e) {
        message("Could not kill the analysis process tree: ", conditionMessage(e))
        try(job$process$kill(), silent = TRUE)
      })
    }
    suppressWarnings(suppressWarnings(try(shiny::removeResourcePath(resource_prefix), silent = TRUE)))
    unlink(session_root, recursive = TRUE, force = TRUE)
  })
}

shinyApp(ui, server)
