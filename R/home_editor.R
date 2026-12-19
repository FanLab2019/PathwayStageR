home_defaults <- function() {
  list(
    brand = "PathwayStageR", brand_mark = "P", logo = NULL, hero_image = NULL,
    title = "From pathway results to experimental validation",
    button = "Start analysis", font = "Inter", font_size = 18L
  )
}

home_fonts <- c("Inter", "Arial", "Georgia", "Helvetica", "Times New Roman",
                "Trebuchet MS", "Verdana", "system-ui")
home_settings_file <- function(app_dir) file.path(app_dir, "home_settings.rds")

read_home_settings <- function(app_dir) {
  file <- home_settings_file(app_dir)
  if (!file.exists(file)) return(home_defaults())
  utils::modifyList(home_defaults(), readRDS(file), keep.null = TRUE)
}

home_brand <- function(settings) {
  span(class = "brand-wrap",
      if (!is.null(settings$logo)) tags$img(class = "home-logo", src = settings$logo, alt = ""),
      span(settings$brand))
}

home_page <- function(settings) {
  font <- if (settings$font %in% home_fonts) settings$font else "Inter"
  style <- sprintf("font-family: '%s', sans-serif; --home-font-size: %dpx;",
                   font, as.integer(settings$font_size))
  div(
    class = "editable-home home-workflow", style = style,
    h1(settings$title),
    p(class = "home-workflow-tagline", "Compare pathways. ", span("Prioritize proteins.")),
    div(class = "home-workflow-description",
        p("Group pathways by function, then compare both categories and individual pathways across contrasts."),
        p("Use PathwayStageR’s scoring algorithm to integrate pathway evidence with protein-level data and prioritize candidate proteins for experimental validation.")),
    if (is.null(settings$hero_image)) home_workflow_preview()
    else tags$img(class = "home-hero-image", src = settings$hero_image,
                  alt = "PathwayStageR analysis workflow"),
    div(class = "home-overview-action",
        actionButton("go_analysis", span(id = "go_analysis_label", settings$button),
                     class = "btn btn-primary btn-lg"))
  )
}

home_workflow_matrix <- function(label, patterns) {
  tags$table(
    class = "home-workflow-matrix", `aria-label` = label,
    tags$thead(tags$tr(
      tags$th(scope = "col", span(class = "visually-hidden", label)),
      lapply(c("A vs B", "B vs C", "C vs D"), function(contrast) {
        tags$th(scope = "col", contrast)
      })
    )),
    tags$tbody(lapply(seq_len(nrow(patterns)), function(i) {
      tags$tr(
        class = if (i == 1L) "home-matrix-selected" else NULL,
        tags$th(scope = "row", rownames(patterns)[i]),
        lapply(patterns[i, ], function(significant) {
          tags$td(
            span(class = if (significant) "home-matrix-cell is-significant" else "home-matrix-cell",
                 `aria-hidden` = "true"),
            span(class = "visually-hidden", if (significant) "Significant" else "Not significant")
          )
        })
      )
    }))
  )
}

home_workflow_preview <- function() {
  categories <- rbind(
    "Metabolism" = c(TRUE, TRUE, TRUE),
    "Immune System" = c(TRUE, FALSE, FALSE),
    "Neuronal System" = c(FALSE, FALSE, TRUE)
  )
  pathways <- rbind(
    "TCA cycle" = c(TRUE, TRUE, TRUE),
    "Glycolysis" = c(TRUE, FALSE, TRUE),
    "Fatty acid oxidation" = c(FALSE, TRUE, FALSE)
  )
  tags$figure(
    class = "home-workflow-preview",
    div(
      class = "home-workflow-grid",
      home_workflow_matrix("Functional categories across contrasts", categories),
      div(class = "home-workflow-connector", `aria-hidden` = "true",
          span(class = "home-workflow-arrow")),
      home_workflow_matrix("Metabolic pathways across contrasts", pathways),
      div(class = "home-workflow-connector home-workflow-scoring",
          span("PathwayStageR score"),
          span(class = "home-workflow-arrow", `aria-hidden` = "true")),
      tags$ul(class = "home-workflow-proteins", `aria-label` = "Example candidate proteins",
              tags$li("IDH3A"), tags$li("MDH2"))
    ),
    tags$figcaption("Illustrative example")
  )
}
