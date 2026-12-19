# Run one PathwayStageR analysis for the web app.
# The uploaded workbook is staged under the file name the analysis script expects, the script runs in a
# separate R process, and its output folder is copied, filtered to the chosen formats and zipped.
# The script hands its scoring inputs to R/web_pipeline_support.R, which writes the Protein Query
# bundle and the figure manifest used by the results viewer.

.pathwaystager_app_root <- if (exists("APP_DIR", inherits = TRUE)) {
  normalizePath(get("APP_DIR", inherits = TRUE), winslash = "/", mustWork = TRUE)
} else {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

# Workflow -> analysis script, staged input name, reference file and output folder.
WEB_WORKFLOWS <- list(
  ipa = list(script = "PathwayStageR_IPA.R", mode = "", input = "Input_IPA.xlsx",
             reference = "IPA_category_tree.docx", output = "IPA_R_output"),
  reactome_identifiers = list(script = "PathwayStageR_Reactome.R", mode = "gene",
                              input = "Input_Reactome_protein_or_gene.xlsx",
                              reference = "Reactome_category_tree.csv", output = "reactome_R_output_gene"),
  reactome_pathway_result = list(script = "PathwayStageR_Reactome.R", mode = "pathway",
                                 input = "Input_Reactome_pathway.xlsx",
                                 reference = "Reactome_category_tree.csv", output = "reactome_R_output_pathway")
)

# Small web-only PNG copy of a figure; the full-resolution file stays in the download.
make_web_preview_png <- function(source_file, destination) {
  if (!file.exists(source_file) || file.info(source_file)$size <= 0) return(NA_character_)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  ok <- tryCatch({
    if (requireNamespace("magick", quietly = TRUE)) {
      img <- magick::image_resize(magick::image_read(source_file), geometry = "1800x1800>")
      magick::image_write(magick::image_strip(img), path = destination, format = "png")
    } else {
      img <- png::readPNG(source_file)
      scale <- min(1, 1800 / max(dim(img)[1:2]))
      open_web_png_device(destination, width = dim(img)[2] * scale / 96, height = dim(img)[1] * scale / 96, dpi = 96)
      on.exit(grDevices::dev.off(), add = TRUE)
      graphics::par(mar = c(0, 0, 0, 0))
      graphics::plot.new()
      graphics::rasterImage(img, 0, 0, 1, 1)
    }
    TRUE
  }, error = function(e) FALSE)
  if (isTRUE(ok) && file.exists(destination) && file.info(destination)$size > 0) {
    normalizePath(destination, winslash = "/", mustWork = TRUE)
  } else NA_character_
}

# Remove figure / workbook formats the user did not select.
apply_output_format_filter <- function(output_dir, output_formats) {
  files <- list.files(output_dir, recursive = TRUE, full.names = TRUE)
  ext <- tolower(tools::file_ext(files))
  file.remove(files[ext %in% c("xlsx", "png", "pdf", "svg") & !ext %in% output_formats])
  invisible(TRUE)
}

run_pathway_analysis_web <- function(input_dir, output_dir, analysis_type, p_cutoff, output_formats,
                                     fc_cutoff = 1, protein_p_cutoff = .05, top_n = 10,
                                     score_weights_pct = default_score_weights()) {
  check_number <- function(x, lo, hi, name, integer = FALSE) {
    if (length(x) != 1L || !is.finite(x) || x < lo || x > hi || (integer && x != floor(x))) stop("Invalid ", name)
  }
  check_number(p_cutoff, .Machine$double.xmin, 1, "pathway P cutoff")
  check_number(protein_p_cutoff, .Machine$double.xmin, 1, "protein P cutoff")
  check_number(fc_cutoff, 0, 1e6, "|log2FC| cutoff")
  check_number(top_n, 1, 100, "Top N", TRUE)
  score_weights_pct <- validate_score_weights(score_weights_pct)
  workflow <- WEB_WORKFLOWS[[analysis_type]]
  if (is.null(workflow)) stop("Unknown workflow: ", analysis_type)

  uploaded <- list.files(input_dir, pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
  if (length(uploaded) != 1L) {
    stop("Upload exactly one .xlsx workbook. Pathway/identifier sheets use comparison names; ",
         "include separate differential (log2FC / p value) and Abundance evidence sheets.")
  }

  # 1. Stage the input folder the script expects.
  run_root <- file.path(output_dir, "_pipeline_run")
  unlink(run_root, recursive = TRUE, force = TRUE)
  dir.create(run_root, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(run_root, recursive = TRUE, force = TRUE), add = TRUE)
  file.copy(uploaded, file.path(run_root, workflow$input))
  file.copy(file.path(.pathwaystager_app_root, "reference_data", workflow$reference), run_root)
  script <- file.path(.pathwaystager_app_root, "pipeline_scripts", workflow$script)
  if (!file.exists(script)) stop("Backend script is missing: ", script)

  # 2. Run the script in its own R process, so no state leaks between users of the same worker.
  # Settings are passed as validated numbers, never as code. The bundled font keeps all figures identical
  # whatever fonts the server has.
  font_dir <- file.path(.pathwaystager_app_root, "reference_data", "fonts")
  log_file <- file.path(run_root, "pipeline_console.log")
  pipeline_env <- c(
    LANGUAGE = "en",
    PATHWAYSTAGER_INPUT_DIR = run_root,
    PATHWAYSTAGER_INPUT_MODE = workflow$mode,
    PATHWAYSTAGER_P_CUTOFF = sprintf("%.17g", p_cutoff),
    PATHWAYSTAGER_PROTEIN_P = sprintf("%.17g", protein_p_cutoff),
    PATHWAYSTAGER_FC = sprintf("%.17g", fc_cutoff),
    PATHWAYSTAGER_TOP_N = as.character(top_n),
    PATHWAYSTAGER_SCORE_WEIGHTS = paste(sprintf("%.17g", score_weights_pct), collapse = ","),
    PATHWAYSTAGER_FIGURE_FORMATS = paste(intersect(c("png", "pdf", "svg"), output_formats), collapse = ","),
    PATHWAYSTAGER_FONT_REGULAR = file.path(font_dir, "LiberationSans-Regular.ttf"),
    PATHWAYSTAGER_FONT_BOLD = file.path(font_dir, "LiberationSans-Bold.ttf"),
    PATHWAYSTAGER_WEB_HOOK = file.path(.pathwaystager_app_root, "R", "web_pipeline_support.R")
  )
  failure <- tryCatch({
    callr::rscript(script = script, stdout = log_file, stderr = log_file, wd = run_root, env = pipeline_env)
    NULL
  }, error = function(e) e)
  if (!is.null(failure)) {
    # Show the end of the log, where the actual error is. Package-version warnings at the top are noise.
    log_lines <- if (file.exists(log_file)) readLines(log_file, warn = FALSE) else character()
    log_lines <- log_lines[!grepl("was built under R version|^Warning messages?:\\s*$|^\\s*$", log_lines)]
    log_text <- paste(utils::tail(log_lines, 25L), collapse = "\n")
    # Status -9 (SIGKILL) means the system stopped the process, almost always because the server ran out
    # of memory; the log then ends mid-step without an R error. Say so plainly.
    status <- suppressWarnings(as.integer(failure$status))
    killed <- length(status) == 1L && !is.na(status) && status %in% c(-9L, 137L)
    stop("Pipeline R process (", analysis_type, "): ",
         if (killed) paste0("the server stopped the analysis (exit status ", status, "), most likely because ",
                            "it ran out of memory. Try again when no other analysis is running, select only the output ",
                            "formats you need (PDF and SVG take the most), or ask the administrator to raise the server memory. ") else "",
         conditionMessage(failure),
         if (nzchar(log_text)) paste0("\n\nLast lines of the pipeline log:\n", log_text), call. = FALSE)
  }
  pipeline_output <- file.path(run_root, workflow$output)
  if (!dir.exists(pipeline_output)) stop("The analysis finished without creating its output folder: ", workflow$output)

  # 3. Viewer figures: a web-size PNG and a copy of the original of each manifest panel, taken
  # before the format filter so the viewer works whichever formats are downloaded.
  manifest_file <- file.path(pipeline_output, "web_preview_manifest.csv")
  manifest <- if (file.exists(manifest_file)) utils::read.csv(manifest_file, stringsAsFactors = FALSE) else data.frame()
  preview_dir <- file.path(output_dir, "_web_preview")
  dir.create(preview_dir, recursive = TRUE, showWarnings = FALSE)
  overall_preview_files <- character()
  overview_source_files <- character()
  for (i in seq_len(nrow(manifest))) {
    panel <- manifest$Panel[i]
    src <- web_existing_figure(manifest$Source[i])
    if (is.na(src)) next
    copy <- file.path(preview_dir, paste0(analysis_type, "_", panel, "_export.", tolower(tools::file_ext(src))))
    if (file.copy(src, copy, overwrite = TRUE)) overview_source_files[panel] <- copy
    png <- make_web_preview_png(src, file.path(preview_dir, paste0(analysis_type, "_", panel, "_preview.png")))
    if (!is.na(png)) overall_preview_files[panel] <- png
  }

  # 4. Keep the query bundle out of the download; drop the manifest (it holds server paths).
  query_bundle_file <- file.path(output_dir, "_query_bundle.rds")
  bundle_source <- file.path(pipeline_output, "web_query_bundle.rds")
  if (!file.exists(bundle_source) || !file.rename(bundle_source, query_bundle_file)) query_bundle_file <- NULL
  unlink(manifest_file)

  # 5. Package the script's output folder as it was written, in the selected formats.
  packaged_output_root <- file.path(output_dir, workflow$output)
  unlink(packaged_output_root, recursive = TRUE, force = TRUE)
  file.copy(pipeline_output, output_dir, recursive = TRUE)
  apply_output_format_filter(packaged_output_root, output_formats)
  result_zip_file <- file.path(output_dir, "PathwayStageR_structured_results.zip")
  unlink(result_zip_file)
  zip::zipr(result_zip_file, files = workflow$output, root = output_dir, recurse = TRUE, include_directories = TRUE)
  if (!file.exists(result_zip_file) || file.info(result_zip_file)$size <= 0) stop("The result ZIP could not be created.")
  # The unpacked copy is only needed to build the ZIP; removing it halves the disk space a run keeps.
  unlink(packaged_output_root, recursive = TRUE, force = TRUE)

  list(
    status = "success",
    query_bundle_file = query_bundle_file,
    run_parameters = list(pathway_p = p_cutoff, protein_p = protein_p_cutoff, abs_log2fc = fc_cutoff,
                          top_n = top_n, score_weights_pct = score_weights_pct),
    overall_preview_files = overall_preview_files,
    overview_source_files = overview_source_files,
    preview_category = if (nrow(manifest)) manifest[1, c("Database", "Category", "Comparison", "CategoryScore", "Reason")] else NULL,
    output_dir = output_dir,
    result_zip_file = result_zip_file
  )
}
