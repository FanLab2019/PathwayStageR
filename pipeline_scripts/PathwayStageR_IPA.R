# =============================================================================
# PathwayStageR | IPA
# =============================================================================
# Purpose
#   Summarise QIAGEN IPA canonical-pathway results across several comparisons,
#   organise the pathways by a curated category hierarchy, link significant
#   pathways to their molecules, and rank candidate molecules.
#
# Inputs (in the folder given by PATHWAYSTAGER_INPUT_DIR, default: working directory)
#   Input_IPA.xlsx
#     - one IPA export sheet per comparison (A2 = "Ingenuity Canonical Pathways");
#       the sheet name is the comparison name
#     - optional differential sheet: Name, ID, log2FC_<comparison>, p_value_<comparison>
#     - optional abundance sheet: row 1 = sample group, row 2 = Name, ID, sample names
#   IPA_category_tree.docx
#     - numbered hierarchy ("1.", "1.1", "1.1.1" ...); level 1 names the IPA class
#       (Metabolic, Signaling, Broad biological)
#
# Workflow
#   1. Settings, packages and shared helpers (plot style, file export)
#   2. Read and clean all inputs; build the molecule identity registry
#   3. Assign each pathway to its categories and filter the pathway table
#   4. Pathway-level figures: per-category detail bars and category summaries
#   5. Molecule-level figures: pathway-molecule links, redundancy and evidence panels
#   6. Candidate molecule scoring and the Top-N heatmap
#
# Principles
#   - Statistics (log2FC, p-values, IPA -log10 p and z-scores) are used as supplied;
#     missing values are never imputed.
#   - Molecules are identified by ID; names are only used for display and for
#     mapping IPA molecule names to IDs when the mapping is unique.
# =============================================================================


# 1. Settings, packages and shared helpers ------------------------------------

# 1.1 Analysis settings
# All thresholds and fixed parameters used later in the script.
PATHWAY_P_CUTOFF     <- 0.05                      # pathway significance threshold
FUZZY_HIGH_CUTOFF    <- 0.93                      # Jaro-Winkler similarity for a high-confidence name match
FUZZY_MEDIUM_CUTOFF  <- 0.88                      # below this a fuzzy match is "low" and discarded
PROTEINS_PER_PAGE    <- 24L                       # molecules per page in molecule detail figures
CANDIDATE_TOP_N      <- 10L                       # candidates kept per comparison
P_SCORE_CAP          <- 4                         # -log10(p) giving the full significance score S
FC_CAP_QUANTILE      <- 0.95                      # |log2FC| quantile giving the full effect score E
OPTIMAL_ORDER_MAX_ROWS <- 40L                     # above this, heatmap rows use plain Ward order
SCORE_WEIGHTS <- c(E = 50 / 3, S = 50 / 3, A = 50 / 3, P = 50)  # FinalScore weights (sum to 100)
CANDIDATE_MIN_ABS_LOG2FC <- 1                     # Top-N filter: minimum |log2FC| (same default as the web app; 0 = no filter)
CANDIDATE_MAX_P      <- 0.05                      # Top-N filter: molecule p < this value (same default as the web app; 1 = no filter)

# Category level shown for each IPA class.
DB_SETTINGS <- tibble::tibble(
  database_norm  = c("Metabolic", "Broad biological", "Signaling"),
  category_level = c("L3_name", "L2_name", "L2_name")
)
IPA_CLASSES <- DB_SETTINGS$database_norm

# Figure text: bold Arial; detail figures use larger text than summary figures.
PLOT_FONT_FAMILY    <- "Arial"
PLOT_FONT_FACE      <- "bold"
PLOT_TEXT_SIZE_PT   <- 14
DETAIL_TEXT_SIZE_PT <- 36

# 1.1b Optional overrides from environment variables (set by the web app; unset = the values above)
#   PATHWAYSTAGER_P_CUTOFF        pathway p cutoff
#   PATHWAYSTAGER_TOP_N           candidates per comparison
#   PATHWAYSTAGER_FC              minimum |log2FC| for the Top N
#   PATHWAYSTAGER_PROTEIN_P       molecule p cutoff for the Top N (p < cutoff)
#   PATHWAYSTAGER_SCORE_WEIGHTS   "E,S,A,P" weights summing to 100
#   PATHWAYSTAGER_FONT_REGULAR / PATHWAYSTAGER_FONT_BOLD   font files used instead of Arial
setting_from_env <- function(name, default, lower, upper, integer = FALSE) {
  text <- Sys.getenv(name, unset = "")
  if (!nzchar(text)) return(default)
  value <- suppressWarnings(as.numeric(text))
  if (!is.finite(value) || value < lower || value > upper || (integer && value != round(value))) {
    stop("Invalid value for ", name, ": ", text, call. = FALSE)
  }
  if (integer) as.integer(value) else value
}
PATHWAY_P_CUTOFF <- setting_from_env("PATHWAYSTAGER_P_CUTOFF", PATHWAY_P_CUTOFF, .Machine$double.xmin, 1)
CANDIDATE_TOP_N <- setting_from_env("PATHWAYSTAGER_TOP_N", CANDIDATE_TOP_N, 1, 100, integer = TRUE)
CANDIDATE_MIN_ABS_LOG2FC <- setting_from_env("PATHWAYSTAGER_FC", CANDIDATE_MIN_ABS_LOG2FC, 0, Inf)
CANDIDATE_MAX_P <- setting_from_env("PATHWAYSTAGER_PROTEIN_P", CANDIDATE_MAX_P, .Machine$double.xmin, 1)
weights_text <- Sys.getenv("PATHWAYSTAGER_SCORE_WEIGHTS", unset = "")
if (nzchar(weights_text)) {
  weights <- suppressWarnings(as.numeric(strsplit(weights_text, ",", fixed = TRUE)[[1]]))
  if (length(weights) != 4L || any(!is.finite(weights) | weights < 0) || abs(sum(weights) - 100) > 1e-6) {
    stop("PATHWAYSTAGER_SCORE_WEIGHTS needs four non-negative numbers (E,S,A,P) summing to 100.", call. = FALSE)
  }
  SCORE_WEIGHTS <- setNames(weights, names(SCORE_WEIGHTS))
}
# Figure formats to write ("png,pdf,svg"). PNG is always written: the web viewer previews it.
FIGURE_FORMATS <- unique(c("png", intersect(c("png", "pdf", "svg"),
  tolower(trimws(strsplit(Sys.getenv("PATHWAYSTAGER_FIGURE_FORMATS", unset = "png,pdf,svg"), ",", fixed = TRUE)[[1]])))))
LOGP_CUTOFF <- -log10(PATHWAY_P_CUTOFF)          # the pathway threshold on the IPA -log10(p) scale
P_TEXT      <- format(PATHWAY_P_CUTOFF)          # the threshold as shown in titles and notes, e.g. "0.05"
TOP_LABEL   <- paste0("Top", CANDIDATE_TOP_N)    # sheet, column and heatmap name, e.g. "Top10"

# 1.2 Packages
# Install missing packages once, then attach the ones used without a namespace prefix.
pkgs <- c("readxl", "officer", "dplyr", "stringr", "purrr", "tibble", "tidyr",
          "stringdist", "openxlsx", "ggplot2", "scales", "patchwork", "qpdf",
          "svglite", "ggforce", "showtext", "sysfonts", "systemfonts")
need <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(need) > 0) install.packages(need, dependencies = TRUE)

suppressPackageStartupMessages({
  library(readxl); library(officer); library(dplyr); library(stringr)
  library(purrr); library(tibble); library(tidyr); library(stringdist)
  library(openxlsx); library(ggplot2); library(scales); library(patchwork)
})

# 1.3 Input and output locations
input_dir <- path.expand(Sys.getenv("PATHWAYSTAGER_INPUT_DIR", unset = getwd()))
if (!dir.exists(input_dir)) {
  stop("Input directory does not exist: ", input_dir,
       ". Set PATHWAYSTAGER_INPUT_DIR to a valid folder.", call. = FALSE)
}
input_dir     <- normalizePath(input_dir, winslash = "/", mustWork = TRUE)
input_excel   <- file.path(input_dir, "Input_IPA.xlsx")
category_docx <- file.path(input_dir, "IPA_category_tree.docx")
output_dir    <- file.path(input_dir, "IPA_R_output")
related_excel_dir <- file.path(output_dir, "related_excel")
out_xlsx      <- file.path(related_excel_dir, "ipa_category_align_output.xlsx")

if (!file.exists(input_excel)) stop("Cannot find the IPA input workbook: ", input_excel, call. = FALSE)
if (!file.exists(category_docx)) stop("Cannot find the category tree: ", category_docx, call. = FALSE)
dir.create(related_excel_dir, recursive = TRUE, showWarnings = FALSE)
message("IPA input workbook: ", input_excel)

# Output folders, one set per IPA class.
pathway_summary_dir  <- function(db) file.path(output_dir, "pathway_level_analysis", "pathway_summary_plot", paste0(db, "_category_summary_plot"))
pathway_detailed_dir <- function(db) file.path(output_dir, "pathway_level_analysis", "pathway_detailed_plot", paste0(db, "_detailed_category_plots"))
molecule_summary_dir <- function(db) file.path(output_dir, "molecule_level_analysis", "molecule_summary_plot", paste0(db, "_molecule_summary_plot"))
molecule_detailed_dir <- function(db) file.path(output_dir, "molecule_level_analysis", "molecule_detailed_plot", paste0(db, "_molecule_detailed_plots"))
file_prefix <- function(db) gsub("[^a-z0-9]+", "_", tolower(db))   # e.g. "broad_biological"

# 1.4 Plot font and text style
# Register Arial for showtext when its font files exist; otherwise use the system sans-serif font.
# Font files given in PATHWAYSTAGER_FONT_REGULAR / _BOLD take Arial's place (the web app passes a
# bundled font so every figure uses the same one).
register_plot_arial <- function() {
  if (PLOT_FONT_FAMILY %in% sysfonts::font_families()) return(TRUE)
  fonts <- systemfonts::system_fonts()
  arial <- fonts[tolower(fonts$family) == "arial", , drop = FALSE]
  regular <- c(Sys.getenv("PATHWAYSTAGER_FONT_REGULAR"), arial$path[grepl("regular|normal|plain", arial$style, ignore.case = TRUE)],
               "/System/Library/Fonts/Supplemental/Arial.ttf", "/Library/Fonts/Arial.ttf",
               "C:/Windows/Fonts/arial.ttf")
  bold <- c(Sys.getenv("PATHWAYSTAGER_FONT_BOLD"), arial$path[grepl("bold", arial$style, ignore.case = TRUE) &
                         !grepl("italic|oblique", arial$style, ignore.case = TRUE)],
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf", "/Library/Fonts/Arial Bold.ttf",
            "C:/Windows/Fonts/arialbd.ttf")
  regular <- regular[file.exists(regular)]
  bold <- bold[file.exists(bold)]
  if (!length(regular) || !length(bold)) return(FALSE)
  sysfonts::font_add(PLOT_FONT_FAMILY, regular = regular[1], bold = bold[1])
  TRUE
}
if (!register_plot_arial()) {
  PLOT_FONT_FAMILY <- "sans"
  message("Arial font files unavailable; using the system sans-serif font.")
}

# Text layers (geom_text, annotate) default to the figure font; sizes are given in pt.
geom_size <- function(pt) pt / ggplot2::.pt
update_geom_defaults("text",  list(family = PLOT_FONT_FAMILY, fontface = PLOT_FONT_FACE,
                                   colour = "black", size = geom_size(PLOT_TEXT_SIZE_PT)))
update_geom_defaults("label", list(family = PLOT_FONT_FAMILY, fontface = PLOT_FONT_FACE,
                                   colour = "black", size = geom_size(PLOT_TEXT_SIZE_PT)))

# Theme text element in the figure font.
bold_text <- function(size = PLOT_TEXT_SIZE_PT, ...) {
  element_text(family = PLOT_FONT_FAMILY, face = PLOT_FONT_FACE, size = size, colour = "black", ...)
}

# Fill colour from a 0-1 shade on a two-or-more colour ramp; NA shades use `na_shade`.
shade_palette <- function(colours, na_shade = 0.5) {
  ramp <- scales::col_numeric(colours, domain = c(0, 1))
  function(x) ramp(ifelse(is.na(x), na_shade, x))
}

# 1.5 Text helpers for labels, file names and sheet names
clean_text <- function(x) str_squish(str_replace_all(as.character(x), "[\r\n\t]+", " "))

# Comparison key: case, separators and "versus" spellings do not distinguish comparisons.
normalize_group <- function(x) {
  clean_text(x) %>%
    str_to_lower() %>%
    str_replace_all("versus|\\bvs\\.?\\b|/|\\\\", " vs ") %>%
    str_replace_all("[_.-]", " ") %>%
    str_replace_all("\\s+vs\\s+", " vs ") %>%
    str_squish()
}
pretty_group <- function(x) str_squish(str_replace_all(clean_text(x), "_", " "))
normalize_lower <- function(x) str_to_lower(str_trim(as.character(x)))

ipa_class_label <- function(x) {
  labels <- c("metabolic" = "Metabolic", "broad biological" = "Broad biological", "signaling" = "Signaling")
  out <- unname(labels[tolower(gsub("[ _-]+", " ", as.character(x)))])
  ifelse(is.na(out), as.character(x), out)
}

safe_filename <- function(x) {
  as.character(x) %>%
    str_replace_all("[/:*?\"<>|\\\\]", "_") %>%
    str_replace_all("\\s+", "_") %>%
    str_replace_all("_+", "_") %>%
    str_sub(1, 180) %>%
    str_to_lower() %>%
    str_replace_all("^_+|_+$", "")
}

# Excel sheet names: at most 31 characters, no forbidden characters, unique within a workbook.
safe_sheet <- function(x, existing = character()) {
  x <- str_trim(str_replace_all(as.character(x), "[:\\\\/\\?\\*\\[\\]]", "_"))
  if (is.na(x) || x == "") x <- "sheet"
  base <- substr(x, 1, 31)
  x <- base
  k <- 1
  while (x %in% existing) {
    k <- k + 1
    suffix <- paste0("_", k)
    x <- paste0(substr(base, 1, max(1, 31 - nchar(suffix))), suffix)
  }
  x
}

# Wrap a long label onto at most two lines.
wrap_once <- function(x, width = 42) {
  vapply(strsplit(stringr::str_wrap(x, width = width), "\n", fixed = TRUE), function(v) {
    if (length(v) > 2) paste(v[1], paste(v[-1], collapse = " "), sep = "\n") else paste(v, collapse = "\n")
  }, character(1))
}

# 1.6 Excel and text exports
# Every table is written with a frozen header row, filters and automatic column widths.
add_excel_sheet <- function(wb, sheet_name, data) {
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, data)
  freezePane(wb, sheet_name, firstRow = TRUE)
  if (ncol(data) > 0) {
    setColWidths(wb, sheet_name, cols = seq_len(ncol(data)), widths = "auto")
    addFilter(wb, sheet_name, row = 1, cols = seq_len(ncol(data)))
  }
}

# openxlsx writes a drawing/VML relationship for every worksheet even when the sheet
# has no drawing, and does not create the target files. Excel ignores the unused link,
# but strict readers such as Python openpyxl refuse the file. Remove links whose target
# is missing; if anything fails, keep the workbook exactly as openxlsx wrote it.
strip_dangling_xlsx_rels <- function(path) {
  path <- normalizePath(path, mustWork = TRUE)
  tmp <- tempfile("xlsx_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  tryCatch({
    utils::unzip(path, exdir = tmp)
    rels_dir <- file.path(tmp, "xl", "worksheets", "_rels")
    changed <- FALSE
    for (f in list.files(rels_dir, pattern = "\\.rels$", full.names = TRUE)) {
      x <- paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "")
      for (r in regmatches(x, gregexpr("<Relationship [^>]*/>", x))[[1]]) {
        if (grepl('TargetMode="External"', r, fixed = TRUE)) next
        target <- sub('.*Target="([^"]+)".*', "\\1", r)
        if (!file.exists(file.path(tmp, "xl", "worksheets", target))) {
          x <- sub(r, "", x, fixed = TRUE)
          changed <- TRUE
        }
      }
      writeLines(x, f, useBytes = TRUE)
    }
    if (changed) {
      parts <- list.files(tmp, recursive = TRUE, all.files = TRUE)
      parts <- parts[order(parts != "[Content_Types].xml")]
      cleaned <- tempfile(fileext = ".xlsx")
      zip::zip(cleaned, files = parts, root = tmp, mode = "mirror")
      file.copy(cleaned, path, overwrite = TRUE)
      unlink(cleaned)
    }
  }, error = function(e) warning("Excel clean-up skipped for ", basename(path), ": ", conditionMessage(e)))
  invisible(path)
}

# Write a named list of tables, one sheet each.
write_excel <- function(sheets, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  wb <- createWorkbook()
  for (nm in names(sheets)) add_excel_sheet(wb, nm, as.data.frame(sheets[[nm]]))
  saveWorkbook(wb, path, overwrite = TRUE)
  strip_dangling_xlsx_rels(path)
  message("Saved Excel: ", path)
}

# Small text file recording how a figure set was produced.
# Sheets for a per-class workbook: one sheet with all rows, then one sheet per category.
sheets_by_category <- function(table, all_name = "ALL") {
  sheets <- list(table)
  names(sheets) <- all_name
  for (cat1 in sort(unique(table$Category))) {
    sheets[[safe_sheet(cat1, names(sheets))]] <- filter(table, Category == cat1)
  }
  sheets
}

write_run_info <- function(path, db_name, category_level, extra = character()) {
  writeLines(c(
    paste0("database: ", db_name),
    paste0("category_level: ", category_level),
    paste0("input_file: ", out_xlsx),
    "filter_rule: confidence != low; Unclassified assignments excluded",
    paste0("removed_low_confidence_rows_total: ", removed_low_n),
    paste0("removed_unclassified_rows_total: ", removed_unclassified_n),
    paste0("p_cut_logp: ", LOGP_CUTOFF),
    extra,
    paste0("groups: ", paste(groups_all, collapse = " | "))
  ), con = path)
}

# 1.7 Figure export (PNG, PDF and editable SVG)
# Wrap comparison labels so each fits the width of its facet at the given font size.
fit_group_labels_to_facets <- function(p, labels, width, height, fontsize) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp, width = width, height = height, family = "sans")
  device <- grDevices::dev.cur()
  on.exit({
    try(showtext::showtext_end(), silent = TRUE)
    if (device %in% grDevices::dev.list()) grDevices::dev.off(which = device)
    unlink(tmp)
  }, add = TRUE)
  showtext::showtext_begin()
  gt <- ggplot2::ggplotGrob(p)
  n_panels <- length(unique(gt$layout$l[grepl("^panel", gt$layout$name)]))
  fixed_width <- grid::convertWidth(sum(gt$widths), "in", valueOnly = TRUE)
  available <- (width - fixed_width) / max(1, n_panels) - 0.25
  if (!is.finite(available) || available <= 0) stop("Plot is too narrow for group labels; increase the export width.")
  text_width <- function(label) {
    grid::convertWidth(grid::grobWidth(grid::textGrob(label, gp = grid::gpar(
      fontfamily = PLOT_FONT_FAMILY, fontface = PLOT_FONT_FACE, fontsize = fontsize))), "in", valueOnly = TRUE)
  }
  # Greedy word wrap; a single word longer than the facet is broken between letters.
  fit_one <- function(label) {
    label <- str_squish(label)
    if (text_width(label) <= available) return(label)
    lines <- character()
    current <- ""
    for (word in strsplit(label, " ", fixed = TRUE)[[1]]) {
      candidate <- if (nzchar(current)) paste(current, word) else word
      if (text_width(candidate) <= available) { current <- candidate; next }
      if (nzchar(current)) lines <- c(lines, current)
      current <- ""
      for (letter in strsplit(word, "", fixed = TRUE)[[1]]) {
        candidate <- paste0(current, letter)
        if (nzchar(current) && text_width(candidate) > available) {
          lines <- c(lines, current)
          current <- letter
        } else current <- candidate
      }
    }
    if (nzchar(current)) lines <- c(lines, current)
    paste(lines, collapse = "\n")
  }
  setNames(vapply(labels, fit_one, character(1)), names(labels))
}

# SVG device that keeps text as editable text (showtext would convert it to outlines).
editable_svg_device <- function(file, width, height, bg = "white", ...) {
  showtext::showtext_auto(FALSE)
  svglite::svglite(file = file, width = width, height = height, bg = bg, ...)
}

# Save one figure as PNG, PDF and SVG.
#   text_size      base text size applied to the whole figure
#   fit_to_content enlarge the page when the drawn plot is larger than width x height
# Each file is written to a temporary path first, so a failed export never leaves a broken file;
# failures are logged to plot_export_errors.log and do not stop the analysis.
save_plot <- function(p, file_base, width, height, text_size = PLOT_TEXT_SIZE_PT,
                      fit_to_content = FALSE, dpi = 300) {
  p <- p & theme(text = bold_text(text_size))
  if (fit_to_content) {
    grDevices::pdf(file = NULL, width = width, height = height)
    g <- ggplot2::ggplotGrob(p)
    grDevices::dev.off()
    width  <- max(width,  grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE) + 3)
    height <- max(height, grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE) + 3)
  }
  showtext::showtext_auto(TRUE)
  previous_options <- showtext::showtext_opts()
  on.exit({
    do.call(showtext::showtext_opts, previous_options)
    showtext::showtext_auto(FALSE)
  }, add = TRUE)

  safe_save <- function(final_file, save_fun, label) {
    dir.create(dirname(final_file), recursive = TRUE, showWarnings = FALSE)
    tmp_file <- tempfile(".plot_export_", tmpdir = dirname(final_file), fileext = paste0(".", tools::file_ext(final_file)))
    on.exit(unlink(tmp_file), add = TRUE)
    ok <- tryCatch({
      save_fun(tmp_file)
      if (!file.exists(tmp_file) || isTRUE(file.info(tmp_file)$size <= 0)) stop(label, " output file is empty")
      if (!file.copy(tmp_file, final_file, overwrite = TRUE)) stop("could not move the temporary file")
      TRUE
    }, error = function(e) {
      msg <- paste0("Could not save ", label, ": ", final_file, "\nReason: ", conditionMessage(e))
      try(cat(format(Sys.time()), " | ", msg, "\n", file = file.path(dirname(final_file), "plot_export_errors.log"),
              append = TRUE), silent = TRUE)
      warning(msg, call. = FALSE, immediate. = TRUE)
      FALSE
    })
    if (ok) message("Saved ", label, ": ", final_file)
    invisible(ok)
  }

  # PNG: lower the resolution for very large figures to stay within device limits.
  png_dpi <- max(1, min(dpi, floor(16000 / max(width, height)), floor(sqrt(4e7 / (width * height)))))
  if (png_dpi < dpi) message("Large PNG (", round(width, 1), " x ", round(height, 1), " in); using dpi = ", png_dpi)
  showtext::showtext_opts(dpi = png_dpi)
  safe_save(paste0(file_base, ".png"), function(path) {
    ggsave(path, plot = p, width = width, height = height, dpi = png_dpi, bg = "white", limitsize = FALSE)
  }, "PNG")

  if ("pdf" %in% FIGURE_FORMATS) safe_save(paste0(file_base, ".pdf"), function(path) {
    grDevices::pdf(file = path, width = width, height = height, family = "sans",
                   useDingbats = FALSE, bg = "white", onefile = TRUE)
    device <- grDevices::dev.cur()
    on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(which = device), add = TRUE)
    showtext::showtext_begin()
    print(p)
    showtext::showtext_end()
    grDevices::dev.off(which = device)
    if (qpdf::pdf_length(path) < 1L) stop("PDF contains no readable pages")
  }, "PDF")

  if ("svg" %in% FIGURE_FORMATS) safe_save(paste0(file_base, ".svg"), function(path) {
    ggsave(path, plot = p, width = width, height = height, device = editable_svg_device,
           bg = "white", limitsize = FALSE)
  }, "SVG")
  # Free the rendered figure now: without this, memory climbs page after page.
  invisible(gc(verbose = FALSE))
}

# Merge single-figure PDFs into one document; a failed merge keeps the individual files.
combine_pdfs <- function(files, output) {
  files <- files[file.exists(files)]
  if (!length(files)) return(invisible(FALSE))
  tryCatch({
    qpdf::pdf_combine(files, output)
    message("Saved combined PDF: ", output)
  }, error = function(e) message("PDF merge failed; individual PDFs kept: ", conditionMessage(e)))
}

# 2. Read and clean inputs -----------------------------------------------------

# 2.1 Numeric cleaning
# Excel exports contain text placeholders ("NA", "#DIV/0!", "-") and odd minus signs.
# These become NA; real numbers, including 0, are kept. Nothing is imputed.
MISSING_TOKENS <- c("", "NA", "N/A", "N.A.", "NAN", "NULL", "NONE", "ND", "N/D",
                    "NOT AVAILABLE", "NOT DETECTED", "MISSING", "-", "--", ".",
                    "#N/A", "#N/A!", "#DIV/0!", "#NUM!", "#VALUE!", "#REF!",
                    "#NAME?", "#NULL!", "#SPILL!", "#CALC!", "INF", "+INF", "-INF",
                    "INFINITY", "+INFINITY", "-INFINITY")

to_numeric <- function(x, column = "numeric evidence") {
  z <- trimws(gsub("[   ]", " ", as.character(x)))
  z <- gsub("[−–]", "-", z)
  missing <- is.na(z) | toupper(z) %in% MISSING_TOKENS
  z[missing] <- NA_character_
  v <- suppressWarnings(as.numeric(z))
  bad <- !missing & is.na(v)
  if (any(bad)) warning("Invalid numeric values in ", column, " (", sum(bad), "); treated as NA: ",
                        paste(head(unique(z[bad]), 3), collapse = ", "), call. = FALSE)
  v[!is.finite(v)] <- NA_real_
  v
}

# Molecular p-values must lie in [0, 1]. A p-value of 0 (e.g. an adjusted p that underflowed in
# DESeq2) is kept and scored as maximally significant (S = 1); values below 0 or above 1 are missing.
to_p_value <- function(x, column = "p-value") {
  v <- to_numeric(x, column)
  bad <- !is.na(v) & (v < 0 | v > 1)
  if (any(bad)) message("Invalid p-values (outside [0,1]) in ", column, ": ", sum(bad), "; treated as NA.")
  n_zero <- sum(!is.na(v) & v == 0)
  if (n_zero > 0) message("p-values equal to 0 in ", column, ": ", n_zero, "; scored as S = 1.")
  v[bad] <- NA_real_
  v
}

# IPA -log10(p) must be >= 0 (0 means p = 1).
to_logp <- function(x, column = "-log10(p-value)") {
  v <- to_numeric(x, column)
  v[!is.na(v) & v < 0] <- NA_real_
  v
}

# 2.2 Category hierarchy (DOCX)
# Each numbered line ("1.2.3 Name") is a node. For every node the script records the code and the
# name of each ancestor level (L1_code ... Lk_name), and the IPA class taken from the level-1 name.
# Names are also turned into matching keys so spelling variants of a pathway name still match.
# Two keys are made: the full key keeps the text in brackets, because it often names a different
# pathway ("G alpha (i)" vs "G alpha (q) signalling events", "Cardiac Hypertrophy Signaling
# (Enhanced)"); the short key (keep_brackets = FALSE) drops it and is only a fallback (see 3.1).
norm_key <- function(x, keep_brackets = FALSE) {
  bracket_pattern <- if (keep_brackets) "[\\(\\)\\[\\]]" else "\\([^\\)]*\\)|\\[[^\\]]*\\]"
  as.character(x) %>%
    str_replace_all("[‘’′´]", "'") %>%
    str_replace_all("[–—]", "-") %>%
    str_replace_all("β|ß", "beta") %>%
    str_replace_all("α", "alpha") %>%
    str_replace_all("γ", "gamma") %>%
    str_replace_all("κ", "kappa") %>%
    str_replace_all(bracket_pattern, " ") %>%
    str_replace_all("[^[:alnum:]\\s\\-]", " ") %>%
    str_replace_all("-", " ") %>%
    str_to_lower() %>%
    str_replace_all("\\bnf\\s*kappa\\s*b\\b", "nfkb") %>%
    str_replace_all("\\bnf\\s*kb\\b", "nfkb") %>%
    str_replace_all("\\bpi\\s*3\\s*k\\b", "pi3k") %>%
    str_replace_all("\\btumou?r necrosis factor\\b", "tnf") %>%
    str_replace_all("\\btnfs\\b", "tnf") %>%
    str_squish()
}

# The older hierarchy used "Reactome" for the Broad biological class; both spellings are accepted.
normalize_ipa_class_text <- function(x) {
  x <- str_replace_all(as.character(x), regex("reactome", ignore_case = TRUE),
                       "Broad biological")
  str_replace_all(x, regex("broad[ _-]+biological", ignore_case = TRUE), "Broad biological")
}

detect_database_from_L1 <- function(L1_name) {
  x <- str_to_lower(normalize_ipa_class_text(L1_name))
  case_when(
    str_detect(x, "metabolic") ~ "Metabolic",
    str_detect(x, "broad[ _-]+biological") ~ "Broad biological",
    str_detect(x, "signaling|signalling") ~ "Signaling",
    TRUE ~ NA_character_
  )
}

read_category_tree <- function(docx_path) {
  lines <- officer::docx_summary(officer::read_docx(docx_path))$text %>%
    clean_text() %>%
    normalize_ipa_class_text()
  numbered <- str_match(lines, "^(\\d+(?:\\.\\d+)*)\\.?\\s+(.+)$")
  parsed <- tibble(raw_text = lines, tree_id = numbered[, 2], category_name = str_squish(numbered[, 3])) %>%
    filter(!is.na(tree_id), !is.na(category_name), category_name != "") %>%
    mutate(level = str_count(tree_id, "\\.") + 1, key = norm_key(category_name), full_key = norm_key(category_name, keep_brackets = TRUE))
  if (nrow(parsed) == 0) stop("No numbered category lines were parsed from: ", docx_path, call. = FALSE)

  parts <- str_split(parsed$tree_id, "\\.")
  levels <- seq_len(max(parsed$level))
  codes <- lapply(levels, function(k) vapply(parts, function(p) {
    if (length(p) >= k) paste(p[seq_len(k)], collapse = ".") else NA_character_
  }, character(1)))
  names(codes) <- paste0("L", levels, "_code")
  ancestor_names <- lapply(codes, function(code) parsed$category_name[match(code, parsed$tree_id)])
  names(ancestor_names) <- paste0("L", levels, "_name")

  bind_cols(parsed, as_tibble(codes), as_tibble(ancestor_names)) %>%
    mutate(database = detect_database_from_L1(L1_name))
}

category_tree <- read_category_tree(category_docx)
max_level <- max(category_tree$level)
message("Parsed category tree:")
print(category_tree %>% count(database, level))

# 2.3 IPA pathway sheets
# A sheet is an IPA export when A2 reads "Ingenuity Canonical Pathways"; each such sheet is
# one comparison and its sheet name becomes the comparison name.
all_input_sheet_names <- readxl::excel_sheets(input_excel)
sheet_names <- all_input_sheet_names[map_lgl(all_input_sheet_names, function(sh) {
  a2 <- suppressMessages(readxl::read_excel(input_excel, sheet = sh, range = "A2:A2", col_names = FALSE))
  any(as.matrix(a2) == "Ingenuity Canonical Pathways", na.rm = TRUE)
})]
if (!length(sheet_names)) {
  stop("No IPA pathway sheet found (cell A2 must be 'Ingenuity Canonical Pathways') in: ", input_excel, call. = FALSE)
}

# Two sheet names that differ only in case or separators ("KO_vs_WT", "KO-vs-WT") would be merged.
colliding <- sheet_names[normalize_group(sheet_names) %in% normalize_group(sheet_names)[duplicated(normalize_group(sheet_names))]]
if (length(colliding)) {
  stop("These sheet names become identical after normalization; please rename them:\n",
       paste(colliding, collapse = "\n"), call. = FALSE)
}
message("Comparisons (IPA sheets): ", paste(sheet_names, collapse = " | "))

read_ipa_sheet <- function(sheet_name) {
  dat <- readxl::read_excel(input_excel, sheet = sheet_name,
                            range = readxl::cell_limits(c(2L, 1L), c(NA_integer_, NA_integer_)))
  names(dat) <- clean_text(names(dat))
  if (!"Ingenuity Canonical Pathways" %in% names(dat)) {
    stop("Missing column 'Ingenuity Canonical Pathways' in sheet: ", sheet_name, call. = FALSE)
  }
  for (col in intersect(c("-log(p-value)", "-log10(p-value)"), names(dat))) {
    dat[[col]] <- to_logp(dat[[col]], paste(sheet_name, col, sep = "::"))
  }
  for (col in intersect(c("z-score", "z score", "Z-score", "Z score", "Ratio"), names(dat))) {
    dat[[col]] <- to_numeric(dat[[col]], paste(sheet_name, col, sep = "::"))
  }
  if ("Molecules" %in% names(dat)) dat$Molecules <- as.character(dat$Molecules)
  dat %>%
    filter(!is.na(`Ingenuity Canonical Pathways`), `Ingenuity Canonical Pathways` != "") %>%
    mutate(
      group_name = clean_text(sheet_name),
      source_sheet = sheet_name,
      source_file = basename(input_excel),
      pathway_name = clean_text(`Ingenuity Canonical Pathways`),
      pathway_key = norm_key(pathway_name),
      pathway_full_key = norm_key(pathway_name, keep_brackets = TRUE),
      .before = 1
    )
}

combined_ipa <- map_dfr(sheet_names, read_ipa_sheet)
if (!nrow(combined_ipa)) stop("No IPA pathway rows were read from: ", input_excel, call. = FALSE)
message("IPA pathway rows per comparison:")
print(count(combined_ipa, group_name, name = "pathway_rows"))

# 2.4 Molecule evidence sheets (optional)
# Identity columns are recognised by header name only (never by guessing from cell contents):
# exactly one Name-type and one ID-type column must be present.
identity_role <- function(headers) {
  key <- tolower(gsub("[^a-zA-Z0-9]", "", as.character(headers)))
  out <- rep(NA_character_, length(key))
  out[key %in% c("name", "names", "genename", "genenames", "gene", "genes", "genesymbol",
                 "genesymbols", "symbol", "symbols", "pggenes", "pggene", "pggenenames",
                 "proteinname", "proteinnames", "pgproteinname", "pgproteinnames",
                 "moleculename", "molecularname")] <- "Name"
  out[key %in% c("id", "ids", "identifier", "identifiers", "proteinid", "proteinids",
                 "proteingroup", "proteingroups", "pgproteingroup", "pgproteingroups",
                 "pgproteinaccessions", "pgproteinids", "geneid", "geneids", "ensemblid",
                 "ensemblgeneid", "entrezid", "entrezgeneid", "entrezgene", "entrez", "uniprot",
                 "uniprotid", "uniprotaccession", "uniprotaccessions", "accession", "accessions",
                 "proteinaccession", "proteinaccessions", "moleculeid")] <- "ID"
  out
}

identity_positions <- function(headers) {
  roles <- identity_role(headers)
  if (sum(roles == "Name", na.rm = TRUE) != 1L || sum(roles == "ID", na.rm = TRUE) != 1L) return(NULL)
  c(Name = which(roles == "Name"), ID = which(roles == "ID"))
}

sheet_key <- function(x) tolower(gsub("[^a-zA-Z0-9]", "", x))

# Pick the single sheet that satisfies `is_candidate`; warn when a sheet with an expected name does not.
find_evidence_sheet <- function(is_candidate, expected_keys, label, hint) {
  candidates <- keep(all_input_sheet_names, is_candidate)
  expected <- all_input_sheet_names[sheet_key(all_input_sheet_names) %in% expected_keys]
  if (length(setdiff(expected, candidates))) {
    warning(label, " sheet(s) not recognized: ", paste(setdiff(expected, candidates), collapse = ", "), ". ", hint, call. = FALSE)
  }
  if (length(candidates) > 1L) stop("Only one ", label, " sheet is allowed; found: ", paste(candidates, collapse = ", "), call. = FALSE)
  if (length(candidates)) candidates[[1]] else NULL
}

read_header_row <- function(sheet, range) {
  h <- suppressMessages(readxl::read_excel(input_excel, sheet = sheet, range = range, col_names = FALSE,
                                           col_types = "text", .name_repair = "minimal"))
  clean_text(as.character(unlist(h[1, ], use.names = FALSE)))
}

# Molecule ID key: upper case, trimmed; placeholder texts become NA.
normalize_id <- function(x) {
  x <- str_to_upper(str_squish(as.character(x)))
  x[x %in% c("", "NA", "N/A", "NAN", "NULL", "UNKNOWN", "UNMAPPED", "-", ".", "#N/A", "#DIV/0!",
             "#NUM!", "#VALUE!", "#REF!", "#NAME?", "#NULL!")] <- NA_character_
  x
}

# Differential sheet headers may put the metric before or after the comparison name
# ("log2FC_KO vs WT" or "KO vs WT_log2FC"); both are rewritten as "<metric>_<comparison>".
standardize_differential_headers <- function(headers) {
  headers <- trimws(headers)
  headers <- sub("^p_?value_(.+)$", "p_value_\\1", headers, ignore.case = TRUE)
  trailing <- !is.na(headers) & !grepl("^(log2FC|p_value)_", headers, ignore.case = TRUE)
  headers[trailing] <- sub("^(.+)_log2FC$", "log2FC_\\1", headers[trailing], ignore.case = TRUE)
  trailing_p <- trailing & !grepl("^log2FC_", headers, ignore.case = TRUE)
  headers[trailing_p] <- sub("^(.+)_p_?value$", "p_value_\\1", headers[trailing_p], ignore.case = TRUE)
  headers
}

# Differential sheet: row 1 = Name, ID, log2FC_<comparison>, p_value_<comparison>; data from row 2.
# Values are kept as text here and converted when the long table is built (section 5.1).
read_differential_sheet <- function() {
  sh <- find_evidence_sheet(
    function(s) {
      nm <- read_header_row(s, readxl::cell_limits(c(1L, 1L), c(1L, NA_integer_)))
      std <- standardize_differential_headers(nm)
      !is.null(identity_positions(nm)) && any(grepl("^log2FC_", std, ignore.case = TRUE)) &&
        any(grepl("^p_value_", std, ignore.case = TRUE))
    },
    c("logfcp", "differentialresults", "differentialanalysis"), "Differential",
    "Row 1 needs one Name column, one ID column, and log2FC_ / p_value_ columns per comparison.")
  if (is.null(sh)) return(NULL)
  dat <- suppressMessages(readxl::read_excel(input_excel, sheet = sh, col_types = "text", .name_repair = "minimal"))
  nm <- clean_text(names(dat))
  # Drop empty unnamed columns (e.g. formatted cells to the right of the data).
  keep_col <- !((is.na(nm) | nm == "") & vapply(dat, function(col) all(is.na(col)), logical(1)))
  dat <- dat[, keep_col, drop = FALSE]
  nm <- nm[keep_col]
  if (anyNA(nm) || any(nm == "") || anyDuplicated(nm)) stop("Missing or duplicate column names in row 1 of: ", sh, call. = FALSE)
  pos <- identity_positions(nm)
  message("Differential sheet: ", sh, " | Name = ", nm[pos["Name"]], " | ID = ", nm[pos["ID"]])
  # The original Name / ID headers (e.g. "Gene name", "UniProt") tell what kind of identifier each is.
  identity_headers <- setNames(nm[pos], names(pos))
  nm[pos] <- names(pos)
  names(dat) <- nm
  list(data = dat, sheet = sh, identity_headers = identity_headers)
}

# Abundance values are either linear intensities or already log-transformed. The rank panel takes
# log10 only of linear data. Set PATHWAYSTAGER_ABUNDANCE_SCALE to "linear" or "log" to override;
# otherwise negative values or a maximum of 50 or less are taken as log-scale data.
detect_abundance_scale <- function(values) {
  setting <- tolower(Sys.getenv("PATHWAYSTAGER_ABUNDANCE_SCALE", unset = "auto"))
  if (setting %in% c("linear", "log")) {
    message("Abundance scale (set by PATHWAYSTAGER_ABUNDANCE_SCALE): ", setting)
    return(setting)
  }
  if (setting != "auto") stop("PATHWAYSTAGER_ABUNDANCE_SCALE must be auto, linear or log.", call. = FALSE)
  values <- values[is.finite(values)]
  if (!length(values)) return("linear")
  scale <- if (any(values < 0) || max(values) <= 50) "log" else "linear"
  message("Abundance scale detected automatically: ", scale, " (range ", signif(min(values), 3), " to ",
          signif(max(values), 3), "). Set PATHWAYSTAGER_ABUNDANCE_SCALE to override.")
  scale
}

# Abundance sheet: row 1 = sample group above each sample, row 2 = Name, ID, sample names,
# data from row 3. Repeated IDs are merged per sample: identical values are kept, conflicting
# values become NA (a repeated row is not an extra replicate).
read_abundance_sheet <- function() {
  sh <- find_evidence_sheet(
    function(s) { nm <- read_header_row(s, "A2:B2"); length(nm) == 2L && !is.null(identity_positions(nm)) },
    c("abundance", "aabundance", "expression", "intensity"), "Abundance",
    "A2/B2 must contain one Name column and one ID column in either order.")
  if (is.null(sh)) return(NULL)
  dat <- suppressMessages(readxl::read_excel(input_excel, sheet = sh, range = readxl::cell_limits(c(2L, 1L), c(NA_integer_, NA_integer_)),
                                             col_types = "text", .name_repair = "minimal"))
  nm <- clean_text(names(dat))
  if (length(nm) < 3L || anyNA(nm) || any(nm == "") || anyDuplicated(nm)) {
    stop("Row 2 requires unique, non-empty identifiers and sample names: ", sh, call. = FALSE)
  }
  pos <- identity_positions(nm[1:2])
  if (is.null(pos)) stop("Ambiguous or missing identity columns in sheet: ", sh, call. = FALSE)
  message("Abundance sheet: ", sh, " | Name = ", nm[pos["Name"]], " | ID = ", nm[pos["ID"]])
  identity_headers <- setNames(nm[pos], names(pos))
  nm[pos] <- names(pos)
  if (anyDuplicated(nm)) stop("Sample names conflict with Name/ID in sheet: ", sh, call. = FALSE)
  names(dat) <- nm
  samples <- nm[-(1:2)]
  groups <- read_header_row(sh, readxl::cell_limits(c(1L, 1L), c(1L, length(nm))))[-(1:2)]
  if (length(groups) != length(samples) || anyNA(groups) || any(groups == "")) {
    stop("Every sample column from C onward needs a group label above it in row 1: ", sh, call. = FALSE)
  }
  for (col in samples) dat[[col]] <- to_numeric(dat[[col]], paste(sh, col, sep = "::"))

  identity_data <- dat[, c("Name", "ID")]
  ids <- normalize_id(dat$ID)
  repeated <- unique(ids[!is.na(ids) & duplicated(ids)])
  for (key in repeated) {
    ix <- which(ids == key)
    for (col in samples) {
      vals <- unique(dat[[col]][ix][is.finite(dat[[col]][ix])])
      dat[[col]][ix] <- if (length(vals) == 1L) vals else NA_real_
    }
  }
  if (length(repeated)) message("Repeated abundance IDs merged; conflicting values set to NA: ", length(repeated))
  dat <- dat[!duplicated(ids) | is.na(ids), , drop = FALSE]

  sample_map <- tibble(sample_column = samples, abundance_group = groups)
  message("Sample grouping read from row 1 (please verify):")
  print(sample_map, n = nrow(sample_map))
  list(data = dat, identity_data = identity_data, identity_headers = identity_headers,
       abundance_cols = samples, sample_map = sample_map,
       abundance_scale_type = detect_abundance_scale(unlist(dat[samples], use.names = FALSE)))
}

ms_statistics_info <- read_differential_sheet()
abundance_info <- read_abundance_sheet()

# 2.5 Molecule identity registry
# The ID is the analysis key; the Name is the display label. IPA lists molecules by name, so each
# IPA molecule is mapped to an ID in this order:
#   1. the name is itself an ID;
#   2. the name equals a whole Name cell that belongs to exactly one ID;
#   3. the name is one member of a protein-group Name ("Ano3" in "Ano3;Ano4") of exactly one ID.
# Names shared by several IDs are not assigned; such molecules (and unknown names) are kept as
# "UNRESOLVED::<name>" for pathway summaries but never enter candidate scoring.
build_identity_registry <- function(tables) {
  pairs <- bind_rows(lapply(tables, function(t) if (!is.null(t)) tibble(ID = normalize_id(t$ID), Name = trimws(as.character(t$Name)))))
  if (!nrow(pairs)) return(list(ids = character(), aliases = list(), group_aliases = list(), labels = character()))
  pairs <- filter(pairs, !is.na(ID))
  named <- filter(pairs, !is.na(normalize_id(Name)))
  # Display label: the first Name given for each ID (differential sheet first, then abundance).
  labels <- named[!duplicated(named$ID), ]
  alias_map <- function(alias, id) {
    keep <- !is.na(alias)
    lapply(split(id[keep], alias[keep]), unique)
  }
  aliases <- alias_map(normalize_id(named$Name), named$ID)
  members <- strsplit(named$Name, ";")
  group_aliases <- alias_map(normalize_id(unlist(members)), rep(named$ID, lengths(members)))
  ambiguous <- sum(lengths(aliases) > 1L)
  if (ambiguous) message("Names shared by several IDs (not assigned automatically): ", ambiguous)
  list(ids = unique(pairs$ID), aliases = aliases, group_aliases = group_aliases,
       labels = setNames(labels$Name, labels$ID))
}

identity <- build_identity_registry(list(ms_statistics_info$data, abundance_info$identity_data))

# Split an IPA "Molecules" cell into molecule names ("A,B,C"); IPA's "(includes others)" note is removed.
split_pathway_molecules <- function(x) {
  if (length(x) == 0 || is.na(x) || str_squish(x) == "") return(character(0))
  out <- str_squish(unlist(str_split(as.character(x), "\\s*[;,|]\\s*|\\s*\\n\\s*")))
  out <- str_remove(out, regex("\\s*\\(includes others\\)$", ignore_case = TRUE))
  sort(unique(str_to_upper(out[!is.na(out) & out != ""])))
}

# Map IPA molecule names to IDs (see 2.5); unmatched names become "UNRESOLVED::<name>".
resolve_molecule_ids <- function(x) {
  vapply(normalize_id(x), function(k) {
    if (is.na(k)) return(NA_character_)
    if (k %in% identity$ids) return(k)
    hit <- identity$aliases[[k]]
    if (is.null(hit)) hit <- identity$group_aliases[[k]]
    if (length(hit) == 1L) hit else paste0("UNRESOLVED::", k)
  }, character(1), USE.NAMES = FALSE)
}

# Display name for an ID: its Name, or the ID / original IPA name when no Name exists.
display_name <- function(ids) {
  keys <- normalize_id(ids)
  labels <- unname(identity$labels[keys])
  labels[!is.na(labels) & trimws(labels) == ""] <- NA_character_
  fallback <- is.na(labels) & !is.na(keys)
  labels[fallback] <- sub("^UNRESOLVED::", "", keys[fallback])
  labels
}

# 3. Assign pathways to categories and build the analysis table ------------------

# 3.1 Match each IPA pathway to the category hierarchy
# A pathway may be listed under several categories (and IPA classes); it is assigned to all of them,
# so it counts in every category it belongs to.
#   - exact match on the full name key (bracket text kept), so "G alpha (i)" never matches
#     "G alpha (q)"; only when nothing matches, exact match on the short key (bracket text dropped,
#     match_type "exact_without_brackets"); otherwise the most similar short key (Jaro-Winkler),
#     whose confidence is high / medium / low by FUZZY_*_CUTOFF (low matches are discarded in 3.2);
#   - within one IPA class, a match on a category heading above the category level is ignored when
#     the pathway is also listed at or below that level.
category_level_number <- setNames(as.integer(sub("^L([0-9]+)_name$", "\\1", DB_SETTINGS$category_level)),
                                  DB_SETTINGS$database_norm)
if (max_level < max(category_level_number)) {
  stop("The category tree needs at least ", max(category_level_number), " levels.", call. = FALSE)
}
category_lookup <- category_tree %>% select(database, tree_id, category_name, level, key, full_key, starts_with("L"))

keep_usable_nodes <- function(nodes) {
  required <- unname(category_level_number[nodes$database])
  usable <- !is.na(required) & nodes$level >= required
  class_has_usable <- ave(usable, ifelse(is.na(nodes$database), "<unknown>", nodes$database), FUN = any)
  nodes[usable | !class_has_usable, , drop = FALSE]
}

match_one_pathway <- function(pathway_full_key, pathway_key) {
  similarity <- NA_real_
  confidence <- "high"
  hits <- category_lookup[category_lookup$full_key == pathway_full_key, ]
  match_type <- "exact"
  if (!nrow(hits)) {
    hits <- category_lookup[category_lookup$key == pathway_key, ]
    match_type <- "exact_without_brackets"
  }
  if (!nrow(hits)) {
    sims <- 1 - stringdist(pathway_key, category_lookup$key, method = "jw")
    similarity <- max(sims)
    hits <- category_lookup[category_lookup$key == category_lookup$key[which.max(sims)], ]
    match_type <- "fuzzy"
    confidence <- if (similarity >= FUZZY_HIGH_CUTOFF) "high" else if (similarity >= FUZZY_MEDIUM_CUTOFF) "medium" else "low"
  }
  keep_usable_nodes(hits) %>%
    arrange(database, level, tree_id) %>%
    transmute(pathway_full_key, database, matched_tree_id = tree_id, matched_category_name = category_name, level,
              match_type, fuzzy_similarity = similarity, confidence, matched_node_count = n(),
              across(starts_with("L") & !any_of("level")))
}

pathway_keys <- distinct(combined_ipa, pathway_full_key, .keep_all = TRUE)
match_result <- map2_dfr(pathway_keys$pathway_full_key, pathway_keys$pathway_key, match_one_pathway)

# One row per pathway x matched node.
level_cols <- c(paste0("L", seq_len(max_level), "_code"), paste0("L", seq_len(max_level), "_name"))
final_tbl <- combined_ipa %>%
  left_join(match_result, by = "pathway_full_key", relationship = "many-to-many") %>%
  select(group_name, source_sheet, source_file, database, pathway_name, matched_category_name,
         matched_tree_id, match_type, confidence, fuzzy_similarity, matched_node_count,
         all_of(level_cols), everything())
message("Pathway rows: ", nrow(combined_ipa), " | rows after assigning every matching category: ", nrow(final_tbl))


# 3.2 Analysis table
# Standardise the columns used downstream and attach each row's category (L2 or L3 name, by IPA
# class). Rows are removed when the name match is low-confidence, or when the matched node has no
# category at the level used ("Unclassified"); every later figure, table and score uses this table.
# First column whose name matches one of `options` (case-insensitive); NA when none does.
pick_col <- function(options, columns) {
  hit <- columns[match(tolower(options), tolower(columns))]
  hit[!is.na(hit)][1]
}
col_logp <- pick_col(c("-log(p-value)", "-log(p value)", "-log10(p-value)", "-log10(pvalue)", "logp", "-logp"), names(final_tbl))
col_z <- pick_col(c("z-score", "z score", "zscore", "z_score", "Activation z-score"), names(final_tbl))
col_molecules <- pick_col(c("Molecules", "Molecules in Pathway", "Genes", "Gene", "Proteins", "Protein", "Molecules/Genes"), names(final_tbl))
if (is.na(col_logp)) stop("No -log(p-value) column found in the IPA sheets.", call. = FALSE)

category_level_of <- setNames(DB_SETTINGS$category_level, DB_SETTINGS$database_norm)
df_before <- final_tbl %>%
  mutate(
    group_raw = as.character(group_name),
    group_norm = normalize_group(group_name),
    database_norm = as.character(database),
    pathway = clean_text(pathway_name),
    logp = to_logp(.data[[col_logp]]),
    zscore = if (!is.na(col_z)) to_numeric(.data[[col_z]], "IPA z-score") else NA_real_,
    Proteins = if (!is.na(col_molecules)) as.character(.data[[col_molecules]]) else NA_character_,
    L2_name = clean_text(L2_name),
    L3_name = clean_text(L3_name),
    Category = case_when(category_level_of[database_norm] == "L2_name" ~ L2_name,
                         category_level_of[database_norm] == "L3_name" ~ L3_name),
    confidence_norm = normalize_lower(confidence),
    match_type_norm = normalize_lower(match_type)
  )

# Why a row is left out of the analysis (NA = kept).
df_before <- df_before %>% mutate(removed_reason = case_when(
  confidence_norm %in% "low" ~ "low_confidence_match",
  database_norm %in% IPA_CLASSES & (is.na(Category) | Category == "") ~ "unclassified",
  TRUE ~ NA_character_))
df_after <- filter(df_before, is.na(removed_reason))
removed_low_n <- sum(df_before$removed_reason %in% "low_confidence_match")
removed_unclassified_n <- sum(df_before$removed_reason %in% "unclassified")
unclassified_pathways <- unique(df_before$pathway[df_before$removed_reason %in% "unclassified"])
message("Removed low-confidence name matches: ", removed_low_n)
message("Removed Unclassified assignments (no category at the level used): ", removed_unclassified_n,
        if (removed_unclassified_n) paste0(" | ", paste(unclassified_pathways, collapse = "; ")) else "")

# Rows used in figures: a supported IPA class, a comparison, a pathway name and a -log10(p).
df_plot_input <- df_after %>%
  filter(database_norm %in% IPA_CLASSES, !is.na(group_norm), group_norm != "",
         !is.na(pathway), pathway != "", !is.na(logp))
if (!nrow(df_plot_input)) stop("No valid pathway rows after filtering.", call. = FALSE)

# Comparisons in sheet order; plots show the sheet name (underscores as spaces).
group_lookup <- distinct(df_plot_input, group_norm, group_raw) %>%
  arrange(match(group_norm, normalize_group(clean_text(sheet_names))))
groups_all <- group_lookup$group_norm
group_labels_map <- setNames(pretty_group(group_lookup$group_raw), group_lookup$group_norm)
group_label <- function(g) unname(group_labels_map[as.character(g)])

# 3.3 Matching record (related_excel/ipa_category_align_output.xlsx)
#   all_matched     every IPA row x matched tree node, with the category used and, for rows left
#                   out of the analysis, the reason (removed_reason)
#   category_tree   the parsed hierarchy, to check how the DOCX was read
#   summary         row and pathway counts per IPA class, match type, confidence and status
ipa_value_cols <- setdiff(names(combined_ipa), c("group_name", "source_sheet", "source_file", "pathway_name",
                                                 "pathway_key", "pathway_full_key", "Ingenuity Canonical Pathways"))
write_excel(list(
  all_matched = df_before %>%
    select(comparison = group_name, database, pathway_name, matched_category_name, matched_tree_id, match_type,
           confidence, fuzzy_similarity, matched_node_count, Category, any_of(paste0("L", seq_len(max_level), "_name")),
           all_of(ipa_value_cols), removed_reason),
  category_tree = select(category_tree, tree_id, level, category_name, database, starts_with("L") & ends_with("_name")),
  summary = df_before %>%
    mutate(status = coalesce(removed_reason, "kept")) %>%
    group_by(database, match_type, confidence, status) %>%
    summarise(n_rows = n(), n_pathways = n_distinct(pathway),
              !!paste0("n_rows_p_lt_", P_TEXT) := sum(logp > LOGP_CUTOFF, na.rm = TRUE), .groups = "drop") %>%
    arrange(database, status, match_type, confidence)
), out_xlsx)

# 3.4 Significant pathways per IPA class
# One row per category x comparison x pathway with -log10(p) > LOGP_CUTOFF; if a pathway appears
# twice in the same cell, the row with the larger -log10(p) (then larger |z|) is kept.
# This table feeds every pathway-level and molecule-level result.
significant_pathways <- function(db_name) {
  df_plot_input %>%
    filter(database_norm == db_name, is.finite(logp), logp > LOGP_CUTOFF) %>%
    mutate(group_norm = factor(group_norm, levels = groups_all)) %>%
    arrange(desc(logp), desc(abs(coalesce(zscore, 0)))) %>%
    distinct(Category, group_norm, pathway, .keep_all = TRUE) %>%
    arrange(Category, group_norm, desc(logp), pathway)
}

# 4. Pathway-level figures -------------------------------------------------------

# 4.1 Colours
# Detail bars: z-score colour (red > 0, blue < 0, gray = 0, white = NA), scaled to the largest |z|.
make_z_color_fun <- function(z_values) {
  zmax <- suppressWarnings(max(abs(z_values), na.rm = TRUE))
  if (!is.finite(zmax) || zmax == 0) zmax <- 1
  red_cols <- grDevices::colorRampPalette(c("#FCEAEA", "#F6B5B5", "#EE7C7C", "#D73027"))(200)
  blue_cols <- grDevices::colorRampPalette(c("#EDF4FB", "#BDD7EE", "#73A9D8", "#2C7BB6"))(200)
  function(z) {
    if (is.na(z)) return("#FFFFFF")
    if (z == 0) return("#D9D9D9")
    idx <- max(1, min(200, round(abs(z) / zmax * 199) + 1))
    if (z > 0) red_cols[idx] else blue_cols[idx]
  }
}

# Category summaries: colour depth encodes the strength of each z-score direction.
rect_red    <- shade_palette(c("#F5E7E4", "#C97B70"))
rect_blue   <- shade_palette(c("#E7EBF3", "#647CAF"))
RECT_GRAY   <- "#BDBDBD"
count_green <- shade_palette(c("#B7CBB8", "#86AA8D", "#5F8A6B", "#335E43"), na_shade = 0.35)
circle_red  <- shade_palette(c("#FEE5E5", "#C40000"))
circle_blue <- shade_palette(c("#E3EEFF", "#0047B3"))
circle_gray <- shade_palette(c("#F0F0F0", "#7A7A7A"))

# Number of distinct molecules listed for a pathway.
count_pathway_molecules <- function(x) vapply(x, function(v) length(split_pathway_molecules(v)), integer(1))

# 4.2 Detail bar plots: one figure per category
# Rows are the union of the category's significant pathways across comparisons, so all comparison
# panels share the same rows. Bar length = -log10(p); bar colour = IPA z-score; the dashed line marks
# the pathway p cutoff. Rows are grouped by how many comparisons share a pathway (most shared first); within a
# group, pathways with the same presence pattern are kept together (Jaccard clustering of patterns)
# and sorted by their strongest -log10(p).
order_detail_pathways <- function(pathway, comparison, strength, groups) {
  groups <- unique(as.character(groups))
  keep <- !is.na(pathway) & nzchar(pathway) & as.character(comparison) %in% groups
  pathway <- as.character(pathway[keep])
  comparison <- as.character(comparison[keep])
  strength <- as.numeric(strength[keep])
  paths <- sort(unique(pathway), method = "radix")
  if (!length(paths)) return(character())

  presence <- matrix(0L, length(paths), length(groups), dimnames = list(paths, groups))
  presence[cbind(match(pathway, paths), match(comparison, groups))] <- 1L
  n_shared <- rowSums(presence)
  pattern <- apply(presence, 1L, paste0, collapse = "")
  peak <- vapply(paths, function(p) max(c(0, strength[pathway == p & is.finite(strength)])), numeric(1))

  ordered <- character()
  for (n in sort(unique(n_shared), decreasing = TRUE)) {
    ids <- which(n_shared == n)
    patterns <- sort(unique(pattern[ids]), method = "radix")
    if (length(patterns) > 1L) {
      pm <- presence[match(patterns, pattern), , drop = FALSE]
      patterns <- patterns[stats::hclust(stats::dist(pm, method = "binary"), method = "average")$order]
    }
    for (pat in patterns) {
      block <- ids[pattern[ids] == pat]
      ordered <- c(ordered, paths[block[order(-peak[block], paths[block], method = "radix")]])
    }
  }
  ordered
}

plot_bar_database <- function(db_name, category_level) {
  bar_dir <- pathway_detailed_dir(db_name)
  d_sig <- significant_pathways(db_name)
  if (!nrow(d_sig)) {
    warning("No p < ", P_TEXT, " pathways for detail bar plots: ", db_name, call. = FALSE)
    return(invisible(NULL))
  }
  color_fun <- make_z_color_fun(d_sig$zscore)
  d_sig <- mutate(d_sig, fill_color = vapply(zscore, color_fun, character(1)))
  categories <- sort(unique(d_sig$Category))

  make_one_bar <- function(cat1) {
    d0 <- filter(d_sig, Category == cat1)
    pathways <- order_detail_pathways(d0$pathway, d0$group_norm, d0$logp, groups_all)

    pdat <- expand_grid(group_norm = factor(groups_all, levels = groups_all), pathway = pathways) %>%
      left_join(select(d0, group_norm, pathway, logp, fill_color), by = c("group_norm", "pathway")) %>%
      mutate(present = is.finite(logp),
             x_plot = ifelse(present, logp, 1e-6),
             fill_color = ifelse(present, fill_color, "#FFFFFF"),
             pathway_f = factor(pathway, levels = rev(pathways)))

    # Figure size grows with the number of (wrapped) pathway labels and comparisons.
    y_width <- if (db_name == "Signaling") 38 else 42
    line_counts <- lengths(strsplit(wrap_once(levels(pdat$pathway_f), y_width), "\n", fixed = TRUE))
    n_path <- length(pathways)
    height_in <- max(14, min(7 + sum(line_counts) * 0.90 + n_path * 0.30, 150))
    width_in <- max(36, 12 + length(groups_all) * 8)
    bar_width <- if (n_path <= 2) 0.20 else if (n_path <= 5) 0.36 else 0.72
    xmax <- max(pdat$x_plot, na.rm = TRUE)

    p <- ggplot(pdat, aes(x = x_plot, y = pathway_f)) +
      geom_vline(xintercept = LOGP_CUTOFF, linetype = "dashed", linewidth = 0.8, colour = "grey45") +
      geom_col(aes(fill = fill_color), width = bar_width, colour = "grey35", linewidth = 0.7) +
      facet_grid(. ~ group_norm, drop = FALSE) +
      coord_cartesian(xlim = c(0, xmax * 1.08 + 0.6), clip = "off") +
      scale_fill_identity() +
      scale_y_discrete(labels = function(x) wrap_once(x, y_width)) +
      labs(title = paste0(ipa_class_label(db_name), " | ", cat1, " | p < ", P_TEXT), x = "-log10(p value)", y = NULL) +
      theme_bw(base_size = 16, base_family = PLOT_FONT_FAMILY) +
      theme(
        plot.title = bold_text(DETAIL_TEXT_SIZE_PT),
        axis.title.x = bold_text(DETAIL_TEXT_SIZE_PT),
        axis.text.x = bold_text(DETAIL_TEXT_SIZE_PT),
        axis.text.y = bold_text(DETAIL_TEXT_SIZE_PT, lineheight = 1.05),
        strip.text = bold_text(DETAIL_TEXT_SIZE_PT, lineheight = 1),
        strip.background = element_rect(fill = "grey95"),
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin = margin(t = 12, r = 12, b = 12, l = 160),
        legend.position = "none"
      )
    # Comparison names wrapped to fit their panel width.
    fitted <- fit_group_labels_to_facets(p, setNames(group_label(groups_all), groups_all),
                                         width_in, height_in, DETAIL_TEXT_SIZE_PT)
    p <- p + facet_grid(. ~ group_norm, drop = FALSE, labeller = labeller(group_norm = fitted))

    file_base <- file.path(bar_dir, paste0(db_name, "_", safe_filename(cat1), "_bar"))
    save_plot(p, file_base, width_in, height_in, text_size = DETAIL_TEXT_SIZE_PT)
    file_base
  }

  file_bases <- map_chr(categories, make_one_bar)
  combine_pdfs(paste0(file_bases, ".pdf"),
               file.path(bar_dir, paste0(file_prefix(db_name), "_pathway_detailed_all.pdf")))
  write_run_info(file.path(bar_dir, paste0(db_name, "_barplot_run_info.txt")), db_name, category_level,
                 c(paste0("n_rows_p_lt_", P_TEXT, ": ", nrow(d_sig)), paste0("n_categories: ", length(categories))))
}

# 4.3 Category summary data
# For each category x comparison cell: number of significant pathways; counts of pathways with
# z > 0, z < 0 and z = 0 or missing; mean positive and mean negative z; and the median pathway p-value.
# Empty cells are kept with zero counts so every comparison appears for every category.
category_summary <- function(db_name) {
  detail <- significant_pathways(db_name)
  if (!nrow(detail)) return(NULL)
  observed <- detail %>%
    mutate(group_norm = as.character(group_norm)) %>%
    group_by(database_norm, Category, group_norm) %>%
    summarise(
      pathway_count = n_distinct(pathway),
      pos_n = sum(zscore > 0, na.rm = TRUE),
      neg_n = sum(zscore < 0, na.rm = TRUE),
      neutral_n = sum(is.na(zscore) | zscore == 0),
      mean_z_pos = if (any(zscore > 0, na.rm = TRUE)) mean(zscore[which(zscore > 0)]) else NA_real_,
      mean_z_neg = if (any(zscore < 0, na.rm = TRUE)) mean(zscore[which(zscore < 0)]) else NA_real_,
      median_p = median(10^(-logp)),
      circle_logp = -log10(median_p),
      .groups = "drop"
    )
  summary_rgb <- expand_grid(database_norm = db_name, Category = sort(unique(detail$Category)), group_norm = groups_all) %>%
    left_join(observed, by = c("database_norm", "Category", "group_norm")) %>%
    mutate(group_norm = factor(group_norm, levels = groups_all),
           across(c(pathway_count, pos_n, neg_n, neutral_n), ~ coalesce(as.numeric(.x), 0)))
  list(detail = detail, summary_rgb = summary_rgb)
}

# Colour and size scales shared by all IPA classes, so the summary figures are comparable.
make_scale_info <- function(all_summary) {
  range_or <- function(x, lo, hi) {
    x <- x[is.finite(x)]
    if (length(x)) range(x) else c(lo, hi)
  }
  all_summary %>%
    group_by(database_norm) %>%
    summarise(
      count_min = range_or(pathway_count[pathway_count > 0], 0, 1)[1],
      count_max = range_or(pathway_count[pathway_count > 0], 0, 1)[2],
      circle_logp_min = range_or(circle_logp, LOGP_CUTOFF, LOGP_CUTOFF + 1)[1],
      circle_logp_max = range_or(circle_logp, LOGP_CUTOFF, LOGP_CUTOFF + 1)[2],
      pos_z_min = range_or(mean_z_pos, 0, 1)[1],
      pos_z_max = range_or(mean_z_pos, 0, 1)[2],
      neg_z_abs_min = range_or(abs(mean_z_neg), 0, 1)[1],
      neg_z_abs_max = range_or(abs(mean_z_neg), 0, 1)[2],
      .groups = "drop"
    ) %>%
    mutate(
      count_max = ifelse(count_max <= count_min, count_min + 1, count_max),
      circle_logp_max = ifelse(circle_logp_max <= circle_logp_min, circle_logp_min + 1, circle_logp_max),
      pos_z_max = ifelse(pos_z_max <= pos_z_min, pos_z_min + 1, pos_z_max),
      neg_z_abs_max = ifelse(neg_z_abs_max <= neg_z_abs_min, neg_z_abs_min + 1, neg_z_abs_max)
    )
}

# Category order (top to bottom). Metabolic: categories with any z > 0, then only z < 0, then only
# z = 0/NA. Other classes: the same, judged in the last comparison. Ties: present in more
# comparisons, then more pathways, then alphabetical.
category_order <- function(summary_df, db_name) {
  target <- tail(groups_all, 1)
  summary_df %>%
    mutate(is_target = as.character(group_norm) == target) %>%
    group_by(Category) %>%
    summarise(
      n_groups_present = sum(pathway_count > 0),
      total_count = sum(pathway_count),
      pos_all = sum(pos_n), neg_all = sum(neg_n), neutral_all = sum(neutral_n),
      pos_t = sum(pos_n[is_target]), neg_t = sum(neg_n[is_target]),
      neutral_t = sum(neutral_n[is_target]), count_t = sum(pathway_count[is_target]),
      .groups = "drop"
    ) %>%
    mutate(major_rank = if (db_name == "Metabolic") {
      case_when(pos_all > 0 ~ 1, neg_all > 0 ~ 2, neutral_all > 0 ~ 3, TRUE ~ 4)
    } else {
      case_when(pos_t > 0 ~ 1, neg_t > 0 ~ 2, count_t > 0 & neutral_t > 0 ~ 3, TRUE ~ 4)
    }) %>%
    arrange(major_rank, desc(n_groups_present), desc(total_count), Category) %>%
    pull(Category)
}

# Median -log10(p) of the significant pathways in each z-score direction, per cell.
direction_median_logp <- function(detail) {
  detail %>%
    mutate(group_norm = as.character(group_norm)) %>%
    group_by(database_norm, Category, group_norm) %>%
    summarise(
      median_logp_pos = if (any(zscore > 0, na.rm = TRUE)) median(logp[which(zscore > 0)]) else NA_real_,
      median_logp_neg = if (any(zscore < 0, na.rm = TRUE)) median(logp[which(zscore < 0)]) else NA_real_,
      median_logp_neutral = if (any(is.na(zscore) | zscore == 0)) median(logp[is.na(zscore) | zscore == 0]) else NA_real_,
      .groups = "drop"
    )
}

# 4.4 Summary legends
# Building blocks shared by the rectangle and circle summary legends.
legend_direction_key <- function(fills, shape, x_max) {
  ggplot(tibble(y = 3:1, label = c("Red = z > 0", "Blue = z < 0", "Gray = z = 0 or NA"), fill = fills), aes(0, y)) +
    geom_point(aes(fill = fill), shape = shape, size = 5, colour = "black", stroke = 0.35) +
    geom_text(aes(x = 0.22, label = label), hjust = 0) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(-0.08, x_max), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.45, 3.55), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void(base_size = 16, base_family = PLOT_FONT_FAMILY)
}

legend_shade_bars <- function(palettes, title, subtitle, end_labels) {
  shade <- seq(0, 1, length.out = 80)
  bars <- imap_dfr(palettes, function(pal, type) tibble(type = type, shade = shade, fill = pal(shade)))
  ggplot(bars, aes(factor(type, levels = names(palettes)), shade, fill = fill)) +
    geom_tile(width = 0.26, height = 1 / 80) +
    scale_fill_identity() +
    scale_y_continuous(breaks = c(0, 1), labels = end_labels, expand = c(0, 0)) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_void(base_size = 12, base_family = PLOT_FONT_FAMILY) +
    theme(
      plot.title = bold_text(hjust = 0.5, lineheight = 0.95, margin = margin(b = 2)),
      plot.subtitle = bold_text(hjust = 0.5, margin = margin(b = 8)),
      axis.text.x = bold_text(angle = 35, hjust = 1, vjust = 1),
      axis.text.y = bold_text(),
      plot.margin = margin(5, 8, 5, 8)
    )
}

legend_notes <- function(lines, x_max) {
  ggplot(tibble(y = rev(seq_along(lines)), label = lines), aes(0, y)) +
    geom_text(aes(label = label), hjust = 0) +
    scale_x_continuous(limits = c(0, x_max), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, length(lines) + 0.5), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void(base_size = 16, base_family = PLOT_FONT_FAMILY)
}

# 4.5 Rectangle summary
# One rectangle per category x comparison, split into blue / red / gray segments by the share of
# pathways with z < 0, z > 0 and z = 0 or NA; colour depth = mean |z| of that direction. The narrow
# bar beside it shows the pathway count (height) and -log10(median p) (green depth).
RECT_X_SPACING <- 3.10
RECT_WIDTH <- 2.36
RECT_HEIGHT <- 0.88

rectangle_geometry <- function(summary_df, categories, scale) {
  summary_df %>%
    mutate(
      Category = factor(Category, levels = rev(categories)),
      y_num = as.numeric(Category) * 0.98,
      x_num = (as.numeric(group_norm) - 1) * RECT_X_SPACING + 1,
      xmin = x_num - RECT_WIDTH / 2, xmax = x_num + RECT_WIDTH / 2,
      ymin = y_num - RECT_HEIGHT / 2, ymax = y_num + RECT_HEIGHT / 2,
      total_n = pos_n + neg_n + neutral_n,
      neg_w = ifelse(total_n > 0, RECT_WIDTH * neg_n / total_n, 0),
      pos_w = ifelse(total_n > 0, RECT_WIDTH * pos_n / total_n, 0),
      neu_w = ifelse(total_n > 0, RECT_WIDTH * neutral_n / total_n, 0),
      pos_shade = coalesce(rescale(mean_z_pos, from = c(scale$pos_z_min, scale$pos_z_max))^0.75, 0.35),
      neg_shade = coalesce(rescale(abs(mean_z_neg), from = c(scale$neg_z_abs_min, scale$neg_z_abs_max))^0.75, 0.35),
      bar_height = ifelse(pathway_count > 0, rescale(pathway_count, to = c(0, RECT_HEIGHT), from = c(0, scale$count_max)), 0),
      bar_fill = ifelse(pathway_count > 0, count_green(rescale(circle_logp, from = c(scale$circle_logp_min, scale$circle_logp_max))), "#FFFFFF"),
      track_xmin = xmax + 0.13, track_xmax = track_xmin + 0.24
    )
}

# Direction segments: blue (z < 0), red (z > 0), gray (z = 0 or NA), left to right.
rectangle_segments <- function(geo) {
  d <- filter(geo, pathway_count > 0)
  bind_rows(
    tibble(n = d$neg_n, xmin = d$xmin, xmax = d$xmin + d$neg_w, fill_col = rect_blue(d$neg_shade)),
    tibble(n = d$pos_n, xmin = d$xmin + d$neg_w, xmax = d$xmin + d$neg_w + d$pos_w, fill_col = rect_red(d$pos_shade)),
    tibble(n = d$neutral_n, xmin = d$xmin + d$neg_w + d$pos_w, xmax = d$xmin + d$neg_w + d$pos_w + d$neu_w, fill_col = RECT_GRAY)
  ) %>%
    mutate(ymin = rep(d$ymin, 3), ymax = rep(d$ymax, 3)) %>%
    filter(n > 0, xmax > xmin)
}

rectangle_legend <- function(db_name) {
  count_demo <- tibble(x = c(0.25, 0.85, 1.45), height = c(0.30, 0.65, 1.00),
                       fill = count_green(c(0, 0.5, 1)), label = c("fewer", "", "more"))
  p_count <- ggplot(count_demo) +
    geom_rect(aes(xmin = x - 0.07, xmax = x + 0.07, ymin = 0.45, ymax = 1.45), fill = "#F7F7F7", colour = "#4F4F4F", linewidth = 0.35) +
    geom_rect(aes(xmin = x - 0.055, xmax = x + 0.055, ymin = 0.45, ymax = 0.45 + height, fill = fill), colour = NA) +
    geom_text(aes(x = x, y = 0.25, label = label)) +
    annotate("text", x = 0.85, y = 1.68, label = "Bar height = pathway count\nBar color = -log10(median p)") +
    scale_fill_identity() +
    xlim(0, 1.7) + ylim(0.10, 1.85) +
    theme_void(base_size = 16, base_family = PLOT_FONT_FAMILY)
  legend_direction_key(c("#C97B70", "#647CAF", RECT_GRAY), shape = 22, x_max = 1.65) /
    legend_shade_bars(list(`z > 0` = rect_red, `z < 0` = rect_blue, `z = 0 / NA` = function(x) rep(RECT_GRAY, length(x))),
                      paste0(ipa_class_label(db_name), "\nMean z-score intensity"),
                      "Red: mean z > 0 | Blue: |mean z < 0|", c("Lower", "Higher")) /
    p_count /
    legend_notes(c("Segment width = share of pathways", "Color depth = mean |z|", "Gray = fixed color"), x_max = 2.9) +
    plot_layout(heights = c(0.90, 1.45, 1.10, 1.05))
}

plot_rectangle_summary <- function(db_name, category_level, prep, scale) {
  out_dir <- pathway_summary_dir(db_name)
  categories <- category_order(prep$summary_rgb, db_name)
  geo <- rectangle_geometry(prep$summary_rgb, categories, scale)
  segments <- rectangle_segments(geo)

  p_main <- ggplot(geo) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "#F2F2F2", colour = NA) +
    geom_rect(data = segments, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill_col), colour = NA) +
    geom_rect(aes(xmin = track_xmin, xmax = track_xmax, ymin = ymin, ymax = ymax), fill = "#F7F7F7", colour = "#4F4F4F", linewidth = 0.35) +
    geom_rect(data = filter(geo, bar_height > 0),
              aes(xmin = track_xmin + 0.025, xmax = track_xmax - 0.025, ymin = ymin, ymax = ymin + bar_height, fill = bar_fill), colour = NA) +
    scale_fill_identity() +
    scale_x_continuous(breaks = (seq_along(groups_all) - 1) * RECT_X_SPACING + 1, labels = group_label(groups_all),
                       limits = c(min(geo$xmin) - 0.12, max(geo$track_xmax) + 0.12), expand = expansion(0)) +
    scale_y_continuous(breaks = sort(unique(geo$y_num)), labels = levels(geo$Category), expand = expansion(mult = 0.01)) +
    coord_fixed(ratio = 1, clip = "off") +
    labs(title = paste0(ipa_class_label(db_name), " pathway categories"), x = NULL, y = NULL) +
    theme_classic(base_size = 16, base_family = PLOT_FONT_FAMILY) +
    theme(plot.title = bold_text(hjust = 0.5), axis.text.x = bold_text(angle = 45, hjust = 1), axis.text.y = bold_text(),
          axis.title = element_blank(), axis.line = element_blank(), panel.grid = element_blank(),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background = element_rect(fill = "white", colour = NA),
          legend.position = "none", plot.margin = margin(6, 12, 6, 6))

  n_cat <- length(categories)
  # The main panel has a fixed aspect ratio (coord_fixed), so its width follows from the height and the
  # data ranges. Sizing the figure from the number of comparisons alone left a wide blank gap between the
  # panel and the legend; the main / legend widths below match the space the panel actually uses.
  fig_height <- max(9.5, min(0.42 * n_cat + 4.5, 42))
  x_range <- (max(geo$track_xmax) + 0.12) - (min(geo$xmin) - 0.12)
  y_range <- diff(range(c(geo$ymin, geo$ymax))) * 1.02
  label_width <- 0.13 * max(nchar(as.character(categories)), 10L) + 0.6  # category names, inches
  panel_height <- fig_height - 3.6                                        # title and rotated x labels
  main_width <- panel_height * x_range / y_range + label_width
  legend_width <- 6.2
  save_plot(p_main + rectangle_legend(db_name) + plot_layout(widths = c(main_width, legend_width)),
            file.path(out_dir, paste0(db_name, "_category_summary_plot")),
            width = max(14, min(main_width + legend_width, 40)),
            height = fig_height)

  write_run_info(file.path(out_dir, paste0(db_name, "_category_summary_run_info.txt")), db_name, category_level, c(
    "rectangle segments: share of pathways with z < 0 (blue), z > 0 (red), z = 0 or NA (gray)",
    "segment color depth: mean z of that direction",
    "side bar: height = pathway count; color = -log10(median p)",
    paste0("n_rows_p_lt_", P_TEXT, ": ", nrow(prep$detail)),
    paste0("n_categories: ", n_cat)))
}

# 4.6 Circle summary
# One pie per category x comparison: area grows with the pathway count, sectors show the share of
# pathways in each z direction, and colour depth shows the median -log10(p) of that direction.
# Empty cells are drawn as a small hollow dot.
circle_legend <- function(db_name, scale) {
  counts <- sort(unique(round(c(max(1, scale$count_min), max(1, (scale$count_min + scale$count_max) / 2), max(1, scale$count_max)))))
  count_df <- tibble(x = seq_along(counts), count = counts, radius = 0.16 + 0.38 * sqrt(counts / max(scale$count_max, 1)))
  p_count <- ggplot(count_df) +
    ggforce::geom_circle(aes(x0 = x, y0 = 0, r = radius), fill = "white", colour = "black", linewidth = 0.55) +
    geom_text(aes(x = x, y = -0.62, label = count)) +
    coord_fixed(xlim = c(0.35, max(count_df$x) + 0.65), ylim = c(-0.85, 0.62), clip = "off") +
    labs(title = "Pathway count") +
    theme_void(base_size = 16, base_family = PLOT_FONT_FAMILY) +
    theme(plot.title = bold_text(hjust = 0.5))
  legend_direction_key(c("#C40000", "#0047B3", "#7A7A7A"), shape = 21, x_max = 1.75) /
    p_count /
    legend_shade_bars(list(`z > 0` = circle_red, `z < 0` = circle_blue, `z = 0 / NA` = circle_gray),
                      paste0(ipa_class_label(db_name), "\nMedian pathway significance"), "median[-log10(p)]",
                      round(c(scale$logp_min, scale$logp_max), 2)) /
    legend_notes(c("Circle area = pathway count", "Pie sectors = direction ratio",
                   "Color intensity = median[-log10(p)]", "Tiny hollow dot = count 0"), x_max = 3.05) +
    plot_layout(heights = c(0.85, 0.80, 1.35, 1.00))
}

plot_circle_summary <- function(db_name, prep, scale) {
  medians <- direction_median_logp(prep$detail)
  logp_range <- range(unlist(medians[c("median_logp_pos", "median_logp_neg", "median_logp_neutral")]), na.rm = TRUE)
  scale$logp_min <- logp_range[1]
  scale$logp_max <- if (logp_range[2] > logp_range[1]) logp_range[2] else logp_range[1] + 1
  shade <- function(x) coalesce(rescale(x, from = c(scale$logp_min, scale$logp_max))^0.75, 0.35)

  categories <- category_order(prep$summary_rgb, db_name)
  cells <- prep$summary_rgb %>%
    mutate(group_norm = as.character(group_norm)) %>%
    left_join(medians, by = c("database_norm", "Category", "group_norm")) %>%
    mutate(
      Category = factor(Category, levels = rev(categories)),
      group_norm = factor(group_norm, levels = groups_all),
      x_num = (as.numeric(group_norm) - 1) * 1.22 + 1,
      y_num = as.numeric(Category) * 1.02,
      radius = ifelse(pathway_count > 0, 0.16 + 0.38 * sqrt(pathway_count / max(scale$count_max, 1)), 0.065)
    )

  # Pie sectors, drawn in the order z < 0, z > 0, z = 0/NA, starting at 12 o'clock.
  sectors <- cells %>%
    filter(pathway_count > 0) %>%
    mutate(cell = row_number()) %>%
    reframe(x0 = x_num, y0 = y_num, r = radius, n = c(neg_n, pos_n, neutral_n),
            fill_col = c(circle_blue(shade(median_logp_neg)), circle_red(shade(median_logp_pos)),
                         circle_gray(shade(median_logp_neutral))), .by = cell) %>%
    filter(n > 0) %>%
    group_by(cell) %>%
    mutate(end = cumsum(n) / sum(n) * 2 * pi, start = lag(end, default = 0)) %>%
    ungroup()

  p_main <- ggplot() +
    ggforce::geom_circle(data = filter(cells, pathway_count == 0), aes(x0 = x_num, y0 = y_num, r = radius),
                         fill = "white", colour = "grey45", linewidth = 0.45) +
    ggforce::geom_arc_bar(data = sectors, aes(x0 = x0, y0 = y0, r0 = 0, r = r, start = start, end = end, fill = fill_col), colour = NA) +
    ggforce::geom_circle(data = filter(cells, pathway_count > 0), aes(x0 = x_num, y0 = y_num, r = radius),
                         fill = NA, colour = alpha("black", 0.78), linewidth = 0.65) +
    scale_fill_identity() +
    scale_x_continuous(breaks = sort(unique(cells$x_num)), labels = group_label(groups_all),
                       limits = c(min(cells$x_num - cells$radius) - 0.18, max(cells$x_num + cells$radius) + 0.18), expand = expansion(0)) +
    scale_y_continuous(breaks = sort(unique(cells$y_num)), labels = levels(cells$Category),
                       limits = c(min(cells$y_num - cells$radius) - 0.12, max(cells$y_num + cells$radius) + 0.12), expand = expansion(0)) +
    coord_fixed(ratio = 1, clip = "off") +
    labs(title = paste0(ipa_class_label(db_name), " pathway categories"), x = NULL, y = NULL) +
    theme_classic(base_size = 16, base_family = PLOT_FONT_FAMILY) +
    theme(plot.title = bold_text(hjust = 0.5), axis.text.x = bold_text(angle = 45, hjust = 1, vjust = 1), axis.text.y = bold_text(),
          axis.title = element_blank(), axis.line = element_blank(), panel.grid = element_blank(),
          panel.background = element_rect(fill = "white", colour = NA),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
          plot.background = element_rect(fill = "white", colour = NA),
          legend.position = "none", plot.margin = margin(6, 12, 6, 6))

  save_plot(p_main + circle_legend(db_name, scale) + plot_layout(widths = c(5.8, 1.45)),
            file.path(pathway_summary_dir(db_name), paste0(db_name, "_category_summary_circle_vertical")),
            width = max(14.5, min(2.35 * length(groups_all) + 10, 24)),
            height = max(10.0, min(0.48 * length(categories) + 5.2, 44)))
}

# 4.7 Pathway-level Excel, one workbook per IPA class next to its figures
#   pathway_detailed_plot/<class>_detailed_category_plots/<class>_pathway_detailed_data.xlsx
#     every significant pathway (data of the detail bars); sheet ALL, then one sheet per category
#   pathway_summary_plot/<class>_category_summary_plot/<class>_category_summary_plot_data.xlsx
#     one row per category x comparison (data of the rectangle and circle summaries)
write_pathway_tables <- function(db_name, prep) {
  detail <- prep$detail %>%
    transmute(Category, Comparison = group_label(group_norm), Pathway = pathway,
              p_value = 10^(-logp), neg_log10_p = logp, z_score = zscore,
              z_direction = case_when(is.na(zscore) ~ "z = NA", zscore > 0 ~ "z > 0", zscore < 0 ~ "z < 0", TRUE ~ "z = 0"),
              Proteins, protein_count = count_pathway_molecules(Proteins))
  write_excel(sheets_by_category(detail),
              file.path(pathway_detailed_dir(db_name), paste0(db_name, "_pathway_detailed_data.xlsx")))

  summary <- prep$summary_rgb %>%
    mutate(group_norm = as.character(group_norm)) %>%
    left_join(direction_median_logp(prep$detail), by = c("database_norm", "Category", "group_norm")) %>%
    arrange(Category, match(group_norm, groups_all)) %>%
    transmute(Category, Comparison = group_label(group_norm), pathway_count,
              n_z_positive = pos_n, n_z_negative = neg_n, n_z_zero_or_NA = neutral_n,
              mean_positive_z = mean_z_pos, mean_negative_z = mean_z_neg,
              median_p_value = median_p, neg_log10_median_p = circle_logp,
              median_neg_log10_p_z_positive = median_logp_pos, median_neg_log10_p_z_negative = median_logp_neg,
              median_neg_log10_p_z_zero_or_NA = median_logp_neutral)
  write_excel(list(plot_data = summary),
              file.path(pathway_summary_dir(db_name), paste0(db_name, "_category_summary_plot_data.xlsx")))
}

# 4.8 Run the pathway-level figures for each IPA class
# Summary scales are computed over all classes before any summary figure is drawn.
category_summaries <- list()
for (i in seq_len(nrow(DB_SETTINGS))) {
  db_name <- DB_SETTINGS$database_norm[i]
  message("\nPathway detail bar plots: ", db_name)
  plot_bar_database(db_name, DB_SETTINGS$category_level[i])
  category_summaries[[db_name]] <- category_summary(db_name)
}
all_summary_rgb <- bind_rows(map(category_summaries, "summary_rgb"))
if (!nrow(all_summary_rgb)) stop("No p < ", P_TEXT, " pathways in any IPA class after filtering.", call. = FALSE)
summary_scales <- make_scale_info(all_summary_rgb)

for (i in seq_len(nrow(DB_SETTINGS))) {
  db_name <- DB_SETTINGS$database_norm[i]
  if (is.null(category_summaries[[db_name]])) next
  message("\nCategory summary plots: ", db_name)
  scale <- as.list(filter(summary_scales, database_norm == db_name))
  plot_rectangle_summary(db_name, DB_SETTINGS$category_level[i], category_summaries[[db_name]], scale)
  plot_circle_summary(db_name, category_summaries[[db_name]], scale)
  write_pathway_tables(db_name, category_summaries[[db_name]])
}

# 5. Molecule-level figures ------------------------------------------------------
# Moves from pathways to the molecules inside them: which molecules the significant pathways of a
# category share, and what the measured evidence (fold change, p-value, abundance) of each molecule is.

# 5.1 Molecule evidence tables (built once)
# Differential results in long form: one row per molecule ID x comparison with its log2FC and p-value.
# Column names must name the same comparisons as the IPA sheets. When an ID occurs on several rows,
# the row with both values present is preferred, then the smaller p, then the larger |log2FC|;
# log2FC and p always come from the same row.
build_differential_long <- function(ms_info) {
  empty <- tibble(Protein = character(), Comparison = character(), log2FC = double(), raw_p_value = double(),
                  effect_source_column = character(), p_source_column = character())
  if (is.null(ms_info)) return(empty)
  dat <- ms_info$data
  ids <- normalize_id(dat$ID)
  std <- standardize_differential_headers(names(dat))
  fc_cols <- names(dat)[grepl("^log2FC_", std, ignore.case = TRUE)]
  p_cols <- names(dat)[grepl("^p_value_", std, ignore.case = TRUE)]
  fc_groups <- normalize_group(sub("^log2FC_", "", std[names(dat) %in% fc_cols], ignore.case = TRUE))
  p_groups <- normalize_group(sub("^p_value_", "", std[names(dat) %in% p_cols], ignore.case = TRUE))
  if (anyDuplicated(fc_groups) || anyDuplicated(p_groups) || !setequal(fc_groups, p_groups)) {
    stop("Each comparison needs exactly one log2FC column and one p_value column in the differential sheet.", call. = FALSE)
  }
  if (any(!fc_groups %in% groups_all)) {
    stop("Differential comparison headers do not match pathway sheet names: ",
         paste(setdiff(fc_groups, groups_all), collapse = ", "), call. = FALSE)
  }
  map_dfr(seq_along(fc_cols), function(i) {
    p_col <- p_cols[match(fc_groups[i], p_groups)]
    tibble(Protein = ids, Comparison = fc_groups[i],
           log2FC = to_numeric(dat[[fc_cols[i]]], fc_cols[i]),
           raw_p_value = to_p_value(dat[[p_col]], p_col),
           effect_source_column = fc_cols[i], p_source_column = p_col)
  }) %>%
    filter(!is.na(Protein)) %>%
    arrange(desc(is.finite(log2FC) & is.finite(raw_p_value)), raw_p_value, desc(abs(log2FC))) %>%
    distinct(Protein, Comparison, .keep_all = TRUE)
}

# Abundance in long form for the given IDs: one row per ID x sample (NA when not measured).
abundance_long_for <- function(ids) {
  if (is.null(abundance_info)) {
    return(tibble(Protein = character(), abundance_group = character(), abundance_group_norm = character(),
                  sample_column = character(), Abundance = double()))
  }
  measured <- abundance_info$data %>%
    mutate(Protein = normalize_id(ID)) %>%
    filter(Protein %in% ids) %>%
    select(Protein, all_of(abundance_info$abundance_cols)) %>%
    pivot_longer(-Protein, names_to = "sample_column", values_to = "Abundance")
  tidyr::crossing(Protein = unique(ids), abundance_info$sample_map) %>%
    left_join(measured, by = c("Protein", "sample_column")) %>%
    transmute(Protein, abundance_group, abundance_group_norm = normalize_group(abundance_group), sample_column, Abundance)
}

# Abundance rank of every measured ID (not only pathway molecules): IDs are ranked by their median
# abundance across all samples, highest first; IDs without any value are not ranked.
global_abundance_rank_table <- abundance_long_for(unique(na.omit(normalize_id(abundance_info$data$ID)))) %>%
  filter(is.finite(Abundance)) %>%
  group_by(Protein) %>%
  summarise(median_abundance = median(Abundance), .groups = "drop") %>%
  mutate(all_abundance_rank = min_rank(desc(median_abundance)), all_protein_total = n()) %>%
  arrange(all_abundance_rank, Protein)

differential_long <- build_differential_long(ms_statistics_info)

# 5.2 Pathway-molecule links
# Each significant pathway is split into its listed molecules, which are mapped to IDs (2.5).
# Result: one row per category x comparison x pathway x molecule.
pathway_molecule_links <- function(db_name) {
  sig <- significant_pathways(db_name)
  if (!nrow(sig)) return(NULL)
  sig <- sig %>% transmute(database = database_norm, Category, Group = as.character(group_norm), Pathway = pathway,
                           pathway_p_value = 10^(-logp), pathway_neg_log10_p = logp, pathway_z_score = zscore, Proteins)
  links <- sig %>%
    mutate(Protein = map(Proteins, split_pathway_molecules)) %>%
    select(-Proteins) %>%
    unnest_longer(Protein) %>%
    mutate(Protein = resolve_molecule_ids(Protein)) %>%
    filter(!is.na(Protein)) %>%
    distinct(database, Category, Group, Pathway, Protein, .keep_all = TRUE) %>%
    arrange(Category, Group, Pathway, Protein)
  if (!nrow(links)) {
    warning("Significant pathways have no parsable molecules: ", db_name, call. = FALSE)
    return(NULL)
  }
  list(links = links, pathways = select(sig, -Proteins))
}

molecule_links <- compact(set_names(map(IPA_CLASSES, pathway_molecule_links), IPA_CLASSES))

# 5.3 Category molecule summary
# Per category x comparison: significant pathways, distinct molecules, and pathway-molecule links.
# Redundancy = 1 - distinct molecules / links: how much the pathways of a cell reuse the same
# molecules (a description of overlap, not of importance).
category_molecule_summary <- function(res, db_name) {
  pathway_counts <- count(res$pathways, database, Category, Group, name = "pathway_count")
  molecule_stats <- res$links %>%
    group_by(database, Category, Group) %>%
    summarise(unique_protein_count = n_distinct(Protein), total_protein_count = n(),
              protein_redundancy_ratio = 1 - unique_protein_count / total_protein_count,
              unique_protein = paste(sort(unique(Protein)), collapse = "; "), .groups = "drop")
  observed <- pathway_counts %>%
    left_join(molecule_stats, by = c("database", "Category", "Group")) %>%
    mutate(across(c(unique_protein_count, total_protein_count), ~ coalesce(.x, 0L)),
           protein_redundancy_ratio = coalesce(protein_redundancy_ratio, 0),
           unique_protein = coalesce(unique_protein, "")) %>%
    arrange(Category, Group)
  categories <- sort(unique(observed$Category))
  expand_grid(Category = categories, Group = groups_all) %>%
    left_join(select(observed, -database), by = c("Category", "Group")) %>%
    mutate(database = db_name,
           across(c(pathway_count, unique_protein_count, total_protein_count), ~ coalesce(.x, 0L)),
           protein_redundancy_ratio = coalesce(protein_redundancy_ratio, 0),
           unique_protein = coalesce(unique_protein, ""))
}

# Heatmap: tile colour = redundancy; number = distinct molecules; bar = pathway count (shared scale).
# White vertical lines separate comparison blocks whose names differ only by the time point ("1day").
plot_category_molecule_summary <- function(db_name, summary, bar_max) {
  categories <- rev(sort(unique(summary$Category)))
  labels <- group_label(groups_all)
  n_groups <- length(groups_all)
  d <- summary %>% mutate(
    X = match(Group, groups_all), Y = match(Category, categories),
    Redundancy_Fill = if_else(pathway_count > 0, protein_redundancy_ratio, NA_real_),
    Text_Color = if_else(protein_redundancy_ratio >= 0.60, "white", "#52343A"),
    Bar_Start = X - 0.36, Bar_End = X - 0.36 + 0.72 * pathway_count / bar_max)
  observed <- filter(d, pathway_count > 0)
  block <- sub("(?i)\\s+[0-9]+\\s*days?\\b.*$", "", labels, perl = TRUE)
  boundaries <- which(block[-1] != block[-n_groups]) + 0.5

  ggplot(d, aes(X, Y)) +
    geom_tile(aes(fill = Redundancy_Fill), width = 0.96, height = 0.94, colour = "white", linewidth = 0.45) +
    geom_segment(data = observed, aes(x = Bar_Start, xend = X + 0.36, y = Y - 0.25, yend = Y - 0.25, colour = Text_Color),
                 linewidth = 1.5, alpha = 0.18) +
    geom_segment(data = observed, aes(x = Bar_Start, xend = Bar_End, y = Y - 0.25, yend = Y - 0.25, colour = Text_Color,
                                      alpha = "pathways"), linewidth = 1.5) +
    geom_text(data = observed, aes(y = Y + 0.13, label = unique_protein_count, colour = Text_Color)) +
    geom_vline(xintercept = boundaries, colour = "white", linewidth = 2) +
    scale_colour_identity() +
    scale_alpha_manual(name = "Significant pathway count", values = c(pathways = 1), breaks = "pathways",
                       labels = paste0("0 - ", bar_max),
                       guide = guide_legend(order = 1, direction = "horizontal", title.position = "top", nrow = 1,
                                            override.aes = list(colour = "#80565D", linewidth = 1.5),
                                            keywidth = grid::unit(22, "mm"))) +
    scale_fill_gradientn(colours = c("#F5EAEB", "#DCC2C6", "#BC9099", "#91616C", "#653F49"), limits = c(0, 1),
                         oob = squish, na.value = "#F1F1F2", name = "Protein redundancy ratio",
                         breaks = c(0, 0.25, 0.5, 0.75, 1), labels = percent_format(accuracy = 1),
                         guide = guide_colorbar(raster = FALSE, order = 2, direction = "horizontal", title.position = "top",
                                                barwidth = grid::unit(65, "mm"), barheight = grid::unit(4, "mm"))) +
    scale_x_continuous(limits = c(0.5, n_groups + 0.5), breaks = seq_len(n_groups), labels = labels, expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(categories), labels = str_wrap(categories, 36),
                       limits = c(0.5, length(categories) + 0.5), expand = c(0, 0)) +
    labs(title = paste0(ipa_class_label(db_name), " CATEGORY-LEVEL PROTEIN SUMMARY"), x = NULL, y = NULL) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_family = PLOT_FONT_FAMILY) +
    theme(panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(),
          axis.text.x = bold_text(angle = 45, hjust = 1, vjust = 1), axis.text.y = bold_text(),
          plot.title = bold_text(hjust = 0.5), legend.title = bold_text(), legend.text = bold_text(),
          legend.position = "bottom", legend.box = "horizontal", legend.direction = "horizontal",
          legend.box.just = "center", legend.spacing.x = grid::unit(18, "pt"),
          legend.margin = margin(10, 18, 10, 18), plot.margin = margin(12, 20, 24, 60))
}

molecule_summaries <- imap(molecule_links, category_molecule_summary)
if (length(molecule_summaries)) {
  bar_max <- max(1, map_dbl(molecule_summaries, ~ max(.x$pathway_count)))
  for (db_name in names(molecule_summaries)) {
    message("Category molecule summary: ", db_name)
    summary <- molecule_summaries[[db_name]]
    base <- file.path(molecule_summary_dir(db_name), paste0(db_name, "_category_group_molecule_summary_plot"))
    save_plot(plot_category_molecule_summary(db_name, summary, bar_max), base,
              width = max(11, 0.90 * length(groups_all) + 6), height = max(6, 0.46 * n_distinct(summary$Category) + 3.8))
    write_excel(list(plot_data = summary %>%
                       arrange(Category, match(Group, groups_all)) %>%
                       transmute(Category, Comparison = group_label(Group), pathway_count, unique_protein_count,
                                 total_protein_count, protein_redundancy_ratio, unique_protein)),
                paste0(base, "_data.xlsx"))
  }
} else {
  warning("No category molecule summary data were available.", call. = FALSE)
}

# 5.4 Molecule detail figures (one set per category)
# Three panels per molecule of the category:
#   left   pathway coverage: share of the category's significant pathways (with listed molecules)
#          in each comparison that contain the molecule; bar colour = log2FC, stars = raw p-value
#   middle abundance of every sample by sample group, with group means
#   right  position of the molecule on the abundance-rank curve of all measured IDs
# Large categories are split into pages of PROTEINS_PER_PAGE molecules; coverage denominators and
# the log2FC colour scale are computed for the whole category, so pages are comparable.
p_stars <- function(p) case_when(is.na(p) ~ "NA", p < 1e-4 ~ "****", p < 1e-3 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "")

category_molecule_data <- function(links, category_name) {
  link_detail <- links %>% filter(Category == category_name) %>% distinct(Protein, Comparison = Group, Pathway)
  coverage <- link_detail %>%
    group_by(Comparison) %>% mutate(total_category_pathways = n_distinct(Pathway)) %>%
    group_by(Protein, Comparison, total_category_pathways) %>%
    summarise(pathways_recovered = n_distinct(Pathway), .groups = "drop") %>%
    mutate(pathway_recovery = pathways_recovered / total_category_pathways) %>%
    left_join(differential_long, by = c("Protein", "Comparison")) %>%
    mutate(p_significance = p_stars(raw_p_value), protein_present = TRUE)
  proteins <- sort(unique(link_detail$Protein))
  bubble <- expand_grid(Protein = proteins, Comparison = groups_all) %>%
    left_join(coverage, by = c("Protein", "Comparison")) %>%
    mutate(protein_present = coalesce(protein_present, FALSE))
  fc <- abs(bubble$log2FC[is.finite(bubble$log2FC)])
  list(category = category_name, proteins = proteins, bubble = bubble,
       fc_limit = if (length(fc) && max(fc) > 0) max(fc) else 1,
       abundance = abundance_long_for(proteins))
}

plot_molecule_page <- function(db_name, data, proteins, page_label = NULL) {
  n <- length(proteins)
  fc_limit <- data$fc_limit
  detail_theme <- theme(plot.title = bold_text(DETAIL_TEXT_SIZE_PT), axis.text.y = bold_text(DETAIL_TEXT_SIZE_PT))

  # Left: pathway coverage and fold change.
  bubble <- data$bubble %>%
    filter(Protein %in% proteins) %>%
    mutate(x = match(Comparison, groups_all), y = match(Protein, rev(proteins)),
           bar_xmin = x - 0.43, bar_xmax = bar_xmin + ifelse(protein_present, 0.76 * coalesce(pathway_recovery, 0), 0))
  present <- filter(bubble, protein_present)
  p_cov <- ggplot(present) +
    geom_rect(aes(xmin = bar_xmin, xmax = bar_xmax, ymin = y - 0.28, ymax = y + 0.28, fill = log2FC),
              colour = "#777777", linewidth = 0.25, alpha = 0.97) +
    geom_text(data = filter(present, p_significance != ""), aes(x = bar_xmax + 0.015, y = y, label = p_significance),
              hjust = 0, vjust = 0.5, size = geom_size(DETAIL_TEXT_SIZE_PT)) +
    scale_x_continuous(breaks = seq_along(groups_all), labels = group_label(groups_all),
                       limits = c(0.5, length(groups_all) + 0.62), expand = expansion(0)) +
    scale_y_continuous(breaks = seq_len(n), labels = display_name(rev(proteins)), limits = c(0.5, n + 0.5), expand = expansion(0)) +
    scale_fill_gradient2(low = "#356AA0", mid = "white", high = "#C94343", midpoint = 0, limits = c(-fc_limit, fc_limit),
                         oob = squish, na.value = "#BDBDBD", guide = guide_colorbar(raster = FALSE)) +
    labs(title = "Protein pathway recovery and fold change", x = NULL, y = NULL) +
    theme_bw(base_size = 16, base_family = PLOT_FONT_FAMILY) + detail_theme +
    theme(panel.grid = element_blank(), panel.border = element_rect(colour = "#555555", linewidth = 0.5),
          axis.text.x = bold_text(DETAIL_TEXT_SIZE_PT, angle = 25, hjust = 1), legend.position = "none")

  # Middle: sample abundance by group.
  group_levels <- unique(abundance_info$sample_map$abundance_group)
  abundance <- data$abundance %>%
    filter(Protein %in% proteins) %>%
    mutate(Protein = factor(Protein, levels = proteins), abundance_group = factor(abundance_group, levels = group_levels))
  points <- filter(abundance, is.finite(Abundance))
  three_breaks <- function(limits) {
    limits <- limits[is.finite(limits)]
    if (!length(limits)) return(numeric())
    if (diff(range(limits)) == 0) return(limits[1])
    min(limits) + diff(range(limits)) * c(0.25, 0.50, 0.75)
  }
  three_labels <- function(x) format(signif(x, 3), trim = TRUE)
  p_abund <- ggplot(abundance, aes(abundance_group, Abundance)) +
    geom_point(data = points, aes(colour = abundance_group), position = position_jitter(width = 0.12, height = 0, seed = 1),
               size = 1.25, alpha = 0.82, show.legend = FALSE) +
    geom_crossbar(data = points %>% group_by(Protein, abundance_group) %>% summarise(m = mean(Abundance), .groups = "drop"),
                  aes(x = abundance_group, y = m, ymin = m, ymax = m), inherit.aes = FALSE,
                  width = 0.55, linewidth = 0.45, colour = "black") +
    facet_grid(rows = vars(Protein), scales = "free_y", switch = "y", labeller = labeller(Protein = display_name)) +
    scale_y_continuous(breaks = three_breaks, labels = three_labels, minor_breaks = NULL) +
    scale_colour_manual(values = setNames(grDevices::hcl.colors(length(group_levels), palette = "Dark 3"), group_levels), drop = FALSE) +
    labs(title = "Raw abundance across all original groups", x = NULL, y = "Abundance") +
    theme_bw(base_size = 14.4, base_family = PLOT_FONT_FAMILY) + detail_theme +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(), panel.spacing = grid::unit(0.10, "lines"),
          strip.text.y = element_blank(), strip.background.y = element_blank(),
          axis.text.x = bold_text(DETAIL_TEXT_SIZE_PT, angle = 35, hjust = 1), axis.title.y = bold_text(DETAIL_TEXT_SIZE_PT))

  # Right: abundance rank among all measured IDs (log10 for linear intensities).
  use_log <- identical(abundance_info$abundance_scale_type, "linear") && all(global_abundance_rank_table$median_abundance > 0)
  curve <- global_abundance_rank_table %>%
    transmute(rank_fraction = all_abundance_rank / pmax(all_protein_total, 1),
              y = if (use_log) log10(median_abundance) else median_abundance)
  highlights <- global_abundance_rank_table %>%
    filter(Protein %in% proteins) %>%
    transmute(facet_protein = factor(Protein, levels = proteins),
              rank_fraction = all_abundance_rank / pmax(all_protein_total, 1),
              y = if (use_log) log10(median_abundance) else median_abundance,
              label = paste0("All ", all_abundance_rank, "/", all_protein_total))
  p_rank <- ggplot(tidyr::crossing(facet_protein = factor(proteins, levels = proteins), curve), aes(rank_fraction, y)) +
    geom_line(colour = "#6F8FAF", linewidth = 0.50, alpha = 0.95) +
    geom_point(data = highlights, colour = "#E07A5F", size = 1.7) +
    geom_text(data = highlights, aes(x = 1.02, y = Inf, label = label), hjust = 1, vjust = 1.15, size = geom_size(DETAIL_TEXT_SIZE_PT)) +
    facet_grid(rows = vars(facet_protein), scales = "free_y", labeller = labeller(facet_protein = display_name)) +
    scale_y_continuous(breaks = three_breaks, labels = three_labels, minor_breaks = NULL) +
    scale_x_continuous(limits = c(0, 1.03), breaks = c(0, 0.5, 1), labels = c("Top", "50%", "Bottom"), expand = expansion(0)) +
    labs(title = "Median abundance rank", x = NULL,
         y = if (use_log) "log10 median abundance" else if (identical(abundance_info$abundance_scale_type, "log")) "Median abundance (log input)" else "Median abundance") +
    theme_bw(base_size = 13.6, base_family = PLOT_FONT_FAMILY) + detail_theme +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#EBEBEB", linewidth = 0.25),
          panel.spacing = grid::unit(0.10, "lines"), strip.text.y = element_blank(), strip.background.y = element_blank(),
          axis.title = bold_text(DETAIL_TEXT_SIZE_PT), axis.text = bold_text(DETAIL_TEXT_SIZE_PT), legend.position = "none")

  # Footer legend: coverage length, log2FC colour and p-value stars.
  fc_key <- tibble(x = seq(0.455, 0.565, length.out = 256), fc = seq(-fc_limit, fc_limit, length.out = 256))
  text_size <- geom_size(DETAIL_TEXT_SIZE_PT)
  footer <- ggplot() +
    geom_rect(data = tibble(xmin = c(0.14, 0.17, 0.21), coverage = c(0.25, 0.5, 1)),
              aes(xmin = xmin, xmax = xmin + 0.025 * coverage, ymin = 0.40, ymax = 0.68), fill = "#A0A0A0") +
    annotate("text", x = 0.25, y = 0.54, hjust = 0, lineheight = 1.1, size = text_size,
             label = "Length = pathway coverage\nk / N significant pathways") +
    geom_tile(data = fc_key, aes(x = x, y = 0.54, fill = fc), width = 0.110 / 255 * 1.02, height = 0.24) +
    scale_fill_gradient2(low = "#356AA0", mid = "white", high = "#C94343", midpoint = 0, limits = c(-fc_limit, fc_limit), guide = "none") +
    annotate("text", x = 0.45, y = 0.54, label = "log2FC", hjust = 1, size = text_size) +
    annotate("text", x = c(0.455, 0.510, 0.565), y = 0.28, size = text_size,
             label = format(signif(c(-fc_limit, 0, fc_limit), 2), trim = TRUE)) +
    annotate("text", x = 0.65, y = 0.54, hjust = 0, size = text_size,
             label = "* p < 0.05; ** p < 0.01; *** p < 0.001; **** p < 0.0001") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void(base_size = 14, base_family = PLOT_FONT_FAMILY) +
    theme(legend.position = "none", plot.margin = margin(0, 14, 0, 14))

  p_cov + p_abund + p_rank + footer +
    plot_layout(design = "ABC\nDDD", widths = c(2.0, 2.25, 1.60), heights = c(max(8, 1.7 * n + 2), 3.2), guides = "keep") +
    plot_annotation(title = paste0(ipa_class_label(db_name), " — ", data$category, if (!is.null(page_label)) paste0(" | ", page_label) else ""),
                    theme = theme(plot.title = bold_text(DETAIL_TEXT_SIZE_PT)))
}

# Supporting table of one category: per molecule x comparison where the molecule is in a significant
# pathway of the category (pages together). Sample abundance is written once per class (see below).
category_molecule_table <- function(data) {
  data$bubble %>%
    filter(protein_present) %>%
    transmute(Category = data$category, Protein, Name = display_name(Protein), Comparison = group_label(Comparison),
              pathways_recovered, total_category_pathways, pathway_recovery, log2FC, raw_p_value, p_significance)
}

if (is.null(abundance_info) || !nrow(global_abundance_rank_table)) {
  warning("Molecule detail figures skipped: no valid abundance measurements.", call. = FALSE)
} else {
  for (db_name in names(molecule_links)) {
    out_dir <- molecule_detailed_dir(db_name)
    all_pdfs <- character()
    tables <- list()
    for (category_name in sort(unique(molecule_links[[db_name]]$links$Category))) {
      message("Molecule detail figures: ", db_name, " | ", category_name)
      data <- category_molecule_data(molecule_links[[db_name]]$links, category_name)
      pages <- split(data$proteins, ceiling(seq_along(data$proteins) / PROTEINS_PER_PAGE))
      base <- file.path(out_dir, paste0(db_name, "_", safe_filename(category_name), "_molecule_detailed"))
      page_bases <- if (length(pages) > 1L) paste0(base, sprintf("_page_%03d", seq_along(pages))) else base
      for (i in seq_along(pages)) {
        label <- if (length(pages) > 1L) paste0("Page ", i, "/", length(pages)) else NULL
        tryCatch(save_plot(plot_molecule_page(db_name, data, pages[[i]], label), page_bases[i],
                           width = max(28, 4.0 * length(groups_all) + 14), height = max(15, 1.7 * length(pages[[i]]) + 9),
                           text_size = DETAIL_TEXT_SIZE_PT),
                 error = function(e) message("Page export failed; continuing: ", conditionMessage(e)))
      }
      page_pdfs <- paste0(page_bases, ".pdf")
      if (length(pages) > 1L) combine_pdfs(page_pdfs, paste0(base, ".pdf"))
      all_pdfs <- c(all_pdfs, page_pdfs)
      tables[[category_name]] <- category_molecule_table(data)
    }
    combine_pdfs(all_pdfs, file.path(out_dir, paste0(file_prefix(db_name), "_molecule_detailed_all.pdf")))
    # One workbook per class: ALL + one sheet per category, then the sample abundance of every
    # molecule shown (one row per molecule x sample).
    sheets <- sheets_by_category(bind_rows(tables))
    sheets[[safe_sheet("sample_abundance", names(sheets))]] <- abundance_long_for(unique(bind_rows(tables)$Protein)) %>%
      transmute(Protein, Name = display_name(Protein), sample_column, abundance_group, Abundance) %>%
      arrange(Protein, match(sample_column, abundance_info$sample_map$sample_column))
    write_excel(sheets, file.path(out_dir, paste0(db_name, "_molecule_detailed_data.xlsx")))
  }
}

# 6. Candidate molecule scoring ---------------------------------------------------
# Ranks the molecules of significant pathways within each comparison:
#   FinalScore = 50 * (E + S + A) / 3 + 50 * P          (0 - 100)
#   E  effect size      min(|log2FC|, Q95) / Q95; Q95 = 95th percentile of |log2FC| over all valid IDs
#   S  significance     min(-log10 p, P_SCORE_CAP) / P_SCORE_CAP
#   A  abundance        (N - rank) / (N - 1) on the global abundance rank (5.1)
#   P  pathway context  how well the molecule represents its best significant category (6.2)
# Only molecules mapped to a known ID take part; a molecule is scored in a comparison only when it is
# in a significant pathway of that comparison and E, S and A can all be computed.

# Rank-based scaling to [0, 1]: the largest value gets 1, the smallest 0; non-finite values get 0.
rank01_desc <- function(x) {
  ok <- is.finite(x)
  out <- rep(0, length(x))
  n_ok <- sum(ok)
  if (n_ok == 1) out[ok] <- 1
  if (n_ok > 1) out[ok] <- (n_ok - min_rank(desc(x[ok]))) / (n_ok - 1)
  out
}

# Row order of the heatmap: Ward clustering, with the leaves put in the order that minimises the
# summed distance between neighbouring rows. The exact search grows quickly with the number of
# rows, so above OPTIMAL_ORDER_MAX_ROWS the plain Ward order is used.
optimal_ward_order <- function(x) {
  if (nrow(x) < 2L) return(seq_len(nrow(x)))
  dd <- as.matrix(stats::dist(x))
  hc <- stats::hclust(stats::as.dist(dd), method = "ward.D2")
  if (nrow(x) > OPTIMAL_ORDER_MAX_ROWS) {
    message("Candidate heatmap has ", nrow(x), " rows; using the standard Ward order.")
    return(hc$order)
  }
  # For every subtree keep, per pair of end leaves, the cheapest leaf order.
  solve_node <- function(node) {
    if (node < 0L) return(list(list(path = -node, cost = 0)))
    best <- list()
    for (l in solve_node(hc$merge[node, 1])) for (r in solve_node(hc$merge[node, 2])) {
      path <- c(l$path, r$path)
      cost <- l$cost + r$cost + dd[tail(l$path, 1), r$path[1]]
      for (cand in list(path, rev(path))) {
        key <- paste(cand[1], tail(cand, 1))
        if (is.null(best[[key]]) || cost < best[[key]]$cost) best[[key]] <- list(path = cand, cost = cost)
      }
    }
    best
  }
  states <- solve_node(nrow(hc$merge))
  states[[which.min(vapply(states, `[[`, numeric(1), "cost"))]]$path
}

# Web app hand-off: when PATHWAYSTAGER_WEB_HOOK names an R file, the file is loaded and its
# pathwaystager_web_export() receives the scoring inputs (see 6.5). Desktop runs skip this.
export_for_web <- function(analysis) {
  hook <- Sys.getenv("PATHWAYSTAGER_WEB_HOOK", unset = "")
  if (!nzchar(hook)) return(invisible(NULL))
  web <- new.env()
  sys.source(hook, envir = web)
  web$pathwaystager_web_export(analysis)
}

run_candidate_scoring <- function() {
  if (is.null(ms_statistics_info) || is.null(abundance_info) || !nrow(global_abundance_rank_table)) {
    message("Candidate scoring skipped: needs differential results and abundance measurements.")
    return(invisible(NULL))
  }
  out_dir <- file.path(output_dir, "molecule_level_analysis", "molecule_candidates")

  # 6.1 Candidate pool: known IDs in significant pathways (one row per class x category x comparison x pathway x ID).
  links <- bind_rows(map(molecule_links, "links")) %>%
    transmute(Database = database, Category, Comparison = Group, Pathway, Protein) %>%
    filter(Protein %in% identity$ids)
  if (!nrow(links)) {
    message("Candidate scoring skipped: no pathway molecule could be mapped to an ID.")
    return(invisible(NULL))
  }
  candidates <- sort(unique(links$Protein))

  # 6.2 Pathway context (P)
  # Category strength in a comparison = geometric mean of three within-class ranks:
  #   D  detected pathways / pathways of the category seen in any comparison
  #   S  significant pathways / detected pathways
  #   P  median -log10(p) of the significant pathways
  # A molecule's coverage = its significant pathways in the category / all significant pathways there.
  # P_category = sqrt(category strength x coverage rank); P = the best P_category of the molecule.
  category_pathways <- df_plot_input %>%
    filter(is.finite(logp)) %>%
    arrange(desc(logp)) %>%
    distinct(Database = database_norm, Category, Comparison = group_norm, Pathway = pathway, .keep_all = TRUE) %>%
    select(Database, Category, Comparison, Pathway, logp)
  category_evidence <- category_pathways %>%
    group_by(Database, Category) %>%
    mutate(N_tree = n_distinct(Pathway)) %>%
    group_by(Database, Category, Comparison, N_tree) %>%
    summarise(N_detected = n(), N_significant = sum(logp > LOGP_CUTOFF),
              Median_neg_log10_p = if (N_significant > 0) median(logp[logp > LOGP_CUTOFF]) else 0, .groups = "drop") %>%
    mutate(D = N_detected / N_tree, S_category = N_significant / N_detected) %>%
    group_by(Database, Comparison) %>%
    mutate(D_rank = rank01_desc(D), S_rank = rank01_desc(S_category), P_rank = rank01_desc(Median_neg_log10_p),
           CategoryScore = (D_rank * S_rank * P_rank)^(1 / 3)) %>%
    ungroup()
  representation <- links %>%
    count(Database, Category, Comparison, Protein, name = "k_protein_pathways") %>%
    left_join(category_evidence, by = c("Database", "Category", "Comparison")) %>%
    mutate(Coverage = if_else(N_significant > 0, k_protein_pathways / N_significant, 0)) %>%
    group_by(Database, Category, Comparison) %>%
    mutate(ProteinCoverageRank = rank01_desc(Coverage), P_category = sqrt(CategoryScore * ProteinCoverageRank)) %>%
    ungroup()
  best_category <- representation %>%
    arrange(desc(P_category), Database, Category) %>%
    distinct(Protein, Comparison, .keep_all = TRUE) %>%
    transmute(Protein, Comparison, P_representation = P_category,
              P_best_database = Database, P_best_category = Category, P_k_pathways = k_protein_pathways,
              P_N_significant = N_significant, P_coverage = Coverage, P_coverage_rank = ProteinCoverageRank,
              P_D_rank = D_rank, P_S_rank = S_rank, P_pathway_rank = P_rank, P_category_score = CategoryScore)
  # A pathway filed under several categories is counted once per molecule.
  annotations <- links %>%
    group_by(Protein, Comparison) %>%
    summarise(Categories = paste(sort(unique(paste(Database, Category, sep = ": "))), collapse = "; "),
              Matched_Category_Count = n_distinct(Database, Category),
              Pathway_Count = n_distinct(Pathway),
              Pathways = paste(sort(unique(paste(Database, Pathway, sep = ": "))), collapse = "; "), .groups = "drop")

  # 6.3 Effect (E) and significance (S). Q95 is taken over every ID with a valid log2FC and p in the comparison.
  valid_p <- function(p) is.finite(p) & p >= 0 & p <= 1
  q95 <- differential_long %>%
    filter(is.finite(log2FC), valid_p(raw_p_value)) %>%
    group_by(Comparison) %>%
    summarise(Q95_abs_log2FC = quantile(abs(log2FC), FC_CAP_QUANTILE, names = FALSE), Q95_valid_n = n(), .groups = "drop")
  evidence <- differential_long %>%
    filter(Protein %in% candidates) %>%
    transmute(Protein, Comparison, log2FC, P_value = raw_p_value) %>%
    left_join(q95, by = "Comparison") %>%
    mutate(E = case_when(!is.finite(log2FC) | !valid_p(P_value) ~ NA_real_,
                         Q95_abs_log2FC > 0 ~ pmin(abs(log2FC), Q95_abs_log2FC) / Q95_abs_log2FC,
                         Q95_abs_log2FC == 0 & log2FC == 0 ~ 0),
           S = if_else(valid_p(P_value), pmin(-log10(P_value), P_SCORE_CAP) / P_SCORE_CAP, NA_real_))

  # 6.4 Abundance (A) from the global rank.
  abundance_score <- global_abundance_rank_table %>%
    filter(Protein %in% candidates) %>%
    transmute(Protein, representative_abundance = median_abundance, Rank_abundance = all_abundance_rank,
              N_abundance = all_protein_total,
              A = if_else(N_abundance > 1, (N_abundance - Rank_abundance) / (N_abundance - 1), 1))

  # 6.5 Final score; incomplete evidence gives no score (kept in the table for checking).
  scores <- expand_grid(Protein = candidates, Comparison = groups_all) %>%
    left_join(annotations, by = c("Protein", "Comparison")) %>%
    left_join(evidence, by = c("Protein", "Comparison")) %>%
    left_join(abundance_score, by = "Protein") %>%
    left_join(best_category, by = c("Protein", "Comparison")) %>%
    mutate(P_representation = coalesce(P_representation, 0),
           E_contribution = SCORE_WEIGHTS[["E"]] * E, S_contribution = SCORE_WEIGHTS[["S"]] * S,
           A_contribution = SCORE_WEIGHTS[["A"]] * A, P_contribution = SCORE_WEIGHTS[["P"]] * P_representation,
           Direct_Protein_Evidence = E_contribution + S_contribution + A_contribution,
           Score_Complete = coalesce(Pathway_Count, 0L) > 0 & is.finite(Direct_Protein_Evidence),
           FinalScore = if_else(Score_Complete, Direct_Protein_Evidence + P_contribution, NA_real_)) %>%
    group_by(Comparison) %>%
    mutate(Score_Rank = if_else(Score_Complete, min_rank(desc(FinalScore)), NA_integer_)) %>%
    ungroup()

  message("Candidate evidence by comparison:")
  print(scores %>% group_by(Comparison) %>%
          summarise(Total = n(), E_valid = sum(is.finite(E)), S_valid = sum(is.finite(S)),
                    A_valid = sum(is.finite(A)), Complete = sum(Score_Complete), .groups = "drop"), n = Inf, width = Inf)
  # Hand the scoring inputs to the web app (does nothing in a desktop run).
  export_for_web(list(
    output_dir = output_dir,
    comparisons = tibble(Comparison = groups_all, Label = group_label(groups_all)),
    identity_tables = list(ms_statistics_info, abundance_info),
    normalize_id = normalize_id, display_name = display_name,
    differential = transmute(differential_long, Protein, Comparison, log2FC, P_value = raw_p_value),
    q95 = q95,
    abundance_long = abundance_long_for,
    abundance_rank = global_abundance_rank_table,
    scores = transmute(scores, Protein, Comparison, E, S, A, P_representation, FinalScore, Score_Complete,
                       Linked = coalesce(Pathway_Count, 0L) > 0),
    links = links,
    significant = map_dfr(IPA_CLASSES, significant_pathways) %>%
      transmute(Database = database_norm, Category, Comparison = as.character(group_norm), Pathway = pathway,
                z = zscore),
    category_evidence = category_evidence,
    protein_category = representation,
    figures = function(db, category) c(
      pathway_overall = file.path(pathway_summary_dir(db), paste0(db, "_category_summary_plot.png")),
      pathway_circle = file.path(pathway_summary_dir(db), paste0(db, "_category_summary_circle_vertical.png")),
      pathway_category = file.path(pathway_detailed_dir(db), paste0(db, "_", safe_filename(category), "_bar.png")),
      protein_overall = file.path(molecule_summary_dir(db), paste0(db, "_category_group_molecule_summary_plot.png")),
      protein_category = file.path(molecule_detailed_dir(db),
                                   paste0(db, "_", safe_filename(category), "_molecule_detailed.png")),
      protein_candidates = file.path(out_dir, paste0(TOP_LABEL, "_Union_Clustered_Optimal.png"))),
    preferred_database = "Broad biological",
    settings = list(p_cutoff = PATHWAY_P_CUTOFF, top_n = CANDIDATE_TOP_N,
                    min_abs_log2fc = CANDIDATE_MIN_ABS_LOG2FC, max_p = CANDIDATE_MAX_P,
                    score_weights = SCORE_WEIGHTS, p_score_cap = P_SCORE_CAP)))
  if (!any(scores$Score_Complete)) {
    message("Candidate outputs skipped: no molecule has complete E/S/A evidence. Check comparison names, IDs and abundance.")
    return(invisible(NULL))
  }

  # 6.6 Top N per comparison (ties broken by smaller p, larger |log2FC|, then ID).
  # |log2FC| and p must also pass the Top-N filters (none by default).
  top_n <- scores %>%
    filter(Score_Complete, abs(log2FC) >= CANDIDATE_MIN_ABS_LOG2FC,
           CANDIDATE_MAX_P >= 1 | P_value < CANDIDATE_MAX_P) %>%
    arrange(desc(FinalScore), P_value, desc(abs(log2FC)), Protein) %>%
    group_by(Comparison) %>%
    slice_head(n = CANDIDATE_TOP_N) %>%
    mutate(Top_Rank = row_number()) %>%
    ungroup() %>%
    arrange(match(Comparison, groups_all), Top_Rank)
  if (!nrow(top_n)) {
    message("Candidate ", TOP_LABEL, " heatmap and tables skipped: no molecule passes the Top-N filters.")
    return(invisible(NULL))
  }

  # 6.7 Heatmap of the union of Top N molecules across all comparisons. Columns keep sheet order;
  # rows are clustered on the scores (a missing score is replaced by the row mean for clustering only).
  # Cell score = E/S/A contributions + P contribution, as in the Reactome workflow: a molecule without a
  # significant pathway link in a comparison still gets its E/S/A score there (P = 0); only cells with
  # missing E, S or A stay grey. FinalScore in All_Protein_Scores is unchanged.
  top_ids <- unique(top_n$Protein)
  heat <- expand_grid(Protein = top_ids, Comparison = groups_all) %>%
    left_join(transmute(scores, Protein, Comparison,
                        FinalScore = E_contribution + S_contribution + A_contribution + P_contribution),
              by = c("Protein", "Comparison"))
  m <- matrix(heat$FinalScore, nrow = length(top_ids), byrow = TRUE, dimnames = list(top_ids, groups_all))
  m_filled <- m
  for (i in seq_len(nrow(m))) m_filled[i, !is.finite(m[i, ])] <- mean(m[i, is.finite(m[i, ])])
  row_order <- top_ids[optimal_ward_order(m_filled)]
  heat <- heat %>% mutate(Protein = factor(Protein, levels = rev(row_order)),
                          Comparison = factor(Comparison, levels = groups_all),
                          Score_Label = if_else(is.finite(FinalScore), sprintf("%.1f", FinalScore), ""),
                          Text_Color = if_else(is.finite(FinalScore) & FinalScore >= 72, "white", "#203d30"))
  p <- ggplot(heat, aes(Comparison, Protein, fill = FinalScore)) +
    geom_tile(colour = "white", linewidth = 0.35) +
    geom_text(aes(label = Score_Label, colour = Text_Color)) +
    scale_colour_identity() +
    scale_fill_gradientn(colours = grDevices::colorRampPalette(c("#f2f8ed", "#acd3a1", "#508f55", "#064326"))(256),
                         limits = c(0, 100), oob = squish, na.value = "#e7ebed", name = "FinalScore",
                         guide = guide_colorbar(raster = FALSE)) +
    scale_y_discrete(labels = function(x) display_name(x), position = "right") +
    scale_x_discrete(labels = function(x) group_label(x)) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_family = PLOT_FONT_FAMILY) +
    theme(panel.grid = element_blank(), axis.ticks = element_blank(),
          axis.text.x = bold_text(angle = 45, hjust = 1, vjust = 1), axis.text.y = bold_text(),
          legend.title = bold_text(), legend.text = bold_text(), plot.margin = margin(12, 24, 40, 100))
  save_plot(p, file.path(out_dir, paste0(TOP_LABEL, "_Union_Clustered_Optimal")),
            width = max(12, 0.70 * length(groups_all) + 6), height = max(8, 0.30 * length(top_ids) + 3))

  # 6.8 Excel (molecule_candidates/Candidate_Molecule_Prioritization_Results.xlsx)
  #   All_Protein_Scores    every candidate x comparison: evidence, components, score and rank
  #   Top10 (TOP_LABEL)     Top N per comparison, with the molecule's heatmap score in every comparison
  #   Scoring_Parameters    the formulas, then the per-comparison values they use (Q95, N)
  #   global_abundance_rank abundance rank of all measured IDs (source of A)
  #   sample_group_map      sample-to-group assignment read from the abundance sheet
  label_comparison <- function(d) mutate(d, Comparison = group_label(Comparison))
  # Score_<comparison> columns hold the heatmap values (E/S/A + P contributions, P = 0 without a link),
  # so the Top sheet matches the heatmap cell by cell.
  score_columns <- heat %>%
    transmute(Protein = as.character(Protein), Comparison = paste0("Score_", group_label(as.character(Comparison))),
              FinalScore) %>%
    pivot_wider(names_from = Comparison, values_from = FinalScore)
  formulas <- tribble(
    ~Component, ~Formula,
    "FinalScore", "E_contribution + S_contribution + A_contribution + P_contribution (maximum 100)",
    "E_contribution", paste(signif(SCORE_WEIGHTS[["E"]], 6), "* E"),
    "S_contribution", paste(signif(SCORE_WEIGHTS[["S"]], 6), "* S"),
    "A_contribution", paste(signif(SCORE_WEIGHTS[["A"]], 6), "* A"),
    "P_contribution", paste(signif(SCORE_WEIGHTS[["P"]], 6), "* P_representation"),
    "E", "min(|log2FC|, Q95_abs_log2FC) / Q95_abs_log2FC; Q95 over IDs with finite log2FC and 0 <= p <= 1 in the comparison; if Q95 = 0 only log2FC = 0 is scored (E = 0)",
    "S", paste0("min(-log10(P_value), ", P_SCORE_CAP, ") / ", P_SCORE_CAP, "; only 0 <= P_value <= 1 is scored (p = 0 gives S = 1)"),
    "A", "(N_abundance - Rank_abundance) / (N_abundance - 1); A = 1 when N_abundance = 1",
    "P_representation", "largest P_category over the molecule's significant categories; 0 if none",
    "CategoryScore", "(D_rank * S_rank * P_rank)^(1/3), ranks within IPA class and comparison",
    "Coverage", "k_protein_pathways / N_significant",
    "ProteinCoverageRank", "rank of Coverage within the category (1 = highest)",
    "P_category", "sqrt(CategoryScore * ProteinCoverageRank)",
    "Score_Complete", "known ID in a significant pathway of the comparison, with finite E, S and A",
    "Score_Rank", "min_rank of FinalScore within the comparison (ties share a rank)",
    paste(TOP_LABEL, "heatmap score"), "E/S/A contributions + P contribution; shown even when the molecule has no significant pathway link in that comparison (P = 0)"
  )
  values <- bind_rows(
    tibble(Component = paste0("Q95_abs_log2FC | ", group_label(q95$Comparison)),
           Formula = paste0(signif(q95$Q95_abs_log2FC, 4), "  (from ", q95$Q95_valid_n, " IDs)")),
    tibble(Component = "N_abundance", Formula = as.character(nrow(global_abundance_rank_table)))
  )
  sheets <- list(
    All_Protein_Scores = scores %>%
      select(-Q95_abs_log2FC, -Q95_valid_n, -N_abundance, -Direct_Protein_Evidence) %>%
      mutate(Name = display_name(Protein), .after = Protein) %>%
      arrange(match(Comparison, groups_all), Score_Rank, Protein) %>%
      label_comparison(),
    Top = top_n %>%
      transmute(Comparison, !!paste0(TOP_LABEL, "_Rank") := Top_Rank, Protein, Name = display_name(Protein), log2FC, P_value,
                representative_abundance, E, S, A, P_representation,
                E_contribution, S_contribution, A_contribution, P_contribution, FinalScore) %>%
      left_join(score_columns, by = "Protein") %>%
      label_comparison(),
    Scoring_Parameters = bind_rows(formulas, values),
    global_abundance_rank = global_abundance_rank_table %>%
      transmute(Protein, Name = display_name(Protein), median_abundance, abundance_rank = all_abundance_rank),
    sample_group_map = abundance_info$sample_map
  )
  names(sheets)[names(sheets) == "Top"] <- TOP_LABEL
  write_excel(sheets, file.path(out_dir, "Candidate_Molecule_Prioritization_Results.xlsx"))
  message("Candidate score: FinalScore = ", paste0(signif(SCORE_WEIGHTS, 6), "*", names(SCORE_WEIGHTS), collapse = " + "))
}

run_candidate_scoring()
message("Analysis complete. Outputs: ", output_dir)
