# =============================================================================
# PathwayStageR | Reactome enrichment: category mapping, plots and candidate scoring
#
# Two input types. Once the Reactome pathway results are in hand, the analysis is identical:
#   gene    : Input_Reactome_protein_or_gene.xlsx, one sheet per comparison listing molecule IDs;
#             the script submits the IDs to the Reactome analysis service and downloads the
#             official pathway results.
#   pathway : Input_Reactome_pathway.xlsx, one sheet per comparison holding the pathway
#             results exported from the Reactome website.
# If both workbooks are present, the analysis runs once for each and writes two separate
# output folders: reactome_R_output_gene and reactome_R_output_pathway.
#
# The input folder (environment variable PATHWAYSTAGER_INPUT_DIR, default: working directory) needs:
#   - one or both of the input workbooks above;
#   - Reactome_category_tree.csv: the Reactome pathway hierarchy (TopLevel / Parent / Child).
# A workbook may also hold two optional evidence sheets; molecule-level analysis runs only if both exist:
#   - differential results: row 1 holds Name, ID and a log2FC / p_value column per comparison;
#   - abundance: row 1 holds group names, row 2 Name, ID and sample names, data from row 3.
# Missing values stay NA and are never imputed; sheet names are the comparison names.
# =============================================================================


# 0. User settings -------------------------------------------------------------
# All parameters are set here; nothing below guesses parameters from the input data.

# Input type: "gene", "pathway", or "auto" (run every input workbook found in the input folder).
input_mode <- Sys.getenv("PATHWAYSTAGER_INPUT_MODE", unset = "auto")

# Pathway significance: raw p-value < this cutoff, everywhere in the script.
reactome_pathway_p_cutoff <- 0.05

# Keep only human (R-HSA-) entries of the pathway hierarchy.
filter_tree_to_human <- TRUE
human_prefix <- "R-HSA-"

# gene mode: Reactome analysis service (projected to human) and which pathway results to download.
reactome_endpoint <- "https://reactome.org/AnalysisService/identifiers/projection"
reactome_download_resource <- "TOTAL"
# Identify the client to Reactome (its Cloudflare front end can reject anonymous library user agents).
reactome_user_agent <- "PathwayStageR/1.0 (R httr; Reactome AnalysisService client)"

# Molecule rows per page of the molecule detail figures (display only; no statistic depends on it).
PROTEIN_DETAIL_ROWS_PER_PAGE <- 24L

# Candidate scoring: top N per comparison; the p-value score is capped at -log10(p) = 4;
# the effect-size score is capped at the 95% quantile of |log2FC|.
CANDIDATE_TOP_N <- 10L
P_SCORE_CAP <- 4
FC_CAP_QUANTILE <- 0.95
# Weight of each component in the 100-point FinalScore (E, S, A, P; must sum to 100).
SCORE_WEIGHTS <- c(E = 50 / 3, S = 50 / 3, A = 50 / 3, P = 50)
# Top-N eligibility: minimum |log2FC| and molecule p cutoff (defaults match the web app; 0 and 1 = no extra filter).
CANDIDATE_MIN_ABS_LOG2FC <- 1     # Top-N filter: minimum |log2FC| (same default as the web app; 0 = no filter)
CANDIDATE_MAX_P <- 0.05           # Top-N filter: molecule p < this value (same default as the web app; 1 = no filter)

# Plot font: all text in 14 pt bold (falls back to the system sans font if Arial is unavailable).
PLOT_FONT_FAMILY <- "Arial"
PLOT_FONT_FACE <- "bold"
PLOT_TEXT_SIZE_PT <- 14

# 0.1 Optional overrides from environment variables (set by the web app; unset = the values above)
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
reactome_pathway_p_cutoff <- setting_from_env("PATHWAYSTAGER_P_CUTOFF", reactome_pathway_p_cutoff,
                                              .Machine$double.xmin, 1)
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
TOP_LABEL <- paste0("Top", CANDIDATE_TOP_N)   # sheet and heatmap file name, e.g. "Top10"


# 1. Environment: input files and packages -------------------------------------

# 1.1 Locate the input files and decide which input types to run
input_dir <- path.expand(Sys.getenv("PATHWAYSTAGER_INPUT_DIR", unset = getwd()))
if (!dir.exists(input_dir)) {
  stop("Input directory does not exist: ", input_dir,
       ". Set PATHWAYSTAGER_INPUT_DIR to a valid folder.", call. = FALSE)
}
input_dir <- normalizePath(input_dir, winslash = "/", mustWork = TRUE)

input_files <- c(gene = "Input_Reactome_protein_or_gene.xlsx",
                 pathway = "Input_Reactome_pathway.xlsx")
input_modes <- if (identical(input_mode, "auto")) {
  names(input_files)[file.exists(file.path(input_dir, input_files))]
} else {
  match.arg(input_mode, names(input_files))
}
if (!length(input_modes)) {
  stop("No input workbook found in ", input_dir, ". Expected ",
       paste(input_files, collapse = " and/or "), ".", call. = FALSE)
}
missing_inputs <- input_files[input_modes][!file.exists(file.path(input_dir, input_files[input_modes]))]
if (length(missing_inputs)) {
  stop("Input file not found: ", file.path(input_dir, missing_inputs[1]), call. = FALSE)
}

tree_file <- list.files(input_dir, pattern = "^Reactome_category_tree\\.csv$",
                        ignore.case = TRUE, full.names = TRUE)
if (length(tree_file) != 1L) {
  stop("Exactly one Reactome_category_tree.csv is required in the input folder: ", input_dir,
       call. = FALSE)
}

# 1.2 Install and load packages
# Only gene mode calls Reactome over the network (httr, jsonlite).
pkgs <- c("readxl", "readr", "dplyr", "stringr", "purrr", "tidyr", "openxlsx",
          "ggplot2", "patchwork", "scales", "svglite", "qpdf",
          "systemfonts", "sysfonts", "showtext",
          if ("gene" %in% input_modes) c("httr", "jsonlite"))
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install)
for (pkg in c("readxl", "readr", "dplyr", "stringr", "purrr", "tidyr",
              "openxlsx", "ggplot2", "patchwork")) {
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

# 2. Plot style and export --------------------------------------------------------

# 2.1 Fonts
# Prefer Arial (embedded in PNG/PDF via showtext); font files given in PATHWAYSTAGER_FONT_REGULAR / _BOLD
# take its place (the web app passes a bundled font so every figure uses the same one). If no font files
# are found, every figure falls back to the system sans font. The PDF device maps Arial to Helvetica.
if (!"Arial" %in% names(grDevices::pdfFonts())) {
  grDevices::pdfFonts(Arial = grDevices::pdfFonts()$Helvetica)
}
arial_fonts <- systemfonts::system_fonts()
arial_fonts <- arial_fonts[tolower(arial_fonts$family) == "arial", , drop = FALSE]
regular_paths <- c(Sys.getenv("PATHWAYSTAGER_FONT_REGULAR"),
  arial_fonts$path[grepl("regular|normal|plain", arial_fonts$style, ignore.case = TRUE)],
  "/System/Library/Fonts/Supplemental/Arial.ttf", "C:/Windows/Fonts/arial.ttf")
bold_paths <- c(Sys.getenv("PATHWAYSTAGER_FONT_BOLD"),
  arial_fonts$path[grepl("bold", arial_fonts$style, ignore.case = TRUE) &
                     !grepl("italic|oblique", arial_fonts$style, ignore.case = TRUE)],
  "/System/Library/Fonts/Supplemental/Arial Bold.ttf", "C:/Windows/Fonts/arialbd.ttf")
regular_paths <- regular_paths[file.exists(regular_paths)]
bold_paths <- bold_paths[file.exists(bold_paths)]
if (length(regular_paths) && length(bold_paths)) {
  if (!"Arial" %in% sysfonts::font_families()) {
    sysfonts::font_add("Arial", regular = regular_paths[1], bold = bold_paths[1])
  }
  showtext::showtext_auto()
  showtext::showtext_opts(dpi = 300)
} else {
  PLOT_FONT_FAMILY <- "sans"
  message("Arial font files unavailable; using the same sans fallback in all figures.")
}

# 2.2 Shared text style
# Text layers (geom_text / annotate) use the shared font by default; theme text (axes,
# titles, legends) is set by ipa_plot_style() at save time, so plots need no font arguments.
plot_text_size_mm <- PLOT_TEXT_SIZE_PT / (72.27 / 25.4)
for (geom in c("text", "label")) {
  update_geom_defaults(geom, list(family = PLOT_FONT_FAMILY, fontface = PLOT_FONT_FACE,
                                  color = "black", size = plot_text_size_mm))
}
plot_font <- function(...) {
  element_text(family = PLOT_FONT_FAMILY, face = PLOT_FONT_FACE,
               size = PLOT_TEXT_SIZE_PT, color = "black", ...)
}

ipa_plot_style <- function(p) {
  is_patchwork <- inherits(p, "patchwork")
  is_category <- !is_patchwork && identical(p$labels$title, "Pathway category")
  styling <- theme(
    text = plot_font(), axis.title = plot_font(), axis.text = plot_font(),
    strip.text = plot_font(), legend.title = plot_font(), legend.text = plot_font(),
    plot.title = if (is_category) plot_font(hjust = 0.5, margin = margin(b = 10))
                 else plot_font(hjust = 0.5, lineheight = 1.1, margin = margin(b = 8)),
    plot.subtitle = element_blank(), plot.caption = element_blank(),
    legend.box = "vertical", legend.direction = "vertical",
    legend.spacing.y = grid::unit(8, "pt"), legend.box.spacing = grid::unit(12, "pt"))
  if (is_patchwork) {
    return((p & styling) + patchwork::plot_annotation(
      theme = theme(plot.title = plot_font(hjust = 0.5, margin = margin(b = 10)))))
  }
  if (is_category) styling$plot.title.position <- "plot"
  p + styling + labs(subtitle = NULL, caption = NULL)
}

# 2.3 Saving figures
# Every figure is saved as PNG, PDF and SVG (with editable text). PNG resolution is lowered
# automatically so that no side exceeds 12,000 px and the total stays under 32 MP.
is_category_protein_summary <- function(p) {
  isTRUE(grepl("CATEGORY-LEVEL PROTEIN SUMMARY", p$labels$title, fixed = TRUE))
}

# The category summary heatmap has a horizontal legend; leave enough margin for its real layout.
summary_export_size <- function(p, width, height) {
  if (!inherits(p, "ggplot") || inherits(p, "patchwork") || !is_category_protein_summary(p)) {
    return(c(width = width, height = height))
  }
  grDevices::pdf(file = NULL, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  g <- ggplot2::ggplotGrob(p)
  c(width = max(width, grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE) + 3),
    height = max(height, grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE) + 3))
}

save_plot <- function(p, file_base, width, height, dpi = 300) {
  dir.create(dirname(file_base), recursive = TRUE, showWarnings = FALSE)
  p <- ipa_plot_style(p)
  if (is_category_protein_summary(p)) {
    p <- p + theme(legend.box = "horizontal", legend.direction = "horizontal")
  }
  size <- summary_export_size(p, width, height)
  width <- size[["width"]]; height <- size[["height"]]
  if (any(!is.finite(c(width, height, dpi))) || any(c(width, height, dpi) <= 0)) {
    stop("Plot width, height and DPI must be positive finite values.")
  }

  png_dpi <- min(dpi, 12000 / max(width, height), sqrt(32000000 / (width * height)))
  if (png_dpi < dpi) message("PNG resolution adjusted to ", round(png_dpi, 1),
                             " DPI to keep raster size within memory limits: ", file_base)
  bounded_png_device <- function(filename, width, height, bg = "white", ...) {
    px_width <- max(1L, as.integer(floor(width * png_dpi)))
    px_height <- max(1L, as.integer(floor(height * png_dpi)))
    message("PNG device: ", px_width, " x ", px_height, " pixels")
    grDevices::png(filename = filename, width = px_width, height = px_height,
                   units = "px", res = png_dpi, bg = bg,
                   type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
  }
  svg_device <- function(file, width, height, bg = "white", ...) {
    # Keep real text in the SVG (not outlines) so it stays editable.
    if (requireNamespace("showtext", quietly = TRUE)) showtext::showtext_auto(FALSE)
    svglite::svglite(file = file, width = width, height = height, bg = bg, ...)
  }

  devices <- list(png = bounded_png_device, pdf = grDevices::pdf, svg = svg_device)[FIGURE_FORMATS]
  for (ext in names(devices)) {
    ggplot2::ggsave(paste0(file_base, ".", ext), plot = p, width = width, height = height,
                    dpi = if (ext == "png") png_dpi else dpi, device = devices[[ext]],
                    bg = "white", limitsize = FALSE)
    if (file.exists(paste0(file_base, ".", ext))) message("Saved ", toupper(ext), ": ",
                                                          paste0(file_base, ".", ext))
  }
  # Free the rendered figure now: without this, memory climbs page after page (peak +0.7 GB).
  invisible(gc(verbose = FALSE))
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

# 2.4 Writing Excel: frozen header row, filters and auto column widths
add_excel_sheet <- function(wb, sheet_name, data) {
  openxlsx::addWorksheet(wb, sheet_name)
  openxlsx::writeData(wb, sheet_name, data)
  openxlsx::freezePane(wb, sheet_name, firstRow = TRUE)
  if (ncol(data) > 0) {
    openxlsx::addFilter(wb, sheet_name, row = 1, cols = seq_len(ncol(data)))
    openxlsx::setColWidths(wb, sheet_name, cols = seq_len(ncol(data)), widths = "auto")
  }
}
# Every result table is written the same way (one workbook per output folder):
#   the first sheet "All" is the total table; then one sheet per value of split_col
#   (comparison or category); sheets in extra (summaries, parameters) come last.
#   With split_col = NULL only the total table and the extra sheets are written.
write_total_and_parts <- function(all_data, split_col, path, part_order = NULL, extra = list()) {
  wb <- createWorkbook(creator = "PathwayStageR")
  used <- character()
  add <- function(name, data) {
    nm <- make_excel_sheet_name(name, used)
    used <<- c(used, nm)
    add_excel_sheet(wb, nm, data)
  }
  add("All", all_data)
  if (!is.null(split_col)) {
    parts <- if (is.null(part_order)) unique(all_data[[split_col]]) else part_order
    for (part in parts) add(part, all_data[all_data[[split_col]] %in% part, , drop = FALSE])
  }
  for (nm in names(extra)) add(nm, extra[[nm]])
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveWorkbook(wb, path, overwrite = TRUE)
  strip_dangling_xlsx_rels(path)
  message("Saved Excel: ", path)
}


# 3. General utilities --------------------------------------------------------------

# 3.1 Numeric cleaning
# Common Excel missing-value spellings and error values (#N/A, #DIV/0!, ...) become NA;
# other invalid numbers become NA with a warning. 0 is a valid measurement and is kept.
psr_missing_tokens <- c("", "NA", "N/A", "N.A.", "NAN", "NULL", "NONE", "ND", "N/D",
                        "NOT AVAILABLE", "NOT DETECTED", "MISSING", "-", "--", ".",
                        "#N/A", "#N/A!", "#DIV/0!", "#NUM!", "#VALUE!", "#REF!",
                        "#NAME?", "#NULL!", "#SPILL!", "#CALC!", "INF", "+INF", "-INF",
                        "INFINITY", "+INFINITY", "-INFINITY")
psr_numeric <- function(x, column = "numeric evidence") {
  z <- trimws(gsub("[\u00A0\u2007\u202F]", " ", as.character(x)))
  z <- gsub("[\u2212\u2013]", "-", z)
  missing <- is.na(z) | toupper(z) %in% psr_missing_tokens
  z[missing] <- NA_character_
  v <- suppressWarnings(as.numeric(z))
  bad <- !missing & is.na(v)
  if (any(bad)) warning("Invalid numeric values in ", column, " (", sum(bad),
    "); treated as NA: ", paste(head(unique(z[bad]), 3), collapse = ", "), call. = FALSE)
  v[!is.finite(v)] <- NA_real_
  v
}

# Raw p-values are valid only in (0, 1]; 0 and out-of-range values become NA (not "highly significant").
# Molecular (gene/protein) p-values may be 0, e.g. an adjusted p that underflowed in DESeq2:
# 0 is kept and scored as maximally significant (S = 1); values below 0 or above 1 become NA.
psr_molecular_p_value <- function(x, column = "p-value") {
  v <- psr_numeric(x, column)
  bad <- !is.na(v) & (v < 0 | v > 1)
  if (any(bad)) message("Invalid p-values (outside [0,1]) in ", column, ": ", sum(bad),
                        "; treated as NA.")
  n_zero <- sum(!is.na(v) & v == 0)
  if (n_zero > 0) message("p-values equal to 0 in ", column, ": ", n_zero, "; scored as S = 1.")
  v[bad] <- NA_real_
  v
}

psr_p_value <- function(x, column = "p-value") {
  v <- psr_numeric(x, column)
  bad <- !is.na(v) & (v <= 0 | v > 1)
  if (any(bad)) message("Invalid p-values (outside (0,1]) in ", column, ": ", sum(bad),
                        "; treated as NA.")
  v[bad] <- NA_real_
  v
}

# 3.2 Molecule identity columns
# Detect the name column (Name) and the ID column (ID) by header, ignoring case and punctuation.
# Exactly one of each is required; otherwise the layout is ambiguous and nothing is guessed.
psr_identity_role <- function(headers) {
  key <- tolower(gsub("[^a-zA-Z0-9]", "", as.character(headers)))
  out <- rep(NA_character_, length(key))
  out[key %in% c("name", "names", "genename", "genenames", "gene", "genes",
    "genesymbol", "genesymbols", "symbol", "symbols", "pggenes", "pggene",
    "pggenenames", "proteinname", "proteinnames", "pgproteinname", "pgproteinnames",
    "moleculename", "molecularname")] <- "Name"
  out[key %in% c("id", "ids", "identifier", "identifiers", "proteinid", "proteinids",
    "proteingroup", "proteingroups", "pgproteingroup", "pgproteingroups",
    "pgproteinaccessions", "pgproteinids", "geneid", "geneids", "ensemblid",
    "ensemblgeneid", "entrezid", "entrezgeneid", "entrezgene", "entrez",
    "uniprot", "uniprotid", "uniprotaccession", "uniprotaccessions", "accession",
    "accessions", "proteinaccession", "proteinaccessions", "moleculeid")] <- "ID"
  out
}
psr_identity_positions <- function(headers) {
  roles <- psr_identity_role(headers)
  name_pos <- which(roles == "Name")
  id_pos <- which(roles == "ID")
  if (length(name_pos) != 1L || length(id_pos) != 1L) return(NULL)
  c(Name = name_pos, ID = id_pos)
}

# 3.3 Differential-results headers
# Normalize "<comparison>_log2FC / <comparison>_Pvalue" to "log2FC_<comparison> / p_value_<comparison>"
# so both spellings are recognized. Used for matching only; the original headers are kept.
psr_differential_headers <- function(headers) {
  headers <- trimws(headers)
  headers <- sub("^p_?value_(.+)$", "p_value_\\1", headers, ignore.case = TRUE)
  trailing <- !is.na(headers) & !grepl("^(log2FC|p_value)_", headers, ignore.case = TRUE)
  headers[trailing] <- sub("^(.+)_log2FC$", "log2FC_\\1", headers[trailing], ignore.case = TRUE)
  trailing_p <- trailing & !grepl("^log2FC_", headers, ignore.case = TRUE)
  headers[trailing_p] <- sub("^(.+)_p_?value$", "p_value_\\1", headers[trailing_p], ignore.case = TRUE)
  headers
}
has_differential_headers <- function(headers) {
  h <- psr_differential_headers(headers)
  any(grepl("^log2FC_", h, ignore.case = TRUE)) && any(grepl("^p_value_", h, ignore.case = TRUE))
}

# Fixed sheet names of the evidence tables (ignoring case, spaces and punctuation).
psr_sheet_key <- function(x) tolower(gsub("[^a-zA-Z0-9]", "", x))
differential_sheet_keys <- c("logfcp", "differentialresults", "differentialanalysis")
abundance_sheet_keys <- c("abundance", "aabundance", "expression", "intensity")

# 3.4 Text, file names and sheet names
# Normalize comparison names to lower-case "a vs b" to match sheet names with differential headers.
normalize_group <- function(x) {
  x <- str_to_lower(str_squish(as.character(x)))
  x <- str_replace_all(x, "versus|\\bvs\\.?\\b|/|\\\\", " vs ")
  x <- str_replace_all(x, "[_.-]", " ")
  str_squish(str_replace_all(x, "\\s+vs\\s+", " vs "))
}

# Turn any name into a safe file name: drop illegal characters, whitespace to underscores, lower case.
safe_filename <- function(x) {
  x <- str_replace_all(as.character(x), "[/:*?\"<>|\\\\]", "_")
  x <- str_to_lower(str_replace_all(x, "\\s+", "_"))
  str_replace_all(str_replace_all(x, "_+", "_"), "^_+|_+$", "")
}

# Web app hand-off: when PATHWAYSTAGER_WEB_HOOK names an R file, the file is loaded and its
# pathwaystager_web_export() receives the scoring inputs (see section 9). Desktop runs skip this.
export_for_web <- function(analysis) {
  hook <- Sys.getenv("PATHWAYSTAGER_WEB_HOOK", unset = "")
  if (!nzchar(hook)) return(invisible(NULL))
  web <- new.env()
  sys.source(hook, envir = web)
  web$pathwaystager_web_export(analysis)
}

# Excel sheet names: at most 31 characters, none of : \ / ? * [ ]; duplicates get _1, _2, ...
make_excel_sheet_name <- function(sheet_name, used_names = character()) {
  nm <- str_replace_all(str_squish(as.character(sheet_name)), "[:\\\\/\\?\\*\\[\\]]", "_")
  if (is.na(nm) || nm == "") nm <- "Sheet"
  base_nm <- substr(nm, 1, 31)
  nm <- base_nm
  i <- 1
  while (tolower(nm) %in% tolower(used_names)) {
    suffix <- paste0("_", i)
    nm <- paste0(substr(base_nm, 1, 31 - nchar(suffix)), suffix)
    i <- i + 1
  }
  nm
}

# Reactome entity lists are separated by ; , | or line breaks; split them into unique IDs.
split_reactome_entities <- function(x) {
  if (length(x) == 0 || is.na(x) || str_squish(as.character(x)) == "") return(character())
  out <- str_squish(unlist(str_split(as.character(x), "\\s*[;,|]\\s*|\\s*\\n\\s*"),
                           use.names = FALSE))
  unique(out[!is.na(out) & out != ""])
}

# 4-9. Analysis of one input type ----------------------------------------------
# run_reactome_pipeline() runs the whole analysis for one input type ("gene" or "pathway")
# and writes everything to its own output folder, reactome_R_output_<input type>.
# Output Excel files carry the same suffix (e.g. Reactome_pathway_classification_gene.xlsx),
# so results from the two input types can never be confused.
run_reactome_pipeline <- function(input_mode) {
  input_excel <- file.path(input_dir, input_files[[input_mode]])

  output_dir <- file.path(input_dir, paste0("reactome_R_output_", input_mode))
  related_excel_dir <- file.path(output_dir, "related_excel")
  reactome_api_dir <- file.path(output_dir, "reactome_each_sheet_results")
  plot_dir <- file.path(output_dir, "pathway_level_analysis", "pathway_detailed_plot")
  overall_plot_dir <- file.path(output_dir, "pathway_level_analysis", "pathway_summary_plot")
  molecule_summary_dir <- file.path(output_dir, "molecule_level_analysis", "molecule_summary_plot")
  molecule_detail_dir <- file.path(output_dir, "molecule_level_analysis", "molecule_detailed_plot")
  candidate_score_dir <- file.path(output_dir, "molecule_level_analysis", "molecule_candidates")
  for (folder in c(related_excel_dir, plot_dir, overall_plot_dir,
                   if (input_mode == "gene") reactome_api_dir)) {
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  }
  # Output Excel name for this input type: <name>_<input type>.xlsx
  excel_name <- function(name) paste0(name, "_", input_mode, ".xlsx")

  cat("\n==============================\n")
  cat("Input type: ", input_mode, " | input file: ", basename(input_excel), "\n")
  cat("Pathway hierarchy: ", basename(tree_file), "\n")
  cat("Output folder: ", output_dir, "\n")
  cat("==============================\n")

  # 4. Reactome pathway results for each comparison ------------------------------
  # Goal: reactome_merged, one row per comparison x pathway, with all columns of the official
  # Reactome result (Pathway identifier, Pathway name, Entities pValue, Submitted entities found, ...).
  # Also sets comparison_sheets (one sheet per comparison; the sheet name is the comparison name)
  # and evidence_sheets (all other sheets: possibly the differential and abundance tables).

  all_sheet_names <- readxl::excel_sheets(input_excel)
  read_sheet_header <- function(sheet, range = NULL) {
    suppressMessages(readxl::read_excel(input_excel, sheet = sheet, range = range,
      n_max = if (is.null(range)) 0 else Inf, col_names = is.null(range),
      col_types = if (is.null(range)) NULL else "text", .name_repair = "minimal"))
  }

  if (input_mode == "gene") {

    # 4.1 [gene] Separate comparison sheets from evidence sheets
    # Evidence sheets must not be submitted as ID lists: a fixed sheet name, log2FC/p_value
    # columns in row 1, or an abundance layout with "Name/ID + sample names" in row 2.
    is_evidence_sheet <- function(sh) {
      if (psr_sheet_key(sh) %in% c(differential_sheet_keys, abundance_sheet_keys)) return(TRUE)
      if (has_differential_headers(names(read_sheet_header(sh)))) return(TRUE)
      row2 <- as.character(unlist(read_sheet_header(sh, "A2:C2")[1, ], use.names = FALSE))
      length(row2) == 3L && !is.null(psr_identity_positions(row2[1:2])) &&
        !is.na(row2[3]) && nzchar(trimws(row2[3]))
    }
    comparison_sheets <- all_sheet_names[!vapply(all_sheet_names, is_evidence_sheet, logical(1))]

    # 4.2 [gene] Read the molecule IDs of each comparison
    # Column choice: the single ID-alias column > the single Name-alias column > common names > first column.
    # Cells holding several IDs separated by ; , | or whitespace are split and de-duplicated.
    clean_identifier_vector <- function(x) {
      x <- as.character(x)
      x <- x[!is.na(x) & !toupper(trimws(x)) %in% psr_missing_tokens]
      x <- str_replace_all(x, "[\u00A0\u2007\u202F]", " ")
      x <- str_trim(unlist(str_split(x, "[;,|\\s]+"), use.names = FALSE))
      unique(x[nzchar(x) & !toupper(x) %in% c("NA", "N/A", "NULL")])
    }
    common_id_columns <- c(
      "ProteinGroups", "Protein Groups", "Protein ID", "Protein IDs",
      "Genes.x", "Gene.x", "Genes", "Gene", "Gene ", "gene", "gene_name", "Gene_Name",
      "gene_symbol", "Gene Symbol", "symbol", "Symbol",
      "gene_id", "ensembl_ID", "Ensembl Gene ID", "Ensembl",
      "identifier", "Identifier", "ID", "id",
      "protein", "Protein", "protein_name", "Protein name",
      "UniProt", "uniprot", "Uniprot", "UniProt accession", "Accession", "accession",
      "Entrez", "entrez", "EntrezID", "NCBI", "NCBI Gene",
      "ChEBI", "chebi", "KEGG", "kegg")

    read_comparison_identifiers <- function(sheet_name) {
      df <- as.data.frame(read_excel(input_excel, sheet = sheet_name))
      cols <- colnames(df)
      empty <- tibble(group_name = character(), source_sheet = character(),
                      identifier = character(), original_identifier = character())
      if (!length(cols)) {
        warning("Empty sheet, skipped: ", sheet_name)
        return(empty)
      }
      roles <- psr_identity_role(cols)
      ids <- which(roles == "ID"); nms <- which(roles == "Name")
      if (length(ids) > 1L || (!length(ids) && length(nms) > 1L)) {
        stop("Ambiguous identifier columns in comparison sheet: ", sheet_name)
      }
      id_col <- if (length(ids)) cols[ids] else if (length(nms)) cols[nms] else
        intersect(common_id_columns, cols)[1]
      if (is.na(id_col)) {
        id_col <- cols[1]
        warning("No standard identifier column found; using the first column: ", sheet_name, " -> ", id_col)
      }
      raw <- as.character(df[[id_col]])
      raw <- raw[!is.na(raw) & raw != ""]
      if (!length(raw)) return(empty)
      tibble(original_identifier = raw,
             identifier = lapply(raw, clean_identifier_vector)) %>%
        tidyr::unnest(identifier) %>%
        filter(!is.na(identifier), identifier != "") %>%
        distinct(identifier, .keep_all = TRUE) %>%
        transmute(group_name = sheet_name, source_sheet = sheet_name,
                  identifier, original_identifier)
    }

    # 4.3 [gene] Call the Reactome analysis service
    # Network errors and transient HTTP errors (429, 5xx, ...) are retried with growing waits,
    # honoring the server's Retry-After.
    reactome_request <- function(request, context, max_attempts = 4L) {
      transient_status <- c(408L, 425L, 429L, 500L, 502L, 503L, 504L,
                            520L, 521L, 522L, 523L, 524L, 525L, 526L)
      for (attempt in seq_len(max_attempts)) {
        response <- tryCatch(request(), error = function(e) e)
        network_error <- inherits(response, "error")
        status <- if (network_error) NA_integer_ else httr::status_code(response)
        if (!network_error && !status %in% transient_status) return(response)
        if (attempt == max_attempts) {
          if (network_error) stop(context, ": network request failed after ", max_attempts,
                                  " attempts: ", conditionMessage(response), call. = FALSE)
          return(response)
        }
        wait_seconds <- 60 * attempt
        retry_after <- if (!network_error) httr::headers(response)[["retry-after"]]
        if (!is.null(retry_after)) {
          delay <- suppressWarnings(as.numeric(retry_after))
          if (!is.finite(delay)) {
            when <- suppressWarnings(as.POSIXct(retry_after, format = "%a, %d %b %Y %H:%M:%S", tz = "GMT"))
            delay <- as.numeric(difftime(when, Sys.time(), units = "secs"))
          }
          if (is.finite(delay) && delay > 0) wait_seconds <- max(wait_seconds, delay)
        }
        message(context, " | attempt ", attempt, "/", max_attempts, " failed: ",
                if (network_error) conditionMessage(response) else paste0("HTTP ", status),
                ". Retrying after ", ceiling(wait_seconds), " seconds.")
        Sys.sleep(wait_seconds)
      }
    }
    stop_for_http_error <- function(response, what) {
      if (httr::status_code(response) >= 400) {
        stop(what, " failed. HTTP status: ", httr::status_code(response), "\nReactome response:\n",
             httr::content(response, as = "text", encoding = "UTF-8"), call. = FALSE)
      }
    }

    # Submit one comparison's ID list (first line "#Genes" is the header) to get an analysis token,
    # then download the pathway CSV by token, in the same format as the web export (saved as raw result).
    # All submitted IDs are read first and saved in one workbook for reference (All + one sheet per comparison).
    submitted_identifiers <- setNames(lapply(comparison_sheets, read_comparison_identifiers),
                                      comparison_sheets)
    write_total_and_parts(
      bind_rows(submitted_identifiers) %>% transmute(Comparison = group_name, identifier, original_identifier),
      "Comparison", file.path(reactome_api_dir, excel_name("Reactome_submitted_identifiers")),
      part_order = comparison_sheets)

    run_reactome_one_sheet <- function(sheet_name) {
      input_df <- submitted_identifiers[[sheet_name]]
      if (nrow(input_df) == 0) {
        warning("No identifiers, sheet skipped: ", sheet_name)
        return(tibble())
      }
      cat("\nSubmitting to Reactome: ", sheet_name, " | identifiers: ", nrow(input_df), "\n")

      res <- reactome_request(function() httr::POST(
        url = reactome_endpoint, query = list(pageSize = 1, page = 1),
        httr::add_headers("Content-Type" = "text/plain", "Accept" = "application/json"),
        httr::user_agent(reactome_user_agent),
        body = paste(c("#Genes", input_df$identifier), collapse = "\n"), encode = "raw",
        httr::timeout(300), httr::config(connecttimeout = 30)
      ), context = paste0("Reactome submission / sheet ", sheet_name))
      stop_for_http_error(res, paste0("Reactome analysis request (", sheet_name, ")"))
      js <- jsonlite::fromJSON(httr::content(res, as = "text", encoding = "UTF-8"),
                               simplifyVector = FALSE)
      token <- c(js$summary$token, js$token, js$analysisToken)[1]
      if (is.null(token) || is.na(token) || token == "") stop("No token found in the Reactome response.")
      cat("Reactome token: ", token, "\n")

      pathway_file <- file.path(reactome_api_dir,
        paste0(safe_filename(sheet_name), "_reactome_pathway_results.csv"))
      download_url <- paste0("https://reactome.org/AnalysisService/download/", token,
                             "/pathways/", reactome_download_resource, "/", basename(pathway_file))
      res_download <- reactome_request(function() httr::GET(
        url = download_url, httr::add_headers("Accept" = "text/csv"),
        httr::user_agent(reactome_user_agent),
        httr::timeout(300), httr::config(connecttimeout = 30)
      ), context = paste0("Reactome CSV download / token ", token))
      stop_for_http_error(res_download, paste0("Reactome pathway CSV download (", download_url, ")"))
      # Save the bytes exactly as Reactome sent them (UTF-8), so characters such as the Greek
      # letters in some pathway names survive on any system locale (e.g. Windows).
      writeBin(httr::content(res_download, as = "raw"), pathway_file)

      pathways <- readr::read_csv(pathway_file, show_col_types = FALSE,
                                  locale = readr::locale(encoding = "UTF-8"))
      if (nrow(pathways) == 0) {
        stop("The Reactome pathway CSV has 0 rows; check that reactome_download_resource (currently ",
             reactome_download_resource, ") matches the web selection.")
      }
      cat("Reactome pathway CSV rows: ", nrow(pathways), "\n")
      pathways
    }
    read_comparison_pathways <- run_reactome_one_sheet

  } else {

    # 4.1 [pathway] Separate comparison sheets from evidence sheets
    # Sheets with the columns Pathway identifier, Pathway name and Entities pValue are comparisons.
    required_pathway_cols <- c("Pathway identifier", "Pathway name", "Entities pValue")
    comparison_sheets <- all_sheet_names[vapply(all_sheet_names, function(sh) {
      all(required_pathway_cols %in% names(read_sheet_header(sh)))
    }, logical(1))]

    # 4.2 [pathway] Read the pathway results exported from the Reactome website
    # When a p-value column mixes text and numbers, readxl guesses the type from the first 1000 rows
    # and later values may become NA, so it scans the whole column before deciding.
    read_comparison_pathways <- function(sheet_name) {
      as.data.frame(readxl::read_excel(input_excel, sheet = sheet_name, guess_max = 1048576L),
                    check.names = FALSE)
    }
  }

  if (!length(comparison_sheets)) stop("No comparison sheets recognized in the input Excel.")
  evidence_sheets <- setdiff(all_sheet_names, comparison_sheets)
  message("Comparison sheets: ", paste(comparison_sheets, collapse = " | "))
  message("Evidence sheets: ", paste(evidence_sheets, collapse = " | "))

  # 4.4 Combine all comparisons
  # Clean p-values (keep only values in (0, 1]) and record the comparison and file of each row.
  # Reactome's numeric columns are stored as numbers in both input types: web exports opened in
  # Excel often mix text and number cells, which would otherwise be written back as text.
  reactome_numeric_cols <- c("#Entities found", "#Entities total", "Entities ratio", "Entities FDR",
                             "#Reactions found", "#Reactions total", "Reactions ratio",
                             "Species identifier")
  reactome_merged <- purrr::map_dfr(comparison_sheets, function(sheet_name) {
    df <- read_comparison_pathways(sheet_name)
    if (!nrow(df)) return(tibble())
    missing_cols <- setdiff(c("Pathway identifier", "Pathway name", "Entities pValue"), colnames(df))
    if (length(missing_cols)) {
      stop("Sheet lacks required Reactome pathway columns: ", sheet_name, " -> ",
           paste(missing_cols, collapse = ", "))
    }
    df[["Entities pValue"]] <- psr_p_value(df[["Entities pValue"]],
                                           paste(sheet_name, "Entities pValue", sep = "::"))
    for (col in intersect(reactome_numeric_cols, colnames(df))) {
      df[[col]] <- psr_numeric(df[[col]], paste(sheet_name, col, sep = "::"))
    }
    df %>% mutate(group_name = sheet_name, source_sheet = sheet_name,
                  source_file = basename(input_excel), .before = 1)
  })
  if (nrow(reactome_merged) == 0) {
    stop("No Reactome pathway results. In gene mode, check that Reactome recognizes the identifiers.")
  }
  cat("\nReactome pathway result rows: ", nrow(reactome_merged), "\n")
  print(count(reactome_merged, group_name, source_sheet, name = "pathway_rows"))


  # 5. Map pathways to Reactome top-level categories ------------------------------
  # Goal: find the top-level category (TopLevel) of each pathway; all later plots and scores use it.

  # 5.1 Read the pathway hierarchy (one TopLevel -> Parent -> Child relation per row); keep human entries
  reactome_tree <- read_csv(tree_file, show_col_types = FALSE)
  required_tree_cols <- c("TopLevel_ID", "TopLevel_Name", "Parent_ID", "Parent_Name",
                          "Child_ID", "Child_Name")
  missing_tree_cols <- setdiff(required_tree_cols, colnames(reactome_tree))
  if (length(missing_tree_cols)) {
    stop("Reactome_category_tree.csv is missing columns: ", paste(missing_tree_cols, collapse = ", "))
  }
  reactome_tree <- reactome_tree %>%
    mutate(TopLevel_ID_clean = str_squish(as.character(TopLevel_ID)),
           Parent_ID_clean = str_squish(as.character(Parent_ID)),
           Child_ID_clean = str_squish(as.character(Child_ID)))
  if (filter_tree_to_human) {
    is_human <- function(x) str_detect(x, paste0("^", human_prefix))
    n_before <- nrow(reactome_tree)
    reactome_tree <- reactome_tree %>%
      filter(is_human(TopLevel_ID_clean) | is_human(Parent_ID_clean) | is_human(Child_ID_clean))
    cat("\nReactome tree human filter: ", n_before, "->", nrow(reactome_tree), "rows\n")
    if (nrow(reactome_tree) == 0) stop("No rows left after the human tree filter; check that the tree has R-HSA- IDs.")
  }

  # 5.2 Look up categories by the pathway's stable ID
  # Search Child first, then Parent, then TopLevel; matched_level records the level where the
  # pathway was found, or Unmatched if none.
  # A pathway can belong to several categories, in which case it keeps several rows.
  tree_maps <- list(
    Child_ID = reactome_tree %>%
      filter(!is.na(Child_ID_clean), Child_ID_clean != "") %>%
      distinct(match_id = Child_ID_clean, TopLevel_ID, TopLevel_Name, Parent_ID, Parent_Name,
               Child_ID, Child_Name),
    Parent_ID = reactome_tree %>%
      filter(!is.na(Parent_ID_clean), Parent_ID_clean != "") %>%
      distinct(match_id = Parent_ID_clean, TopLevel_ID, TopLevel_Name, Parent_ID, Parent_Name) %>%
      mutate(Child_ID = NA_character_, Child_Name = NA_character_),
    TopLevel_ID = reactome_tree %>%
      filter(!is.na(TopLevel_ID_clean), TopLevel_ID_clean != "") %>%
      distinct(match_id = TopLevel_ID_clean, TopLevel_ID, TopLevel_Name) %>%
      mutate(Parent_ID = NA_character_, Parent_Name = NA_character_,
             Child_ID = NA_character_, Child_Name = NA_character_)
  )
  tree_cols <- c(required_tree_cols, "matched_level")

  remaining <- reactome_merged %>%
    mutate(Pathway_identifier_clean = str_squish(as.character(`Pathway identifier`)))
  matched_by_level <- list()
  for (level in names(tree_maps)) {
    joined <- remaining %>%
      left_join(tree_maps[[level]] %>% mutate(matched_level = level),
                by = c("Pathway_identifier_clean" = "match_id"), relationship = "many-to-many")
    matched_by_level[[level]] <- joined %>% filter(!is.na(matched_level))
    remaining <- joined %>% filter(is.na(matched_level)) %>% select(-all_of(tree_cols))
  }
  unmatched <- remaining %>%
    mutate(TopLevel_ID = NA_character_, TopLevel_Name = NA_character_,
           Parent_ID = NA_character_, Parent_Name = NA_character_,
           Child_ID = NA_character_, Child_Name = NA_character_, matched_level = "Unmatched")
  reactome_category_result <- bind_rows(c(matched_by_level, list(unmatched)))

  # 5.3 Export the classification (related_excel/Reactome_pathway_classification_<mode>.xlsx)
  # All: every pathway of every comparison, sorted by comparison and p; Significant flags p < cutoff;
  # then one sheet per comparison; Match_summary counts rows and significant rows per level.
  # Only the Reactome result columns and the classification are exported, no helper columns.
  # Ties are broken by pathway and category IDs, and p is compared at 10 significant digits
  # (web exports keep 15 digits, API downloads 17), so both input types give the same row order.
  reactome_category_result <- reactome_category_result %>%
    arrange(match(group_name, comparison_sheets), signif(`Entities pValue`, 10),
            `Pathway identifier`, TopLevel_ID, Parent_ID, Child_ID)
  classification_export <- reactome_category_result %>%
    mutate(Significant = !is.na(`Entities pValue`) & `Entities pValue` < reactome_pathway_p_cutoff) %>%
    select(-source_sheet, -source_file, -Pathway_identifier_clean) %>%
    select(Comparison = group_name, Significant, all_of(tree_cols), everything())
  write_total_and_parts(
    classification_export, "Comparison",
    file.path(related_excel_dir, excel_name("Reactome_pathway_classification")),
    part_order = comparison_sheets,
    extra = list(Match_summary = classification_export %>%
                   group_by(Comparison, matched_level) %>%
                   summarise(rows = n(), significant_rows = sum(Significant), .groups = "drop") %>%
                   arrange(match(Comparison, comparison_sheets), matched_level)))


  # 6. Pathway-level comparison ----------------------------------------------------
  # Goal: within each category, align the significant pathways of all comparisons; bar length is -log10(p).
  # Reactome enrichment only tells whether a pathway is enriched, not whether it is activated or inhibited.

  # 6.1 Significant pathways
  # One row per category x comparison x pathway: when a pathway repeats because it has several
  # parents, keep the minimum p and merge its entity lists.
  protein_col <- "Submitted entities found"
  if (!protein_col %in% colnames(reactome_category_result)) {
    warning("No 'Submitted entities found' column in the Reactome results; molecular analysis will be skipped.")
    reactome_category_result[[protein_col]] <- NA_character_
  }

  groups_all <- comparison_sheets[comparison_sheets %in%
                                    unique(trimws(as.character(reactome_category_result$group_name)))]
  if (!length(groups_all)) stop("No comparison groups found in the classified results.")

  sig_pathways <- reactome_category_result %>%
    filter(!is.na(`Entities pValue`), `Entities pValue` < reactome_pathway_p_cutoff) %>%
    transmute(TopLevel_Name = as.character(TopLevel_Name),
              Group = trimws(as.character(group_name)),
              Pathway = as.character(`Pathway name`),
              p_value = `Entities pValue`,
              Proteins = as.character(.data[[protein_col]])) %>%
    filter(!is.na(TopLevel_Name), TopLevel_Name != "", !is.na(Group), Group != "",
           !is.na(Pathway), Pathway != "") %>%
    group_by(TopLevel_Name, Group, Pathway) %>%
    summarise(p_value = min(p_value),
              Proteins = {
                x <- unique(Proteins[!is.na(Proteins) & Proteins != ""])
                if (length(x) == 0) NA_character_ else paste(x, collapse = "; ")
              },
              .groups = "drop") %>%
    mutate(neg_log10_p = -log10(pmax(p_value, .Machine$double.xmin)))
  if (nrow(sig_pathways) == 0) stop("No classified pathway with p < ", reactome_pathway_p_cutoff, "; nothing to plot.")

  n_grp <- length(groups_all)
  col_map <- setNames(grDevices::hcl.colors(n_grp, palette = "Dark 3"), groups_all)
  fill_map <- setNames(grDevices::hcl.colors(n_grp, palette = "Pastel 1"), groups_all)

  # 6.2 Pathway order
  # Pathways are blocked by the number of comparisons where they are significant (more first);
  # within a block, Jaccard clustering of the significance pattern keeps similar patterns together,
  # and rows within a block are sorted by their strongest -log10(p).
  order_detail_pathway_modules <- function(pathway, comparison, strength, groups) {
    paths <- sort(unique(pathway), method = "radix")
    presence <- matrix(0L, nrow = length(paths), ncol = length(groups),
                       dimnames = list(paths, groups))
    presence[cbind(match(pathway, paths), match(comparison, groups))] <- 1L
    n_shared <- rowSums(presence)
    pattern <- apply(presence, 1L, paste0, collapse = "")
    peak <- vapply(paths, function(p) max(strength[pathway == p]), numeric(1))
    ordered <- character()
    for (n in sort(unique(n_shared), decreasing = TRUE)) {
      ids <- which(n_shared == n)
      patterns <- sort(unique(pattern[ids]), method = "radix")
      if (length(patterns) > 1L) {
        pm <- presence[match(patterns, pattern), , drop = FALSE]
        hc <- stats::hclust(stats::dist(pm, method = "binary"), method = "average")
        patterns <- patterns[hc$order]
      }
      for (pat in patterns) {
        block <- ids[pattern[ids] == pat]
        ordered <- c(ordered, paths[block[order(-peak[block], paths[block], method = "radix")]])
      }
    }
    ii <- match(ordered, paths)
    list(order = ordered,
         metadata = data.frame(Pathway = ordered, Row_order = seq_along(ordered),
                               Shared_comparison_count = as.integer(n_shared[ii]),
                               Presence_pattern = unname(pattern[ii]), stringsAsFactors = FALSE))
  }

  # 6.3 One detailed bar chart per category
  # One facet column per comparison; rows are the union of significant pathways of the category;
  # where a comparison is not significant only an empty frame is drawn, for side-by-side comparison.
  make_category_bar_plot <- function(one_top) {
    d0 <- sig_pathways %>% filter(TopLevel_Name == one_top)
    pathway_modules <- order_detail_pathway_modules(d0$Pathway, d0$Group, d0$neg_log10_p, groups_all)
    n_path <- length(pathway_modules$order)

    d1 <- tidyr::expand_grid(Group = groups_all, Pathway = pathway_modules$order) %>%
      left_join(d0, by = c("Group", "Pathway")) %>%
      mutate(present = !is.na(p_value),
             neglogp = ifelse(present, -log10(p_value), 0),
             neglogp_plot = ifelse(present, neglogp, 1e-6),
             fill_key = ifelse(present, Group, NA_character_),
             Group = factor(Group, levels = groups_all),
             Pathway = factor(Pathway, levels = rev(pathway_modules$order)))
    xmax <- max(d1$neglogp)

    p <- ggplot(d1, aes(x = neglogp_plot, y = Pathway)) +
      geom_col(aes(fill = fill_key, color = as.character(Group)),
               width = if (n_path <= 2) 0.18 else if (n_path <= 5) 0.35 else 0.75,
               linewidth = 0.8) +
      facet_grid(. ~ Group, drop = FALSE) +
      coord_cartesian(xlim = c(0, xmax * 1.05 + 0.5), clip = "off") +
      scale_color_manual(values = col_map, guide = "none") +
      scale_fill_manual(values = fill_map, na.value = NA, guide = "none") +
      scale_y_discrete(labels = function(x) str_wrap(x, width = 55)) +
      labs(title = paste0(one_top, " (Reactome p < ", reactome_pathway_p_cutoff, ")"),
           x = "-log10(Reactome p value)", y = "Pathway name") +
      theme_bw(base_size = 12, base_family = PLOT_FONT_FAMILY) +
      theme(strip.background = element_rect(fill = "grey95"),
            panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
            axis.text.y = element_text(lineheight = 0.95),
            plot.margin = margin(t = 8, r = 8, b = 8, l = 18))

    plot_data <- d0 %>%
      mutate(protein_count = vapply(Proteins, function(x) length(split_reactome_entities(x)), integer(1))) %>%
      select(TopLevel_Name, Group, Pathway, p_value, neg_log10_p, Proteins, protein_count) %>%
      left_join(pathway_modules$metadata, by = "Pathway") %>%
      arrange(Row_order, Group) %>%
      select(-Row_order, -Shared_comparison_count, -Presence_pattern)

    list(plot = p, plot_data = plot_data,
         width = max(12, min(7.0 + n_grp * 3.20, 80)),
         height = max(2.4, min(1.8 + n_path * 0.28, 80)))
  }

  # Save one figure per category; the data go into one workbook (All, then one sheet per category),
  # with rows in the plotted pathway order. All category figures are also combined into one PDF.
  bar_plots <- list()
  for (tt in sort(unique(sig_pathways$TopLevel_Name))) {
    bar_plots[[tt]] <- make_category_bar_plot(tt)
    save_plot(bar_plots[[tt]]$plot, file.path(plot_dir, paste0("reactome_", safe_filename(tt), "_bar")),
              width = bar_plots[[tt]]$width, height = bar_plots[[tt]]$height)
  }
  write_total_and_parts(
    bind_rows(lapply(bar_plots, `[[`, "plot_data")) %>%
      transmute(Category = TopLevel_Name, Comparison = Group, Pathway, p_value, neg_log10_p,
                Protein_count = protein_count, Proteins),
    "Category", file.path(plot_dir, excel_name("reactome_pathway_detailed_data")))
  if ("pdf" %in% FIGURE_FORMATS) {
    grDevices::pdf(file.path(plot_dir, "reactome_pathway_detailed_all.pdf"),
                   width = 14, height = 10, onefile = TRUE, family = PLOT_FONT_FAMILY)
    for (res in bar_plots) print(ipa_plot_style(res$plot))
    invisible(dev.off())
  }

  # 6.4 Category overview (category x comparison)
  # Each cell summarizes the significant pathways of the category in the comparison:
  # their count and -log10 of the median p. Categories are ordered by number of comparisons, then total pathways.
  overall_summary_raw <- sig_pathways %>%
    group_by(TopLevel_Name, Group) %>%
    summarise(pathway_count = n_distinct(Pathway),
              median_p_value = median(p_value),
              median_neglogp = -log10(pmax(median_p_value, .Machine$double.xmin)),
              min_p_value = min(p_value),
              .groups = "drop")
  overall_summary <- tidyr::expand_grid(TopLevel_Name = sort(unique(sig_pathways$TopLevel_Name)),
                                        Group = groups_all) %>%
    left_join(overall_summary_raw, by = c("TopLevel_Name", "Group")) %>%
    mutate(Group = factor(Group, levels = groups_all),
           pathway_count = ifelse(is.na(pathway_count), 0L, as.integer(pathway_count)))
  category_order <- overall_summary %>%
    group_by(TopLevel_Name) %>%
    summarise(n_groups_present = sum(pathway_count > 0),
              total_pathway_count = sum(pathway_count), .groups = "drop") %>%
    arrange(desc(n_groups_present), desc(total_pathway_count), TopLevel_Name) %>%
    pull(TopLevel_Name)
  logp_max <- max(c(overall_summary$median_neglogp[is.finite(overall_summary$median_neglogp)], 1))
  max_count <- max(c(overall_summary$pathway_count, 1))
  count_breaks <- unique(as.integer(round(seq(1, max_count, length.out = 3))))

  # Convert cells to coordinates: x is the comparison, y the category (first one on top).
  summary_layout <- function(x_spacing, y_expand) {
    overall_summary %>% mutate(
      TopLevel_Name = factor(TopLevel_Name, levels = rev(category_order)),
      y_num = as.numeric(TopLevel_Name) * y_expand,
      x_num = (as.numeric(Group) - 1) * x_spacing + 1)
  }
  summary_axes <- function(plot_df, x_spacing) {
    x_breaks <- (seq_along(groups_all) - 1) * x_spacing + 1
    list(scale_x_continuous(breaks = x_breaks, labels = groups_all,
           limits = c(min(x_breaks) - 0.56, max(x_breaks) + 0.56), expand = c(0, 0)),
         scale_y_continuous(breaks = sort(unique(plot_df$y_num)),
           labels = levels(plot_df$TopLevel_Name), expand = expansion(add = 0.52)))
  }
  summary_theme <- theme_classic(base_size = 14, base_family = PLOT_FONT_FAMILY) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank(),
          legend.position = "right", legend.box = "vertical",
          legend.margin = margin(8, 12, 8, 12), plot.margin = margin(14, 22, 14, 16))

  # 6.4.1 Rectangle version: fill = pathway count, bar length = -log10(median p)
  rect_df <- summary_layout(x_spacing = 1.03, y_expand = 0.94)
  rect_observed <- rect_df %>%
    filter(pathway_count > 0, is.finite(median_neglogp)) %>%
    mutate(xmin = x_num - 0.41, xmax = xmin + 0.82 * pmax(median_neglogp, 0) / logp_max,
           ymin = y_num - 0.33, ymax = y_num + 0.33)
  p_rect_main <- ggplot(rect_df, aes(x = x_num, y = y_num)) +
    geom_rect(aes(xmin = x_num - 0.41, xmax = x_num + 0.41, ymin = y_num - 0.33, ymax = y_num + 0.33),
              fill = "#F5F5F5", color = "#E3E3E3", linewidth = 0.25) +
    geom_rect(data = rect_observed,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = pathway_count),
              color = "#52647A", linewidth = 0.35) +
    scale_fill_gradient(low = "#DCEAF7", high = "#24548C", limits = c(0, max_count), guide = "none") +
    summary_axes(rect_df, 1.03) +
    labs(x = NULL, y = NULL) +
    summary_theme

  # The rectangle legend is drawn separately: a color bar for the count, three sample bars for the length scale.
  legend_color_df <- tibble(y = seq(0.50, 0.83, length.out = 128),
                            count = seq(0, max_count, length.out = 128))
  legend_count_ticks <- tibble(y = 0.50 + 0.33 * count_breaks / max_count,
                               label = as.character(count_breaks))
  length_demo <- tibble(y = c(0.22, 0.13, 0.04), value = logp_max * c(0.25, 0.5, 1))
  p_rect_legend <- ggplot() +
    geom_tile(data = legend_color_df, aes(x = 0.20, y = y, fill = count),
              width = 0.12, height = 0.33 / 127 * 1.02) +
    scale_fill_gradient(low = "#DCEAF7", high = "#24548C", limits = c(0, max_count), guide = "none") +
    geom_text(data = legend_count_ticks, aes(x = 0.32, y = y, label = label), hjust = 0) +
    annotate("text", x = 0.08, y = 0.94, label = "Pathway count", hjust = 0) +
    annotate("text", x = 0.08, y = 0.36, label = "Length:\n-log10(median p)", hjust = 0, lineheight = 1.1) +
    geom_rect(data = length_demo, aes(xmin = 0.08, xmax = 0.08 + 0.40 * value / logp_max,
                                      ymin = y - 0.02, ymax = y + 0.02), fill = "#8197AC") +
    geom_text(data = length_demo, aes(x = 0.56, y = y, label = format(signif(value, 3), trim = TRUE)),
              hjust = 0) +
    scale_x_continuous(limits = c(0, 1), breaks = NULL, name = NULL) +
    scale_y_continuous(limits = c(0, 1), breaks = NULL, name = NULL) +
    theme_void() +
    theme(plot.margin = margin(10, 15, 10, 5))

  save_plot(
    p_rect_main +
      (patchwork::plot_spacer() / p_rect_legend / patchwork::plot_spacer() +
         patchwork::plot_layout(heights = c(1, 2, 1))) +
      patchwork::plot_layout(widths = c(6, 1.5)) +
      patchwork::plot_annotation(title = "Pathway category"),
    file.path(overall_plot_dir, "reactome_category_summary_plot"),
    width = max(11, 1.15 * n_grp + 7.2) + 2.2,
    height = max(8, 0.36 * length(category_order) + 3.4))

  # 6.4.2 Circle version: circle size = pathway count, color = -log10(median p)
  circle_df <- summary_layout(x_spacing = 0.78, y_expand = 0.74)
  p_circle <- ggplot(circle_df, aes(x = x_num, y = y_num)) +
    geom_point(data = circle_df %>% filter(pathway_count == 0),
               shape = 21, size = 1.2, fill = "#E5E5E5", color = "#BDBDBD", show.legend = FALSE) +
    geom_point(data = circle_df %>% filter(pathway_count > 0, is.finite(median_neglogp)),
               aes(size = pathway_count, fill = median_neglogp),
               shape = 21, color = "#52647A", stroke = 0.45) +
    scale_size_area(max_size = 10, limits = c(0, max_count), breaks = count_breaks,
      name = "Pathway count", guide = guide_legend(order = 2, direction = "vertical",
        title.position = "top", ncol = 1, override.aes = list(fill = "#A9B5D1"))) +
    scale_fill_gradient(low = "#E9EDF5", high = "#6F82AE", name = "-log10\n(median p)",
      guide = guide_colourbar(raster = FALSE, order = 1, direction = "vertical",
        title.position = "top", barwidth = grid::unit(4, "mm"), barheight = grid::unit(38, "mm"))) +
    summary_axes(circle_df, 0.78) +
    coord_fixed(ratio = 1, clip = "off") +
    labs(title = "Pathway category", x = NULL, y = NULL) +
    summary_theme +
    theme(panel.border = element_rect(fill = NA, color = "#444444", linewidth = 0.65))

  # Both overview plots use the same summary data, exported once; rows follow the plotted category order.
  write_total_and_parts(
    overall_summary_raw %>%
      arrange(match(TopLevel_Name, category_order), match(Group, groups_all)) %>%
      transmute(Category = TopLevel_Name, Comparison = Group, pathway_count,
                median_p_value, median_neg_log10_p = median_neglogp, min_p_value),
    NULL, file.path(overall_plot_dir, excel_name("reactome_category_summary_data")))
  save_plot(p_circle, file.path(overall_plot_dir, "reactome_category_summary_circle_vertical"),
            width = max(8, 0.78 * n_grp + 5.5),
            height = max(6.5, 0.31 * length(category_order) + 2.8))


  # 7. Molecular evidence and identity ------------------------------------------------
  # Goal: read the optional differential and abundance tables and build an ID -> display-name map.
  # All analysis is keyed by ID; names are only used for display.

  # 7.1 Differential results table
  # Row 1 needs one Name column, one ID column and a log2FC / p_value pair for every comparison
  # (the comparison name may come before or after the statistic). Statistics are read as given, not recomputed.
  read_ms_statistics_data <- function(sheets) {
    candidates <- purrr::keep(sheets, function(sh) {
      nm <- str_squish(as.character(unlist(read_sheet_header(sh,
        readxl::cell_limits(c(1L, 1L), c(1L, NA_integer_)))[1, ], use.names = FALSE)))
      !is.null(psr_identity_positions(nm)) && has_differential_headers(nm)
    })
    expected <- sheets[psr_sheet_key(sheets) %in% differential_sheet_keys]
    if (length(setdiff(expected, candidates))) warning(
      "Differential sheet(s) not recognized: ", paste(setdiff(expected, candidates), collapse = ", "),
      ". Row 1 needs one Name alias, one ID alias, and log2FC and p_value (or Pvalue) columns.",
      call. = FALSE)
    if (!length(candidates)) return(NULL)
    if (length(candidates) != 1L) {
      stop("Only one differential-analysis sheet is allowed; found: ", paste(candidates, collapse = ", "))
    }
    sh <- candidates[[1]]
    dat <- suppressMessages(readxl::read_excel(input_excel, sheet = sh,
      range = readxl::cell_limits(c(1L, 1L), c(NA_integer_, NA_integer_)),
      col_types = "text", .name_repair = "minimal"))
    nm <- str_squish(names(dat))
    # Drop formatted but empty columns (no header, no data) at the right of the table.
    blank_cols <- which(is.na(nm) | nm == "")
    blank_cols <- blank_cols[vapply(dat[blank_cols], function(col) all(is.na(col)), logical(1))]
    keep <- !seq_along(nm) %in% blank_cols
    dat <- dat[, keep, drop = FALSE]; nm <- nm[keep]
    if (anyNA(nm) || any(nm == "") || anyDuplicated(nm)) {
      stop("Missing or duplicate differential-analysis column names in row 1: ", sh)
    }
    identity_pos <- psr_identity_positions(nm)
    message("Differential-analysis sheet: ", sh, " | Name = ", nm[identity_pos["Name"]],
            " | ID = ", nm[identity_pos["ID"]])
    # The original Name / ID headers (e.g. "Gene name", "UniProt") tell what kind of identifier each is.
    identity_headers <- setNames(nm[identity_pos], names(identity_pos))
    nm[identity_pos] <- names(identity_pos)
    names(dat) <- nm
    list(data = dat, sheet = sh, identity_headers = identity_headers)
  }

  # 7.2 Abundance table
  # Row 1 holds the group of each sample, row 2 Name, ID (any order) and sample names, data from row 3.
  # When an ID appears more than once: identical values per sample are merged, conflicting ones become NA
  # (duplicate rows are not extra biological replicates).
  read_abundance_data <- function(sheets) {
    candidates <- purrr::keep(sheets, function(sh) {
      nm <- str_squish(as.character(unlist(read_sheet_header(sh, "A2:B2")[1, ], use.names = FALSE)))
      length(nm) == 2L && !is.null(psr_identity_positions(nm))
    })
    expected <- sheets[psr_sheet_key(sheets) %in% abundance_sheet_keys]
    if (length(setdiff(expected, candidates))) warning(
      "Abundance sheet(s) not recognized: ", paste(setdiff(expected, candidates), collapse = ", "),
      ". A2/B2 must contain one Name alias and one ID alias in either order.", call. = FALSE)
    if (!length(candidates)) return(NULL)
    if (length(candidates) != 1L) {
      stop("Only one abundance sheet is allowed; found: ", paste(candidates, collapse = ", "))
    }
    sh <- candidates[[1]]
    dat <- suppressMessages(readxl::read_excel(input_excel, sheet = sh,
      range = readxl::cell_limits(c(2L, 1L), c(NA_integer_, NA_integer_)),
      col_types = "text", .name_repair = "minimal"))
    col_names <- str_squish(names(dat))
    if (length(col_names) < 3L || anyNA(col_names) || any(col_names == "") || anyDuplicated(col_names)) {
      stop("Row 2 requires unique, non-empty identifiers and sample names: ", sh)
    }
    identity_pos <- psr_identity_positions(col_names[1:2])
    message("Abundance sheet: ", sh, " | Name = ", col_names[identity_pos["Name"]],
            " | ID = ", col_names[identity_pos["ID"]])
    identity_headers <- setNames(col_names[identity_pos], names(identity_pos))
    col_names[identity_pos] <- names(identity_pos)
    if (anyDuplicated(col_names)) stop("Sample names conflict with Name/ID in sheet: ", sh)
    names(dat) <- col_names
    sample_cols <- col_names[-c(1L, 2L)]

    group_row <- read_sheet_header(sh, readxl::cell_limits(c(1L, 1L), c(1L, length(col_names))))
    groups <- str_squish(as.character(unlist(group_row[1, ], use.names = FALSE)))[-c(1L, 2L)]
    if (length(groups) != length(sample_cols) || anyNA(groups) || any(groups == "")) {
      stop("Every sample column from C onward needs a group label directly above it in row 1: ", sh)
    }
    for (col in sample_cols) dat[[col]] <- psr_numeric(dat[[col]], paste(sh, col, sep = "::"))
    identity_data <- dat[, c("Name", "ID"), drop = FALSE]

    ids <- direct_normalize(dat$ID)
    for (key in unique(ids[!is.na(ids) & duplicated(ids)])) {
      ix <- which(ids == key)
      for (col in sample_cols) {
        vals <- unique(dat[[col]][ix][is.finite(dat[[col]][ix])])
        dat[[col]][ix] <- if (length(vals) == 1L) vals else NA_real_
      }
    }
    dat <- dat[!duplicated(ids) | is.na(ids), , drop = FALSE]

    sample_map <- tibble(sample_column = sample_cols, abundance_group = groups)
    message("Sample grouping read directly from the workbook (please verify labels):")
    print(sample_map, n = nrow(sample_map))
    list(data = dat, identity_data = identity_data, identity_headers = identity_headers,
         abundance_cols = sample_cols, sample_map = sample_map)
  }

  # 7.3 Molecule identity map
  # IDs are trimmed and upper-cased; missing-value spellings become NA.
  direct_normalize <- function(x) {
    x <- str_to_upper(str_squish(as.character(x)))
    x[x %in% c("", "NA", "N/A", "NAN", "NULL", "UNKNOWN", "UNMAPPED", "-", ".", "#N/A",
               "#DIV/0!", "#NUM!", "#VALUE!", "#REF!", "#NAME?", "#NULL!")] <- NA_character_
    x
  }

  # Collect (ID, Name) from the differential and abundance tables:
  #   ids     - all known IDs;
  #   aliases - name -> ID (names mapping to several IDs are not assigned);
  #   labels  - ID -> display name (first non-empty name from the differential table first).
  psr_identity_registry <- function(ms, abundance) {
    pairs <- bind_rows(lapply(list(ms, abundance), function(info) {
      if (is.null(info)) return(NULL)
      source <- if (!is.null(info$identity_data)) info$identity_data else info$data
      tibble(ID = direct_normalize(source$ID), Name = trimws(as.character(source$Name)))
    }))
    if (!nrow(pairs)) return(list(ids = character(), aliases = list(), labels = character()))
    pairs <- pairs[!is.na(pairs$ID), , drop = FALSE]
    pairs$Alias <- direct_normalize(pairs$Name)
    named <- pairs[!is.na(pairs$Alias), , drop = FALSE]
    aliases <- lapply(split(named$ID, named$Alias), unique)
    conflicts <- sum(lengths(aliases) > 1L)
    if (conflicts) message("Ambiguous Name -> ID aliases (not automatically assigned): ", conflicts)
    labels <- named[!duplicated(named$ID), , drop = FALSE]
    list(ids = unique(pairs$ID), aliases = aliases, labels = setNames(labels$Name, labels$ID))
  }

  # Resolve Reactome entities to known IDs: exact ID match first, then a unique name match;
  # anything else becomes "UNRESOLVED::<original>", used for link counts only, never scored.
  psr_resolve_pathway_ids <- function(x) {
    vapply(direct_normalize(x), function(k) {
      if (is.na(k)) return(NA_character_)
      if (k %in% psr_identity$ids) return(k)
      hit <- psr_identity$aliases[[k]]
      if (length(hit) == 1L) return(hit)
      paste0("UNRESOLVED::", k)
    }, character(1), USE.NAMES = FALSE)
  }

  # ID -> display name; unresolved entities show their original text, IDs without a name are NA.
  direct_plot_name <- function(ids) {
    keys <- direct_normalize(ids)
    labels <- unname(psr_identity$labels[keys])
    unresolved <- is.na(labels) & !is.na(keys) & startsWith(keys, "UNRESOLVED::")
    labels[unresolved] <- sub("^UNRESOLVED::", "", keys[unresolved])
    labels
  }

  ms_statistics_info <- read_ms_statistics_data(evidence_sheets)
  abundance_info <- read_abundance_data(evidence_sheets)
  psr_identity <- psr_identity_registry(ms_statistics_info, abundance_info)


  # 8. Molecule-level analysis --------------------------------------------------------
  # Goal: expand significant pathways to molecules, summarize molecule redundancy per category, and draw
  # a molecule detail figure per category (pathway coverage + log2FC/p + sample abundance + global rank).
  # Needs the differential table, the abundance table and entity lists in the pathway results; skipped otherwise.
  # Wrapped in a function so that it can stop early with return() when inputs are missing.
  run_molecular_analysis <- function() {
    if (is.null(ms_statistics_info) || is.null(abundance_info)) {
      message("Skipping molecular analysis: both differential results and abundance are required.")
      return(invisible(NULL))
    }
    if (all(is.na(reactome_category_result[[protein_col]]))) {
      message("Skipping molecular analysis: the pathway results lack matched entities.")
      return(invisible(NULL))
    }
    # Comparisons are keyed internally by their normalized form (e.g. "sen vs prol") to match the
    # differential headers; plots and tables show the original sheet names (comparison_names).
    comparisons <- normalize_group(groups_all)
    if (anyDuplicated(comparisons)) stop("Comparison sheet names are ambiguous after normalization.")
    comparison_names <- setNames(groups_all, comparisons)
    db_name <- "reactome"

    # 8.1 Significant pathways -> molecules
    # One row per category x comparison x pathway x molecule; molecule IDs are resolved to known IDs first.
    significant_pathways <- sig_pathways %>%
      transmute(database = db_name, Category = TopLevel_Name, Group = normalize_group(Group),
                Pathway, pathway_p_value = p_value, pathway_neg_log10_p = neg_log10_p, Proteins)
    pathway_protein_links <- significant_pathways %>%
      mutate(Protein = lapply(Proteins, function(x) sort(unique(str_to_upper(split_reactome_entities(x)))))) %>%
      select(-Proteins) %>%
      unnest_longer(Protein, keep_empty = FALSE) %>%
      mutate(Protein = psr_resolve_pathway_ids(Protein)) %>%
      filter(!is.na(Protein), Protein != "") %>%
      distinct(database, Category, Group, Pathway, Protein, .keep_all = TRUE) %>%
      arrange(Category, Group, Pathway, Protein)
    if (!nrow(pathway_protein_links)) {
      message("Skipping molecular analysis: no molecule identifiers in significant pathways.")
      return(invisible(NULL))
    }
    message("Reactome pathway identifiers resolved to verified IDs: ",
            sum(unique(pathway_protein_links$Protein) %in% psr_identity$ids), "/",
            n_distinct(pathway_protein_links$Protein))

    # 8.2 Category x comparison molecule summary heatmap
    # Each cell: significant pathway count (bottom bar), unique molecules (number) and
    # redundancy = 1 - unique molecules / molecule-pathway links (fill color).
    # High redundancy means the pathways share many molecules; it does not imply causal importance.
    protein_summary <- pathway_protein_links %>%
      group_by(database, Category, Group) %>%
      summarise(unique_protein_count = n_distinct(Protein),
                total_protein_count = n(),
                unique_percent = unique_protein_count / total_protein_count,
                protein_redundancy_ratio = 1 - unique_protein_count / total_protein_count,
                unique_protein = paste(sort(unique(Protein)), collapse = "; "),
                .groups = "drop")
    summary_observed <- significant_pathways %>%
      group_by(database, Category, Group) %>%
      summarise(pathway_count = n_distinct(Pathway), .groups = "drop") %>%
      left_join(protein_summary, by = c("database", "Category", "Group")) %>%
      mutate(unique_protein_count = replace_na(unique_protein_count, 0L),
             total_protein_count = replace_na(total_protein_count, 0L),
             protein_redundancy_ratio = replace_na(protein_redundancy_ratio, 0),
             unique_protein = replace_na(unique_protein, "")) %>%
      arrange(Category, Group)
    category_levels <- sort(unique(summary_observed$Category))
    summary_plot_data <- expand_grid(Category = category_levels, Group = comparisons) %>%
      left_join(summary_observed %>% select(-database), by = c("Category", "Group")) %>%
      mutate(database = db_name,
             pathway_count = replace_na(pathway_count, 0L),
             unique_protein_count = replace_na(unique_protein_count, 0L),
             total_protein_count = replace_na(total_protein_count, 0L),
             protein_redundancy_ratio = replace_na(protein_redundancy_ratio, 0),
             unique_protein = replace_na(unique_protein, ""))

    bar_max <- max(1, summary_observed$pathway_count)
    heat_df <- summary_plot_data %>%
      mutate(X = match(Group, comparisons),
             Y = match(Category, rev(category_levels)),
             Redundancy_Fill = if_else(pathway_count > 0, protein_redundancy_ratio, NA_real_),
             Text_Color = if_else(protein_redundancy_ratio >= .60, "white", "#52343A"),
             Bar_Start = X - .36, Bar_End = X - .36 + .72 * pathway_count / bar_max)
    heat_observed <- heat_df %>% filter(pathway_count > 0)
    # Comparisons that match after removing a trailing "N day(s)" form a time series; series are separated by white lines.
    n_comp <- length(comparisons)
    header_source <- sub("(?i)\\s+[0-9]+\\s*days?\\b.*$", "", comparisons, perl = TRUE)
    run_id <- if (n_comp == 1L) 1L else cumsum(c(TRUE, header_source[-1] != header_source[-n_comp]))
    boundaries <- tibble(X = seq_len(n_comp), Run = run_id) %>%
      group_by(Run) %>% summarise(X = max(X) + .5, .groups = "drop") %>% filter(X < n_comp)

    p_category_protein <- ggplot(heat_df, aes(X, Y)) +
      geom_tile(aes(fill = Redundancy_Fill), width = .96, height = .94, color = "white", linewidth = .45) +
      geom_segment(data = heat_observed, aes(x = Bar_Start, xend = X + .36, y = Y - .25, yend = Y - .25,
                                             color = Text_Color), linewidth = 1.5, alpha = .18) +
      geom_segment(data = heat_observed, aes(x = Bar_Start, xend = Bar_End, y = Y - .25, yend = Y - .25,
                                             color = Text_Color, alpha = "pathways"), linewidth = 1.5) +
      geom_text(data = heat_observed, aes(y = Y + .13, label = unique_protein_count, color = Text_Color)) +
      geom_vline(data = boundaries, aes(xintercept = X), color = "white", linewidth = 2) +
      scale_color_identity() +
      scale_alpha_manual(name = "Significant pathway count", values = c(pathways = 1),
        breaks = "pathways", labels = paste0("0 - ", bar_max),
        guide = guide_legend(order = 1, direction = "horizontal", title.position = "top", nrow = 1,
          override.aes = list(color = "#80565D", linewidth = 1.5), keywidth = grid::unit(22, "mm"))) +
      scale_fill_gradientn(colors = c("#F5EAEB", "#DCC2C6", "#BC9099", "#91616C", "#653F49"),
        limits = c(0, 1), oob = scales::squish, na.value = "#F1F1F2", name = "Protein redundancy ratio",
        breaks = c(0, .25, .5, .75, 1), labels = scales::percent_format(accuracy = 1),
        guide = guide_colorbar(raster = FALSE, order = 2, direction = "horizontal", title.position = "top",
          barwidth = grid::unit(65, "mm"), barheight = grid::unit(4, "mm"))) +
      scale_x_continuous(limits = c(.5, n_comp + .5), breaks = seq_len(n_comp),
                         labels = unname(comparison_names), expand = c(0, 0)) +
      scale_y_continuous(breaks = seq_along(category_levels),
                         labels = str_wrap(rev(category_levels), width = 36),
                         limits = c(.5, length(category_levels) + .5), expand = c(0, 0)) +
      labs(title = paste0(toupper(db_name), " CATEGORY-LEVEL PROTEIN SUMMARY"), x = NULL, y = NULL) +
      coord_cartesian(clip = "off") +
      theme_minimal(base_family = PLOT_FONT_FAMILY) +
      theme(panel.grid = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            legend.position = "bottom", legend.box = "horizontal", legend.direction = "horizontal",
            legend.box.just = "center", legend.spacing.x = grid::unit(18, "pt"),
            legend.margin = margin(10, 18, 10, 18), plot.margin = margin(12, 20, 24, 60))

    save_plot(p_category_protein,
              file.path(molecule_summary_dir, paste0(db_name, "_category_group_molecule_summary_plot")),
              width = max(11, .90 * n_comp + 6.0), height = max(6.0, .46 * length(category_levels) + 3.8))
    write_total_and_parts(
      summary_observed %>%
        arrange(Category, match(Group, comparisons)) %>%
        transmute(Category, Comparison = comparison_names[Group], pathway_count,
                  unique_protein_count, total_protein_count, protein_redundancy_ratio,
                  unique_proteins = unique_protein),
      NULL, file.path(molecule_summary_dir, excel_name("reactome_category_molecule_summary_data")))

    # 8.3 Long tables of differential results and abundance (one row per molecule x comparison / sample)
    # Differential comparison headers must match the comparison sheet names. When an ID has several rows,
    # prefer the row where log2FC and p are both valid, then the smallest p and largest |log2FC|;
    # log2FC and p always come from the same row.
    make_ms_statistics_long <- function(selected_proteins) {
      empty <- tibble(Protein = character(), Comparison = character(), log2FC = double(),
                      raw_p_value = double(), effect_source_column = character(),
                      p_source_column = character())
      dat <- ms_statistics_info$data
      ids <- direct_normalize(dat$ID)
      if (!is.null(selected_proteins)) ids[!ids %in% direct_normalize(selected_proteins)] <- NA_character_
      dat <- dat[!is.na(ids), , drop = FALSE]; ids <- ids[!is.na(ids)]
      if (!length(ids)) return(empty)
      headers <- psr_differential_headers(names(dat))
      effect_pos <- grep("^log2FC_", headers, ignore.case = TRUE)
      p_pos <- grep("^p_value_", headers, ignore.case = TRUE)
      effect_groups <- normalize_group(sub("^log2FC_", "", headers[effect_pos], ignore.case = TRUE))
      p_groups <- normalize_group(sub("^p_value_", "", headers[p_pos], ignore.case = TRUE))
      if (anyDuplicated(effect_groups) || anyDuplicated(p_groups) || !setequal(effect_groups, p_groups)) {
        stop("Each comparison needs exactly one log2FC column and one p_value column.")
      }
      if (any(!effect_groups %in% comparisons)) {
        stop("Differential comparison headers do not match comparison sheet names: ",
             paste(setdiff(effect_groups, comparisons), collapse = ", "))
      }
      purrr::map_dfr(seq_along(effect_pos), function(i) {
        effect_col <- names(dat)[effect_pos[i]]
        p_col <- names(dat)[p_pos[match(effect_groups[i], p_groups)]]
        tibble(Protein = ids, Comparison = effect_groups[i],
               log2FC = psr_numeric(dat[[effect_col]], effect_col),
               raw_p_value = psr_molecular_p_value(dat[[p_col]], p_col),
               effect_source_column = effect_col, p_source_column = p_col)
      }) %>%
        group_by(Protein, Comparison) %>%
        arrange(desc(is.finite(log2FC) & is.finite(raw_p_value)), raw_p_value, desc(abs(log2FC)),
                .by_group = TRUE) %>%
        slice_head(n = 1L) %>%
        ungroup()
    }

    # Abundance of the given molecules (one row per molecule x sample); molecules missing from the table stay as NA rows.
    make_abundance_long <- function(selected_proteins) {
      keys <- unique(direct_normalize(selected_proteins)); keys <- keys[!is.na(keys)]
      if (!length(keys)) return(tibble(Protein = character(), abundance_group = character(),
        abundance_group_norm = character(), sample_column = character(), Abundance = double()))
      dat <- abundance_info$data
      ids <- direct_normalize(dat$ID)
      rows <- match(keys, ids)
      rows[startsWith(keys, "UNRESOLVED::")] <- NA_integer_
      dat[rows, , drop = FALSE] %>%
        mutate(matched_selected_protein = keys) %>%
        separate_rows(matched_selected_protein, sep = "\\s*;\\s*") %>%
        mutate(Protein = str_to_upper(str_squish(matched_selected_protein))) %>%
        select(Protein, all_of(abundance_info$abundance_cols)) %>%
        pivot_longer(all_of(abundance_info$abundance_cols), names_to = "sample_column",
                     values_to = "Abundance") %>%
        left_join(abundance_info$sample_map, by = "sample_column") %>%
        mutate(abundance_group_norm = normalize_group(abundance_group)) %>%
        select(Protein, abundance_group, abundance_group_norm, sample_column, Abundance) %>%
        distinct()
    }

    # 8.4 Global abundance rank
    # All IDs of the abundance table (not only candidates) are ranked by median abundance, highest first; ties take
    # the minimum rank. IDs without valid abundance are not ranked. all_plot_fraction is the 0-1 position on the rank curve.
    all_abundance_ids <- sort(unique(stats::na.omit(direct_normalize(abundance_info$data$ID))))
    global_abundance_rank_table <- make_abundance_long(all_abundance_ids) %>%
      filter(is.finite(Abundance)) %>%
      group_by(Protein) %>%
      summarise(median_abundance = median(Abundance), .groups = "drop") %>%
      mutate(all_abundance_rank = min_rank(desc(median_abundance)), all_protein_total = n()) %>%
      arrange(all_abundance_rank, Protein) %>%
      mutate(all_plot_order = row_number(),
             all_plot_fraction = if_else(all_protein_total > 1L,
               (all_plot_order - 1) / pmax(all_protein_total - 1, 1), 0.5))

    # 8.5 Molecule detail data per category
    # Rows: molecules with a display name linked to significant pathways of the category; columns: comparisons.
    # Pathway coverage = significant pathways containing the molecule / significant pathways of the category in that comparison.
    category_molecule_data <- function(category_name) {
      link_detail <- pathway_protein_links %>%
        filter(Category == category_name) %>%
        transmute(Protein, Comparison = Group, Pathway) %>%
        distinct()
      links <- link_detail %>%
        group_by(Protein, Comparison) %>%
        summarise(pathways_recovered = n_distinct(Pathway), .groups = "drop") %>%
        left_join(link_detail %>% group_by(Comparison) %>%
                    summarise(total_category_pathways = n_distinct(Pathway), .groups = "drop"),
                  by = "Comparison") %>%
        mutate(pathway_recovery = pathways_recovered / total_category_pathways)
      protein_levels <- sort(unique(links$Protein))
      protein_levels <- protein_levels[!is.na(direct_plot_name(protein_levels))]
      if (!length(protein_levels)) return(NULL)

      bubble_data <- expand_grid(Protein = protein_levels, Comparison = comparisons) %>%
        left_join(links %>%
                    left_join(make_ms_statistics_long(protein_levels), by = c("Protein", "Comparison")) %>%
                    mutate(protein_present = TRUE),
                  by = c("Protein", "Comparison")) %>%
        mutate(protein_present = replace_na(protein_present, FALSE),
               p_significance = case_when(is.na(raw_p_value) ~ "NA",
                                          raw_p_value < 0.0001 ~ "****",
                                          raw_p_value < 0.001 ~ "***",
                                          raw_p_value < 0.01 ~ "**",
                                          raw_p_value < 0.05 ~ "*",
                                          TRUE ~ ""))
      present_n <- sum(bubble_data$protein_present)
      matched_n <- sum(bubble_data$protein_present & is.finite(bubble_data$log2FC))
      message("FC coverage [", category_name, "]: ", matched_n, "/", present_n)
      if (matched_n < present_n) warning("Missing log2FC for ", present_n - matched_n,
        " observed entries in ", category_name, "; these entries remain gray (missing data).", call. = FALSE)
      finite_fc <- abs(bubble_data$log2FC[is.finite(bubble_data$log2FC)])
      list(bubble_data = bubble_data, protein_levels = protein_levels,
           abundance_data = make_abundance_long(protein_levels),
           fc_limit = if (length(finite_fc) && max(finite_fc) > 0) max(finite_fc) else 1)
    }

    # 8.6 Molecule detail figure (one page)
    # Left: pathway coverage bars, colored by log2FC, stars for the differential p-value;
    # middle: sample abundance per group (points) and group mean (line);
    # right: the molecule's position on the global abundance rank curve; legend notes at the bottom.
    # Multi-page categories share one log2FC color range, so colors are comparable across pages.
    plot_category_molecules <- function(category_name, data, page_proteins) {
      protein_levels <- page_proteins
      protein_axis_labels <- setNames(direct_plot_name(protein_levels), protein_levels)
      fc_limit <- data$fc_limit
      n_cmp <- length(comparisons)

      bubble <- data$bubble_data %>%
        filter(Protein %in% protein_levels) %>%
        mutate(Protein = factor(Protein, levels = rev(protein_levels)),
               Comparison = factor(Comparison, levels = comparisons),
               x_num = as.numeric(Comparison), y_num = as.numeric(Protein),
               bar_xmin = x_num - 0.43,
               bar_xmax = ifelse(protein_present, bar_xmin + 0.76 * replace_na(pathway_recovery, 0), bar_xmin))
      p_bubble <- ggplot(bubble, aes(x = x_num, y = y_num)) +
        geom_rect(data = bubble %>% filter(protein_present),
                  aes(xmin = bar_xmin, xmax = bar_xmax, ymin = y_num - 0.28, ymax = y_num + 0.28, fill = log2FC),
                  inherit.aes = FALSE, color = "#777777", linewidth = 0.25, alpha = 0.97) +
        geom_text(data = bubble %>% filter(protein_present, p_significance != ""),
                  aes(x = bar_xmax + 0.015, y = y_num, label = p_significance),
                  inherit.aes = FALSE, hjust = 0, vjust = 0.5) +
        scale_x_continuous(breaks = seq_len(n_cmp), labels = str_wrap(unname(comparison_names), width = 18),
                           limits = c(0.5, n_cmp + 0.62), expand = expansion(mult = 0)) +
        scale_y_continuous(breaks = seq_along(protein_levels),
                           labels = unname(protein_axis_labels[rev(protein_levels)]),
                           limits = c(0.5, length(protein_levels) + 0.5), expand = expansion(mult = 0)) +
        scale_fill_gradient2(name = expression(log[2] * FC), low = "#356AA0", mid = "white", high = "#C94343",
                             midpoint = 0, limits = c(-fc_limit, fc_limit), oob = scales::squish,
                             na.value = "#BDBDBD", guide = guide_colorbar(raster = FALSE)) +
        labs(title = str_wrap("Protein pathway recovery and fold change", width = 24), x = NULL, y = NULL) +
        theme_bw(base_size = 10, base_family = PLOT_FONT_FAMILY) +
        theme(panel.grid = element_blank(),
              panel.border = element_rect(color = "#555555", linewidth = 0.5),
              axis.text.x = element_text(angle = 25, hjust = 1),
              legend.position = "none")

      # y axis runs from 0 (or the minimum) to 3% above the maximum, with ticks at 25%/50%/75%.
      y_limits <- function(x) {
        values <- x[is.finite(x)]
        if (!length(values)) return(c(0, 1))
        lower <- min(0, values); span <- max(values) - lower
        if (span <= 0) return(c(lower, lower + 1))
        c(lower, max(values) + 0.03 * span)
      }
      y_breaks <- function(limits) {
        if (any(!is.finite(limits)) || diff(limits) <= 0) return(numeric())
        limits[1] + diff(limits) / 1.03 * c(0.25, 0.50, 0.75)
      }
      number_labels <- scales::label_number(big.mark = ",", trim = TRUE)

      abundance_long <- data$abundance_data %>%
        filter(Protein %in% protein_levels) %>%
        mutate(Protein = factor(Protein, levels = protein_levels),
               abundance_group = factor(abundance_group,
                                        levels = unique(abundance_info$sample_map$abundance_group)))
      abundance_points <- abundance_long %>% filter(!is.na(abundance_group), is.finite(Abundance))
      abundance_means <- abundance_points %>%
        group_by(Protein, abundance_group) %>%
        summarise(mean_abundance = mean(Abundance), .groups = "drop")
      p_abundance <- ggplot(abundance_long, aes(x = abundance_group, y = Abundance)) +
        # Fixed jitter seed: the same data always give the same figure, whatever ran before.
        geom_point(data = abundance_points, aes(color = abundance_group),
                   position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.25, alpha = 0.82,
                   na.rm = TRUE, show.legend = FALSE) +
        geom_crossbar(data = abundance_means,
                      aes(x = abundance_group, y = mean_abundance, ymin = mean_abundance,
                          ymax = mean_abundance, group = abundance_group),
                      inherit.aes = FALSE, width = 0.55, linewidth = 0.45, color = "black", na.rm = TRUE) +
        facet_grid(rows = vars(Protein), scales = "free_y", switch = "y", drop = FALSE,
                   labeller = labeller(Protein = protein_axis_labels)) +
        scale_color_brewer(palette = "Dark2") +
        scale_y_continuous(limits = y_limits, breaks = y_breaks, labels = number_labels,
                           minor_breaks = NULL, expand = expansion(mult = 0, add = 0)) +
        labs(title = str_wrap("Raw abundance across all original groups", width = 25), x = NULL,
             y = "Abundance") +
        theme_bw(base_size = 9, base_family = PLOT_FONT_FAMILY) +
        theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
              panel.spacing = grid::unit(0.10, "lines"),
              strip.background = element_rect(fill = "#F1F1F1", color = "#D0D0D0"),
              strip.text.y = element_blank(), strip.background.y = element_blank(),
              axis.text.x = element_text(angle = 35, hjust = 1))

      # The background curve (median abundance rank of all IDs) has no facet variable, so it is drawn in every facet.
      rank_curve <- global_abundance_rank_table %>% arrange(all_plot_order)
      rank_axis_limits <- y_limits(rank_curve$median_abundance)
      rank_highlights <- global_abundance_rank_table %>%
        filter(Protein %in% protein_levels) %>%
        mutate(facet_protein = factor(Protein, levels = protein_levels),
               rank_label = paste0("All ", all_abundance_rank, "/", all_protein_total))
      p_rank <- ggplot(rank_curve, aes(x = all_plot_fraction, y = median_abundance)) +
        geom_line(color = "#6F8FAF", linewidth = 0.50, alpha = 0.95, na.rm = TRUE) +
        geom_point(data = rank_highlights, color = "#E07A5F", size = 1.7, na.rm = TRUE) +
        geom_text(data = rank_highlights, aes(x = 1.02, y = Inf, label = rank_label),
                  hjust = 1, vjust = 1.15) +
        facet_grid(rows = vars(facet_protein), scales = "free_y", drop = FALSE) +
        scale_x_continuous(limits = c(0, 1.03), breaks = c(0, 0.5, 1),
                           labels = c("0% (Top)", "50%", "100% (Bottom)"), expand = expansion(mult = 0)) +
        scale_y_continuous(limits = rank_axis_limits, breaks = y_breaks(rank_axis_limits),
                           labels = number_labels, minor_breaks = NULL,
                           expand = expansion(mult = 0, add = 0)) +
        labs(title = str_wrap("Median abundance rank", width = 20),
             x = "Abundance order percentile", y = "Median abundance") +
        theme_bw(base_size = 8.5, base_family = PLOT_FONT_FAMILY) +
        theme(panel.grid.minor = element_blank(),
              panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.25),
              panel.spacing = grid::unit(0.10, "lines"),
              strip.text.y = element_blank(), strip.background.y = element_blank(),
              legend.position = "none")

      coverage_key <- tibble(xmin = c(0.14, 0.17, 0.21), coverage = c(0.25, 0.5, 1)) %>%
        mutate(xmax = xmin + 0.025 * coverage)
      fc_key <- tibble(x = seq(0.455, 0.565, length.out = 256),
                       fc = seq(-fc_limit, fc_limit, length.out = 256))
      fc_tick_key <- tibble(x = c(0.455, 0.510, 0.565),
                            label = format(signif(c(-fc_limit, 0, fc_limit), 2), trim = TRUE))
      p_footer <- ggplot() +
        geom_rect(data = coverage_key, aes(xmin = xmin, xmax = xmax, ymin = 0.40, ymax = 0.68),
                  fill = "#A0A0A0", color = NA) +
        annotate("text", x = 0.25, y = 0.54, hjust = 0, vjust = 0.5, lineheight = 1.1,
                 label = "Length = pathway coverage\nk / N significant pathways") +
        geom_tile(data = fc_key, aes(x = x, y = 0.54, fill = fc), width = 0.110 / 255 * 1.02, height = 0.24) +
        scale_fill_gradient2(low = "#356AA0", mid = "white", high = "#C94343",
                             midpoint = 0, limits = c(-fc_limit, fc_limit), guide = "none") +
        annotate("text", x = 0.45, y = 0.54, label = "log2FC", hjust = 1) +
        geom_text(data = fc_tick_key, aes(x = x, y = 0.28, label = label)) +
        annotate("text", x = 0.65, y = 0.54, hjust = 0,
                 label = "* p < 0.05; ** p < 0.01; *** p < 0.001; **** p < 0.0001") +
        scale_x_continuous(breaks = NULL, name = NULL) +
        scale_y_continuous(breaks = NULL, name = NULL) +
        coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
        theme_void(base_size = 14, base_family = PLOT_FONT_FAMILY) +
        theme(legend.position = "none", plot.margin = margin(0, 14, 0, 14))

      p_bubble + p_abundance + p_rank + p_footer +
        patchwork::plot_layout(design = "ABC\nDDD", widths = c(2.0, 2.25, 1.60),
                               heights = c(max(5, length(protein_levels) + 1.5), 1.4), guides = "keep") +
        patchwork::plot_annotation(title = paste0(str_to_title(db_name), " \u2014 ", category_name))
    }

    # 8.7 Export the molecule detail figures and data
    # One figure per category (multi-page categories also get a combined PDF); all categories go into one PDF.
    # The data go into one workbook: All, then one sheet per category. Each row is one plotted
    # molecule x comparison cell (only cells where the molecule is linked to a significant pathway), with
    # the molecule's median abundance and global rank. Sample abundance is the input table itself and is not re-exported.
    if (!nrow(global_abundance_rank_table)) {
      warning("Molecule detail plots skipped: no valid abundance measurements available.")
    } else {
      detail_rows <- list()
      detail_pdfs <- character()
      for (category_name in sort(unique(pathway_protein_links$Category))) {
        message("Plotting molecule details: ", category_name)
        data <- category_molecule_data(category_name)
        if (is.null(data)) next
        output_base <- file.path(molecule_detail_dir,
                                 paste0(db_name, "_", safe_filename(category_name), "_molecule_detailed"))
        pages <- split(data$protein_levels,
                       ceiling(seq_along(data$protein_levels) / PROTEIN_DETAIL_ROWS_PER_PAGE))
        page_pdfs <- character()
        for (page_index in seq_along(pages)) {
          page_base <- if (length(pages) == 1L) output_base else
            paste0(output_base, "_page_", sprintf("%03d", page_index))
          save_plot(plot_category_molecules(category_name, data, pages[[page_index]]), page_base,
                    width = max(15, 3.0 * length(comparisons) + 7),
                    height = max(6.5, 0.78 * length(pages[[page_index]]) + 3.2))
          page_pdfs <- c(page_pdfs, paste0(page_base, ".pdf"))
        }
        if (length(pages) > 1L && "pdf" %in% FIGURE_FORMATS) qpdf::pdf_combine(page_pdfs, paste0(output_base, ".pdf"))
        detail_pdfs <- c(detail_pdfs, paste0(output_base, ".pdf"))
        detail_rows[[category_name]] <- data$bubble_data %>%
          filter(protein_present) %>%
          left_join(global_abundance_rank_table, by = "Protein") %>%
          transmute(Category = category_name, Protein, Name = direct_plot_name(Protein),
                    Comparison = comparison_names[Comparison], pathways_recovered,
                    total_category_pathways, pathway_recovery, log2FC, p_value = raw_p_value,
                    p_significance, median_abundance, abundance_rank = all_abundance_rank,
                    abundance_rank_total = all_protein_total)
      }
      if (length(detail_pdfs)) {
        if ("pdf" %in% FIGURE_FORMATS) qpdf::pdf_combine(detail_pdfs, file.path(molecule_detail_dir, "reactome_molecule_detailed_all.pdf"))
        write_total_and_parts(bind_rows(detail_rows), "Category",
                              file.path(molecule_detail_dir, excel_name("reactome_molecule_detailed_data")))
      }
    }


    # 9. Candidate molecule scoring ------------------------------------------------------
    # Goal: within each comparison, score and rank the known molecules of the significant pathways:
    #   FinalScore = wE * E + wS * S + wA * A + wP * P   (weights from SCORE_WEIGHTS, maximum 100)
    #   E effect size : |log2FC| / 95% quantile of |log2FC| in the comparison (capped at 1)
    #   S significance: -log10(p) / 4 (capped at 1, i.e. p <= 0.0001 scores 1)
    #   A abundance   : global abundance rank scaled to 0-1, higher abundance closer to 1
    #   P pathway representation: category enrichment strength x the molecule's coverage in it (best category)
    # If E, S or A is missing there is no total score (no imputation) and no rank.

    # Convert x to a descending 0-1 rank score (largest 1, smallest 0, ties share a score).
    rank01_desc <- function(x) {
      ok <- is.finite(x)
      out <- rep(0, length(x))
      if (sum(ok) == 1) out[ok] <- 1
      if (sum(ok) > 1) out[ok] <- (sum(ok) - min_rank(desc(x[ok]))) / (sum(ok) - 1)
      out
    }

    # 9.1 Candidate pool: molecules of significant pathways that resolve to known IDs
    candidate_links <- pathway_protein_links %>%
      filter(Protein %in% psr_identity$ids) %>%
      transmute(Category, Comparison = Group, Pathway, Protein)
    if (!nrow(candidate_links)) {
      message("Skipping candidate scoring: no pathway-linked IDs could be uniquely resolved.")
      return(invisible(NULL))
    }
    candidate_proteins <- sort(unique(candidate_links$Protein))

    # 9.2 Pathway representation P
    # CategoryScore = (D_rank x S_rank x P_rank)^(1/3), each ranked among categories of the same comparison:
    #   D: pathways of the category in the results / pathways of the category in any comparison's results
    #   S: fraction of significant pathways in the category; P: median -log10(p) of its significant pathways.
    # Molecule score in a category = sqrt(CategoryScore x rank score of the molecule's coverage in the category),
    # coverage = significant pathways containing the molecule / significant pathways of the category; P is the best category.
    all_pathways <- reactome_category_result %>%
      transmute(Category = as.character(TopLevel_Name), Comparison = normalize_group(group_name),
                Pathway = as.character(`Pathway name`), p_value = `Entities pValue`,
                neg_log10_p = -log10(pmax(p_value, .Machine$double.xmin))) %>%
      filter(!is.na(Category), Category != "", !is.na(Pathway), Pathway != "",
             is.finite(neg_log10_p))
    category_evidence <- all_pathways %>%
      distinct(Category, Comparison, Pathway, .keep_all = TRUE) %>%
      group_by(Category, Comparison) %>%
      summarise(N_detected = n_distinct(Pathway),
                N_significant = n_distinct(Pathway[p_value < reactome_pathway_p_cutoff]),
                Median_neg_log10_p = if_else(any(p_value < reactome_pathway_p_cutoff),
                  median(neg_log10_p[p_value < reactome_pathway_p_cutoff]), 0),
                .groups = "drop") %>%
      left_join(all_pathways %>% distinct(Category, Pathway) %>% count(Category, name = "N_tree"),
                by = "Category") %>%
      mutate(D = if_else(N_tree > 0, N_detected / N_tree, 0),
             S_category = if_else(N_detected > 0, N_significant / N_detected, 0)) %>%
      group_by(Comparison) %>%
      mutate(D_rank = rank01_desc(D), S_rank = rank01_desc(S_category),
             P_rank = rank01_desc(Median_neg_log10_p),
             CategoryScore = (D_rank * S_rank * P_rank)^(1 / 3)) %>%
      ungroup()

    protein_category_scores <- candidate_links %>%
      count(Category, Comparison, Protein, name = "k_protein_pathways") %>%
      left_join(category_evidence, by = c("Category", "Comparison")) %>%
      mutate(Coverage = if_else(N_significant > 0, k_protein_pathways / N_significant, 0)) %>%
      group_by(Category, Comparison) %>%
      mutate(ProteinCoverageRank = rank01_desc(Coverage),
             P_category = sqrt(CategoryScore * ProteinCoverageRank)) %>%
      ungroup()
    # For each molecule x comparison keep the category with the highest P_category.
    protein_P <- protein_category_scores %>%
      group_by(Protein, Comparison) %>%
      arrange(desc(P_category), Category, .by_group = TRUE) %>%
      summarise(P_representation = first(P_category),
                Matched_Pathway_Count = sum(k_protein_pathways),
                P_best_category = first(Category), P_k_pathways = first(k_protein_pathways),
                P_N_significant = first(N_significant), P_coverage = first(Coverage),
                P_coverage_rank = first(ProteinCoverageRank), P_D_rank = first(D_rank),
                P_S_rank = first(S_rank), P_pathway_rank = first(P_rank),
                P_category_score = first(CategoryScore), .groups = "drop")

    # 9.3 Effect size E and significance S
    # The 95% quantile uses all molecules of the comparison with valid log2FC and p (not only candidates);
    # if the quantile is 0, only molecules with log2FC = 0 get E = 0, the rest are NA.
    ms_all <- make_ms_statistics_long(NULL)
    comparison_q95 <- ms_all %>%
      filter(is.finite(log2FC), is.finite(raw_p_value)) %>%
      group_by(Comparison) %>%
      summarise(Q95_abs_log2FC = quantile(abs(log2FC), FC_CAP_QUANTILE, names = FALSE), .groups = "drop")
    candidate_ms <- ms_all %>%
      filter(Protein %in% candidate_proteins) %>%
      transmute(Protein, Comparison, log2FC, P_value = raw_p_value) %>%
      left_join(comparison_q95, by = "Comparison") %>%
      mutate(E = case_when(!is.finite(log2FC) | !is.finite(P_value) ~ NA_real_,
                           Q95_abs_log2FC > 0 ~ pmin(abs(log2FC), Q95_abs_log2FC) / Q95_abs_log2FC,
                           Q95_abs_log2FC == 0 & log2FC == 0 ~ 0,
                           TRUE ~ NA_real_),
             S = pmin(-log10(P_value), P_SCORE_CAP) / P_SCORE_CAP)

    # 9.4 Abundance A = (N - rank) / (N - 1); A = 1 when only one ID has abundance.
    candidate_abundance <- global_abundance_rank_table %>%
      filter(Protein %in% candidate_proteins) %>%
      transmute(Protein, Median_abundance = median_abundance, Abundance_rank = all_abundance_rank,
                Abundance_rank_total = all_protein_total,
                A = if_else(all_protein_total > 1,
                            (all_protein_total - all_abundance_rank) / (all_protein_total - 1), 1))

    # 9.5 Total score and rank
    # Only molecules linked to a significant pathway in the comparison and with valid E/S/A get a score (Score_Complete);
    # ranks run from high to low within each comparison, ties share a rank.
    candidate_scores <- expand_grid(Protein = candidate_proteins, Comparison = comparisons) %>%
      left_join(candidate_ms, by = c("Protein", "Comparison")) %>%
      left_join(candidate_abundance, by = "Protein") %>%
      left_join(protein_P, by = c("Protein", "Comparison")) %>%
      mutate(P_representation = replace_na(P_representation, 0),
             E_contribution = SCORE_WEIGHTS[["E"]] * E, S_contribution = SCORE_WEIGHTS[["S"]] * S,
             A_contribution = SCORE_WEIGHTS[["A"]] * A,
             P_contribution = SCORE_WEIGHTS[["P"]] * P_representation,
             Score_Complete = replace_na(Matched_Pathway_Count > 0, FALSE) &
               is.finite(E) & is.finite(S) & is.finite(A),
             FinalScore = if_else(Score_Complete,
                                  E_contribution + S_contribution + A_contribution + P_contribution,
                                  NA_real_),
             Name = direct_plot_name(Protein)) %>%
      group_by(Comparison) %>%
      mutate(Score_Rank = if_else(Score_Complete, min_rank(desc(FinalScore)), NA_integer_)) %>%
      ungroup()
    message("Candidates with complete scores: ",
            paste0(comparison_names[comparisons], " = ",
                   tapply(candidate_scores$Score_Complete, candidate_scores$Comparison, sum)[comparisons],
                   collapse = "; "))
    # Hand the scoring inputs to the web app (does nothing in a desktop run).
    export_for_web(list(
      output_dir = output_dir,
      comparisons = tibble(Comparison = comparisons, Label = unname(comparison_names[comparisons])),
      identity_tables = list(ms_statistics_info, abundance_info),
      normalize_id = direct_normalize, display_name = direct_plot_name,
      differential = ms_all %>% transmute(Protein, Comparison, log2FC, P_value = raw_p_value),
      q95 = comparison_q95,
      abundance_long = make_abundance_long,
      abundance_rank = global_abundance_rank_table,
      scores = candidate_scores %>%
        transmute(Protein, Comparison, E, S, A, P_representation, FinalScore, Score_Complete,
                  Linked = replace_na(Matched_Pathway_Count > 0, FALSE)),
      links = candidate_links %>% mutate(Database = db_name, .before = 1),
      significant = significant_pathways %>%
        transmute(Database = database, Category, Comparison = Group, Pathway, z = NA_real_),
      category_evidence = category_evidence %>% mutate(Database = db_name, .before = 1),
      protein_category = protein_category_scores %>% mutate(Database = db_name, .before = 1),
      figures = function(database, category) c(
        pathway_overall = file.path(overall_plot_dir, "reactome_category_summary_plot.png"),
        pathway_circle = file.path(overall_plot_dir, "reactome_category_summary_circle_vertical.png"),
        pathway_category = file.path(plot_dir, paste0("reactome_", safe_filename(category), "_bar.png")),
        protein_overall = file.path(molecule_summary_dir, "reactome_category_group_molecule_summary_plot.png"),
        protein_category = file.path(molecule_detail_dir,
                                     paste0("reactome_", safe_filename(category), "_molecule_detailed.png")),
        protein_candidates = file.path(candidate_score_dir, paste0(TOP_LABEL, "_Union_Clustered_Optimal.png"))),
      settings = list(p_cutoff = reactome_pathway_p_cutoff, top_n = CANDIDATE_TOP_N,
                      min_abs_log2fc = CANDIDATE_MIN_ABS_LOG2FC, max_p = CANDIDATE_MAX_P,
                      score_weights = SCORE_WEIGHTS, p_score_cap = P_SCORE_CAP)))
    if (!any(candidate_scores$Score_Complete)) {
      message("Skipping candidate outputs: no complete E/S/A/P scores.")
      return(invisible(NULL))
    }

    # 9.6 Top N per comparison
    # Needs a complete score and a display name; |log2FC| and p must pass the Top-N filters (none by default).
    top_each_comparison <- candidate_scores %>%
      filter(Score_Complete, !is.na(Name), abs(log2FC) >= CANDIDATE_MIN_ABS_LOG2FC,
             CANDIDATE_MAX_P >= 1 | P_value < CANDIDATE_MAX_P) %>%
      group_by(Comparison) %>%
      arrange(desc(FinalScore), P_value, desc(abs(log2FC)), Protein, .by_group = TRUE) %>%
      slice_head(n = CANDIDATE_TOP_N) %>%
      mutate(Top_Rank = row_number()) %>%
      ungroup()
    top_proteins <- top_each_comparison %>%
      arrange(match(Comparison, comparisons), Top_Rank, Protein) %>%
      distinct(Protein, .keep_all = TRUE) %>%
      select(Protein, Name)
    if (!nrow(top_proteins)) {
      message("Skipping the ", TOP_LABEL, " heatmap and tables: no candidate passes the Top-N filters.")
      return(invisible(NULL))
    }

    # 9.7 Heatmap of the union of the top N
    # Columns are comparisons (input order), rows are molecules. Cell score = E/S/A contributions + P contribution
    # (P contribution is 0 without a significant pathway link in that comparison); missing cells are grey.
    # Row order: Ward clustering, then the leaf order minimizing the sum of distances between adjacent rows;
    # missing values are replaced by the row mean for clustering only, never in the displayed values.
    heatmap_data <- expand_grid(Protein = top_proteins$Protein, Comparison = comparisons) %>%
      left_join(candidate_scores %>%
                  transmute(Protein, Comparison,
                            Heatmap_score = E_contribution + S_contribution + A_contribution + P_contribution),
                by = c("Protein", "Comparison"))
    score_matrix <- matrix(heatmap_data$Heatmap_score, nrow = nrow(top_proteins), byrow = TRUE,
                           dimnames = list(top_proteins$Protein, comparisons))
    for (i in seq_len(nrow(score_matrix))) {
      ok <- is.finite(score_matrix[i, ])
      if (!any(ok)) stop("No complete score for candidate protein: ", rownames(score_matrix)[i])
      score_matrix[i, !ok] <- mean(score_matrix[i, ok])
    }
    optimal_ward_order <- function(x) {
      if (nrow(x) < 2L) return(1L)
      dd <- as.matrix(stats::dist(x, method = "euclidean"))
      hc <- stats::hclust(stats::as.dist(dd), method = "ward.D2")
      # Merge subtrees bottom-up: each subtree keeps the shortest path for each pair of end leaves; both joins are tried.
      solve_node <- function(node) {
        if (node < 0L) return(list(list(path = -node, cost = 0)))
        left <- solve_node(hc$merge[node, 1]); right <- solve_node(hc$merge[node, 2])
        best <- list()
        for (l in left) for (r in right) {
          path <- c(l$path, r$path)
          cost <- l$cost + r$cost + dd[tail(l$path, 1), r$path[1]]
          for (cand in list(path, rev(path))) {
            key <- paste(cand[1], tail(cand, 1), sep = ":")
            if (is.null(best[[key]]) || cost < best[[key]]$cost) best[[key]] <- list(path = cand, cost = cost)
          }
        }
        best
      }
      states <- solve_node(nrow(hc$merge))
      states[[which.min(vapply(states, function(z) z$cost, numeric(1)))]]$path
    }
    row_order <- rownames(score_matrix)[optimal_ward_order(score_matrix)]
    heatmap_plot_data <- heatmap_data %>%
      mutate(Protein = factor(Protein, levels = rev(row_order)),
             Comparison = factor(Comparison, levels = comparisons),
             Score_Label = if_else(is.finite(Heatmap_score), sprintf("%.1f", Heatmap_score), ""),
             Text_Color = if_else(is.finite(Heatmap_score) & Heatmap_score >= 72, "white", "#203d30"))
    p_candidate <- ggplot(heatmap_plot_data, aes(Comparison, Protein, fill = Heatmap_score)) +
      geom_tile(color = "white", linewidth = .35) +
      geom_text(aes(label = Score_Label, color = Text_Color)) +
      scale_color_identity() +
      scale_fill_gradientn(colors = grDevices::colorRampPalette(
                             c("#f2f8ed", "#acd3a1", "#508f55", "#064326"), space = "rgb")(256),
                           limits = c(0, 100), oob = scales::squish, na.value = "#e7ebed",
                           name = "FinalScore", guide = guide_colorbar(raster = FALSE)) +
      scale_y_discrete(labels = setNames(top_proteins$Name, top_proteins$Protein), position = "right") +
      scale_x_discrete(labels = comparison_names) +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_family = PLOT_FONT_FAMILY) +
      theme(panel.grid = element_blank(), axis.ticks = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            legend.position = "right", plot.margin = margin(12, 24, 40, 100))
    save_plot(p_candidate, file.path(candidate_score_dir, paste0(TOP_LABEL, "_Union_Clustered_Optimal")),
              width = max(12, .70 * length(comparisons) + 6),
              height = max(8, .30 * nrow(top_proteins) + 3))

    # 9.8 Export the scores
    # All: every candidate of every comparison (sorted by comparison and rank); then one sheet per comparison;
    # Top N: scores of the top-N union in each comparison (the heatmap data, in heatmap row order); Scoring_Parameters: formulas.
    pathway_annotation <- candidate_links %>%
      group_by(Protein, Comparison) %>%
      summarise(Categories = paste(sort(unique(Category)), collapse = "; "),
                Pathway_Count = n_distinct(Pathway),
                Pathways = paste(sort(unique(Pathway)), collapse = "; "), .groups = "drop")
    score_export <- candidate_scores %>%
      left_join(pathway_annotation, by = c("Protein", "Comparison")) %>%
      arrange(match(Comparison, comparisons), Score_Rank, Protein) %>%
      transmute(Comparison = comparison_names[Comparison], Score_Rank, Protein, Name, FinalScore,
                Score_Complete, E_contribution, S_contribution, A_contribution, P_contribution,
                E, S, A, P = P_representation, log2FC, P_value, Q95_abs_log2FC,
                Median_abundance, Abundance_rank, Abundance_rank_total,
                P_best_category, P_k_pathways, P_N_significant, P_coverage, P_coverage_rank,
                P_D_rank, P_S_rank, P_pathway_rank, P_category_score,
                Categories, Pathway_Count, Pathways)
    top_export <- heatmap_data %>%
      mutate(Comparison = paste0("Score_", comparison_names[Comparison])) %>%
      pivot_wider(names_from = Comparison, values_from = Heatmap_score) %>%
      left_join(top_proteins, by = "Protein") %>%
      left_join(top_each_comparison %>%
                  group_by(Protein) %>%
                  summarise(Top_in = paste0(comparison_names[Comparison], " #", Top_Rank, collapse = "; "),
                            .groups = "drop"),
                by = "Protein") %>%
      relocate(Name, Top_in, .after = Protein) %>%
      arrange(match(Protein, row_order))
    scoring_parameters <- tibble(
      Component = c("FinalScore", "E", "S", "A", "P", "CategoryScore", "P_coverage",
                    "P_coverage_rank", "Score_Complete", "Score_Rank", paste(TOP_LABEL, "heatmap score")),
      Formula = c(
        paste0("E_contribution + S_contribution + A_contribution + P_contribution = ",
               paste0(signif(SCORE_WEIGHTS, 6), "*", names(SCORE_WEIGHTS), collapse = " + "), " (maximum 100)"),
        "min(|log2FC|, Q95_abs_log2FC) / Q95_abs_log2FC; Q95 from all IDs with valid log2FC and p (0 <= p <= 1) in that comparison",
        paste0("min(-log10(P_value), ", P_SCORE_CAP, ") / ", P_SCORE_CAP, "; p = 0 gives S = 1; p < 0, p > 1 and missing values are NA"),
        "(Abundance_rank_total - Abundance_rank) / (Abundance_rank_total - 1); global descending rank of median abundance",
        "max over matched categories of sqrt(CategoryScore * P_coverage_rank); 0 without a significant pathway link",
        "(D_rank * S_rank * P_rank)^(1/3), ranked among categories within the comparison",
        "pathways linked to the molecule in the category / significant pathways in the category",
        "descending 0-1 rank of P_coverage within the category",
        "linked to a significant pathway in the comparison and finite E, S and A",
        "within-comparison descending rank of FinalScore; ties share a rank",
        "E/S/A contributions + P contribution; shown even when the molecule has no significant pathway link in that comparison (P = 0)"))
    dir.create(candidate_score_dir, recursive = TRUE, showWarnings = FALSE)
    output_excel <- file.path(candidate_score_dir, excel_name("Candidate_Molecule_Prioritization_Results"))
    write_total_and_parts(score_export, "Comparison", output_excel, part_order = groups_all,
                          extra = setNames(list(top_export, scoring_parameters), c(TOP_LABEL, "Scoring_Parameters")))
    message("Candidate scoring workbook saved: ", output_excel)
  }

  run_molecular_analysis()
}


# 10. Run every selected input type ---------------------------------------------
# Each input type runs independently: if one fails (e.g. Reactome is unreachable in gene mode),
# the other still runs, and the failure is reported at the end.
failed_modes <- character()
for (mode in input_modes) {
  ok <- tryCatch({
    run_reactome_pipeline(mode)
    TRUE
  }, error = function(e) {
    message("\nAnalysis failed for input type '", mode, "': ", conditionMessage(e))
    FALSE
  })
  if (ok) message("\nAnalysis complete for input type '", mode, "': ",
                  file.path(input_dir, paste0("reactome_R_output_", mode)))
  else failed_modes <- c(failed_modes, mode)
}
if (length(failed_modes)) {
  stop("Analysis failed for input type(s): ", paste(failed_modes, collapse = ", "), call. = FALSE)
}
message("All analyses complete: ", paste(input_modes, collapse = ", "))
