# Run a PathwayStageR workflow on the bundled example data.
#
# Usage (from the repository folder):
#   Rscript run_example.R ipa                # IPA example
#   Rscript run_example.R reactome_pathway   # Reactome website results example (offline)
#   Rscript run_example.R reactome_gene      # Reactome identifiers example (needs internet)
#
# The example workbook and its reference file are copied to example_run/<workflow>/ and the
# analysis script writes its output folder there. Run install_packages.R first.

args <- commandArgs(trailingOnly = TRUE)
workflows <- list(
  ipa = list(script = "PathwayStageR_IPA.R", input = "Input_IPA.xlsx",
             reference = "IPA_category_tree.docx", mode = NULL),
  reactome_pathway = list(script = "PathwayStageR_Reactome.R", input = "Input_Reactome_pathway.xlsx",
                          reference = "Reactome_category_tree.csv", mode = "pathway"),
  reactome_gene = list(script = "PathwayStageR_Reactome.R", input = "Input_Reactome_protein_or_gene.xlsx",
                       reference = "Reactome_category_tree.csv", mode = "gene")
)
if (length(args) != 1L || !args[1] %in% names(workflows)) {
  stop("Choose one workflow: ", paste(names(workflows), collapse = ", "), call. = FALSE)
}
workflow <- workflows[[args[1]]]

# The repository folder is the folder holding this file.
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
repo_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()

run_dir <- file.path(repo_dir, "example_run", args[1])
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
copied <- file.copy(c(file.path(repo_dir, "example_data", workflow$input),
                      file.path(repo_dir, "reference_data", workflow$reference)),
                    run_dir, overwrite = TRUE)
if (!all(copied)) stop("Could not copy the example input files to ", run_dir, call. = FALSE)

Sys.setenv(PATHWAYSTAGER_INPUT_DIR = normalizePath(run_dir))
if (!is.null(workflow$mode)) Sys.setenv(PATHWAYSTAGER_INPUT_MODE = workflow$mode)

message("Running ", workflow$script, " on ", workflow$input, " in ", run_dir)
status <- system2(file.path(R.home("bin"), "Rscript"),
                  shQuote(file.path(repo_dir, "pipeline_scripts", workflow$script)))
if (!identical(status, 0L)) stop("The analysis script stopped with status ", status, call. = FALSE)
message("Done. Results are in ", run_dir)
