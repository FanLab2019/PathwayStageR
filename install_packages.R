required_packages <- c(
  "callr", "base64enc",
  "shiny", "bslib", "ggplot2", "DT", "zip",
  "magick", "png", "ragg",
  "readxl", "readr", "dplyr", "stringr", "purrr", "tidyr",
  "openxlsx", "scales", "patchwork", "svglite",
  "officer", "stringdist", "tibble", "qpdf",
  "httr", "jsonlite", "ggforce", "showtext", "sysfonts", "systemfonts"
)

missing <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  install.packages(missing, dependencies = TRUE)
}
message("All required packages are installed.")
