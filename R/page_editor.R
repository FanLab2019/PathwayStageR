page_edits_path <- function(app_dir) file.path(app_dir, "page_edits.json")

read_page_edits <- function(app_dir) {
  file <- page_edits_path(app_dir)
  if (!file.exists(file)) return("{}")
  paste(readLines(file, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

save_page_edits <- function(value, app_dir) {
  if (!is.character(value) || length(value) != 1L || is.na(value) ||
      nchar(value, type = "bytes") > 12 * 1024^2 ||
      !startsWith(trimws(value), "{") || !jsonlite::validate(value)) {
    stop("The page edits could not be saved. Try using smaller images.", call. = FALSE)
  }
  staged <- tempfile(".page_edits_", tmpdir = app_dir)
  on.exit(unlink(staged), add = TRUE)
  writeLines(enc2utf8(value), staged, useBytes = TRUE)
  if (!file.rename(staged, page_edits_path(app_dir))) {
    stop("The app folder needs to be writable.", call. = FALSE)
  }
}
