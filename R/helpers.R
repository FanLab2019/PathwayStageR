copy_uploaded_files <- function(uploaded_files, input_dir) {
  for (i in seq_len(nrow(uploaded_files))) {
    file.copy(
      from = uploaded_files$datapath[i],
      to = file.path(input_dir, uploaded_files$name[i]),
      overwrite = TRUE
    )
  }
}

# The analysis scripts read one .xlsx workbook (an old-format .xls cannot be read under a .xlsx name).
validate_uploaded_files <- function(files) {
  if (length(files) != 1L || tolower(tools::file_ext(files)) != "xlsx") {
    stop("Upload one Excel workbook in .xlsx format (save an .xls file as .xlsx first).")
  }
  invisible(TRUE)
}

# Embed image bytes so local Viewer / reverse-proxy prefixes cannot break URLs.
web_image_uri <- function(path) {
  if (length(path)!=1L || is.na(path) || !file.exists(path)) stop("Preview image file is missing.")
  size <- file.info(path)$size
  if (!is.finite(size) || size<=0) stop("Preview image file is empty.")
  ext <- tolower(tools::file_ext(path))
  mime <- switch(ext,png="image/png",svg="image/svg+xml",jpg="image/jpeg",jpeg="image/jpeg",NULL)
  if (is.null(mime)) stop("Unsupported preview image format: ",ext)
  if (ext=="png") {
    con <- file(path,"rb"); on.exit(close(con),add=TRUE)
    signature <- readBin(con,"raw",n=8)
    if (!identical(signature,as.raw(c(137,80,78,71,13,10,26,10)))) stop("Preview PNG header is invalid.")
  }
  base64enc::dataURI(file=path,mime=mime)
}

grouped_score_weights <- function(molecular) {
  if (!is.numeric(molecular) || length(molecular) != 1L ||
      !is.finite(molecular) || molecular < 0 || molecular > 100) {
    stop("Enter a molecular evidence weight from 0 to 100%.", call. = FALSE)
  }
  split_weight <- molecular / 3
  c(E = split_weight, S = split_weight, A = split_weight, P = 100 - molecular)
}

individual_score_weights <- function(e, s, a) {
  weights <- c(E = e, S = s, A = a)
  if (!is.numeric(weights) || !identical(names(weights), c("E", "S", "A")) ||
      any(!is.finite(weights) | weights < 0 | weights > 100)) {
    stop("Enter a weight from 0 to 100% for E, S and A.", call. = FALSE)
  }
  total <- sum(weights)
  if (total > 100 + 1e-8) {
    stop("E, S and A cannot add to more than 100%.", call. = FALSE)
  }
  validate_score_weights(c(weights, P = max(0, 100 - total)))
}

default_score_weights <- function() grouped_score_weights(50)

validate_score_weights <- function(weights) {
  components <- names(default_score_weights())
  if (!is.numeric(weights) || length(weights) != 4L || !identical(names(weights), components) ||
      any(!is.finite(weights) | weights < 0 | weights > 100)) {
    stop("Enter a weight from 0 to 100% for each of E, S, A and P.", call. = FALSE)
  }
  total <- sum(weights)
  if (abs(total - 100) > 1e-8) {
    stop(paste0("The four weights must add to 100%. Current total: ", format(total, trim = TRUE), "%."),
         call. = FALSE)
  }
  weights * (100 / total)
}

saved_score_weights <- function(parameters) {
  if (!is.null(parameters$score_weights_pct)) return(parameters$score_weights_pct)
  # Bundles from older versions had a single molecular weight, or used 50 by default.
  molecular <- parameters$molecular_weight_pct
  if (is.null(molecular)) molecular <- 50
  grouped_score_weights(molecular)
}
