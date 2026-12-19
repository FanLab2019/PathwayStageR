# Select actual exported image files, including paginated detailed plots.
web_existing_figure <- function(path) {
  base <- sub("\\.(png|svg|pdf)$","",path,ignore.case=TRUE)
  candidates <- c(paste0(base,c(".png",".svg")),
    paste0(base,c("_page_001.png","_page_001.svg")))
  # Export pagination can start after page 1 if that page has no usable labels.
  if (dir.exists(dirname(base))) {
    entries <- sort(list.files(dirname(base),full.names=TRUE))
    prefix <- paste0(basename(base),"_page_")
    candidates <- c(candidates,entries[startsWith(basename(entries),prefix) &
      grepl("\\.(png|svg)$",entries,ignore.case=TRUE)])
  }
  candidates <- unique(candidates[file.exists(candidates)])
  candidates <- candidates[is.finite(file.info(candidates)$size) & file.info(candidates)$size>0]
  if(length(candidates)) candidates[1] else NA_character_
}
