# Complete query overview: no Top-N filtering and no score/rank changes.
query_heatmap_data <- function(bundle, result) {
  ids <- unique(as.character(result$ids))
  comparisons <- unique(as.character(bundle$comparisons))
  if (!length(ids)) stop("No matched proteins to display.")
  if (!length(comparisons)) stop("No comparisons available.")
  scores <- as.data.frame(result$scores)
  required <- c("Protein", "Comparison", "FinalScore")
  if (!all(required %in% names(scores))) stop("Final score data are unavailable.")
  # A row key remains the original ID; duplicate display names remain separate rows.
  labels <- vapply(ids, function(id) {
    values <- if ("Name" %in% names(scores)) as.character(scores$Name[scores$Protein == id]) else character()
    values <- values[!is.na(values) & nzchar(trimws(values))]
    if (length(values)) values[1] else "Name unavailable"
  }, character(1))
  grid <- expand.grid(Protein=ids, Comparison=comparisons, stringsAsFactors=FALSE)
  key <- function(id, comparison) paste(id, comparison, sep="\r")
  source_keys <- key(scores$Protein, scores$Comparison)
  if (anyDuplicated(source_keys)) stop("Duplicate protein/comparison score rows; cannot select a score safely.")
  grid$FinalScore <- suppressWarnings(as.numeric(scores$FinalScore[match(
    key(grid$Protein,grid$Comparison),source_keys)]))
  grid$FinalScore[!is.finite(grid$FinalScore)] <- NA_real_
  grid$Label <- ifelse(is.na(grid$FinalScore), "", formatC(grid$FinalScore,format="f",digits=1))
  grid$Protein <- factor(grid$Protein,levels=rev(ids))
  grid$Comparison <- factor(grid$Comparison,levels=comparisons)
  list(data=grid,labels=stats::setNames(labels,ids),ids=ids,comparisons=comparisons)
}
query_heatmap_plot <- function(bundle,result) {
  prepared <- query_heatmap_data(bundle,result)
  ggplot2::ggplot(prepared$data,ggplot2::aes(x=Comparison,y=Protein)) +
    ggplot2::geom_tile(ggplot2::aes(fill=FinalScore),color="white",linewidth=.35) +
    ggplot2::geom_text(ggplot2::aes(label=Label),color="black",size=3,fontface="bold",na.rm=TRUE) +
    ggplot2::scale_fill_gradientn(colors=c("#F1F8E9","#C5E1B5","#83B879","#477F4D"),
      limits=c(0,100),oob=scales::squish,na.value="#E5E7EB",name="Final score",
      breaks=c(0,25,50,75,100),guide=ggplot2::guide_colorbar(raster=FALSE)) +
    ggplot2::scale_y_discrete(position="right",labels=prepared$labels,drop=FALSE) +
    ggplot2::scale_x_discrete(drop=FALSE) +
    ggplot2::coord_fixed(clip="off") +
    ggplot2::labs(title="QUERIED PROTEINS",x=NULL,y=NULL) +
    ggplot2::theme_minimal(base_size=11,base_family="sans") +
    ggplot2::theme(panel.grid=ggplot2::element_blank(),axis.ticks=ggplot2::element_blank(),
      axis.text=ggplot2::element_text(color="black",face="bold"),
      axis.text.x=ggplot2::element_text(angle=55,hjust=1,vjust=1),
      axis.text.y=ggplot2::element_text(hjust=0),
      plot.title=ggplot2::element_text(face="bold",hjust=.5),
      legend.position="right",legend.text=ggplot2::element_text(color="black"),
      legend.title=ggplot2::element_text(color="black",face="bold"),
      plot.margin=ggplot2::margin(12,18,12,12))
}
query_heatmap_size <- function(bundle,result) {
  # Full vector canvas grows with the complete query; browser scrolls instead of shrinking rows.
  c(width=max(6,.46*length(unique(bundle$comparisons))+3.8),
    height=max(3,.34*length(unique(result$ids))+2.2))
}
export_query_heatmap <- function(bundle,result,path,format=c("svg","pdf","png")) {
  format <- match.arg(format)
  dimensions <- query_heatmap_size(bundle,result)
  plot <- query_heatmap_plot(bundle,result)
  if (format=="png") {
    dpi <- min(300,12000/max(dimensions),sqrt(32000000/prod(dimensions)))
    open_web_png_device(path,dimensions[["width"]],dimensions[["height"]],dpi=dpi)
    device_id <- grDevices::dev.cur()
    on.exit(grDevices::dev.off(which=device_id),add=TRUE)
    print(plot)
    return(invisible(path))
  }
  device <- if(format=="svg") editable_svg_device else grDevices::pdf
  ggplot2::ggsave(path,plot=plot,device=device,width=dimensions[["width"]],
    height=dimensions[["height"]],units="in",limitsize=FALSE,bg="white")
  invisible(path)
}
