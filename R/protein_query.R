normalize_query <- function(x) {
  x <- toupper(trimws(gsub("[[:space:]]+", " ", as.character(x))))
  sub("^(ENS[A-Z]*[GTP][0-9]+)\\.[0-9]+$", "\\1", x)
}
parse_protein_query <- function(text) {
  # Do not split spaces: protein names can contain several words.
  q <- trimws(unlist(strsplit(paste(text, collapse = "\n"), "[\r\n,;]+")))
  unique(q[!is.na(q) & nzchar(q)])
}
read_query_upload <- function(upload) {
  if (is.null(upload)) return(character())
  if (upload$size > 2 * 1024^2) stop("The query list must be smaller than 2 MB.")
  ext <- tolower(tools::file_ext(upload$name))
  if (ext == "txt") return(readLines(upload$datapath, warn = FALSE))
  if (ext %in% c("csv", "tsv")) {
    d <- utils::read.table(upload$datapath, header = FALSE,
      sep = if (ext == "csv") "," else "\t", quote = "\"", comment.char = "",
      stringsAsFactors = FALSE, fill = TRUE)
    q <- as.character(d[[1]])
    if (length(q) && normalize_query(q[1]) %in% c("ID", "NAME", "GENE", "PROTEIN", "GENE ID", "PROTEIN ID")) q <- q[-1]
    return(q)
  }
  stop("Use a TXT, CSV or TSV query list (first column).")
}
resolve_protein_query <- function(bundle, text) {
  q <- parse_protein_query(text)
  if (!length(q)) stop("Enter at least one name or identifier.")
  if (length(q) > 1000L) stop("Submit at most 1,000 names or IDs per query.")
  a <- unique(bundle$aliases)
  a$Alias <- normalize_query(a$Alias)
  details <- lapply(q, function(term) {
    ids <- unique(a$Protein[!is.na(a$Alias) & a$Alias == normalize_query(term)])
    data.frame(Query = term, Status = if (!length(ids)) "Not found" else if (length(ids) > 1) "Ambiguous: all exact matches shown" else "Matched",
      Protein = if (length(ids)) ids else NA_character_, stringsAsFactors = FALSE)
  })
  matches <- do.call(rbind, details)
  ids <- unique(stats::na.omit(matches$Protein))
  scores <- bundle$scores[bundle$scores$Protein %in% ids, , drop = FALSE]
  scores <- scores[order(match(scores$Protein, ids), match(scores$Comparison, bundle$comparisons)), , drop = FALSE]
  list(matches = matches, ids = ids, scores = scores)
}
prepare_query_rank_data <- function(ranks) {
  ranks <- as.data.frame(ranks)
  if (!nrow(ranks)) return(data.frame(Protein=character(), median_abundance=double(),
    all_abundance_rank=integer(), all_protein_total=integer(), all_plot_order=integer(), all_plot_fraction=double()))
  required <- c("Protein", "median_abundance")
  if (!all(required %in% names(ranks))) stop("Rank data are missing: ", paste(setdiff(required,names(ranks)),collapse=", "))
  ranks <- ranks[is.finite(ranks$median_abundance) & !is.na(ranks$Protein), , drop=FALSE]
  ranks <- ranks[order(-ranks$median_abundance, as.character(ranks$Protein)), , drop=FALSE]
  n <- nrow(ranks)
  if (!"all_abundance_rank" %in% names(ranks)) ranks$all_abundance_rank <- rank(-ranks$median_abundance,ties.method="min")
  if (!"all_protein_total" %in% names(ranks)) ranks$all_protein_total <- rep(n,n)
  # Display positions are independent of score/rank values and include ties.
  ranks$all_plot_order <- seq_len(n)
  ranks$all_plot_fraction <- if (n > 1L) (seq_len(n)-1)/(n-1) else rep(.5,n)
  ranks
}

query_plot <- function(bundle, result, proteins = result$ids, show_values = FALSE, as_components = FALSE) {
  if (!length(proteins)) stop("No input names or IDs matched the uploaded data.")
  d <- result$scores[result$scores$Protein %in% proteins,,drop=FALSE]
  keys <- paste(d$Protein,d$Comparison,sep="\r")
  if (anyDuplicated(keys)) stop("Duplicate protein/comparison rows in query data.")
  labels <- vapply(proteins,function(id) {
    nm <- unique(d$Name[d$Protein==id & !is.na(d$Name) & nzchar(d$Name)])
    if(length(nm)) nm[1] else "Name unavailable"
  },character(1)); names(labels) <- proteins
  font_size <- 14
  fmt <- function(x) ifelse(is.finite(x),formatC(x,digits=3,format="g"),"NA")
  three_breaks <- function(limits) {
    limits <- limits[is.finite(limits)]
    if (!length(limits)) return(numeric())
    maximum <- max(limits)
    if (maximum <= 0) return(unique(limits))
    maximum*c(.25,.5,.75)
  }
  common <- ggplot2::theme_bw(base_size=font_size,base_family="sans") +
    ggplot2::theme(text=ggplot2::element_text(color="black"),
      axis.text=ggplot2::element_text(size=font_size,color="black"),
      axis.text.x=ggplot2::element_text(angle=25,hjust=1),
      panel.grid=ggplot2::element_blank(),panel.border=ggplot2::element_rect(color="#555555",linewidth=.5),
      plot.title=ggplot2::element_text(size=font_size,color="black"),
      panel.spacing=grid::unit(.10,"lines"),strip.text.y=ggplot2::element_blank(),
      strip.background=ggplot2::element_blank(),legend.position="none")
  d$X <- match(d$Comparison,bundle$comparisons)
  d$Y <- match(d$Protein,rev(proteins))
  if (!"Pathway_Recovery" %in% names(d)) d$Pathway_Recovery <- NA_real_
  d$Present <- is.finite(d$Pathway_Recovery) & d$Pathway_Recovery>0
  d$Bar_End <- d$X-.43+.76*ifelse(d$Present,d$Pathway_Recovery,0)
  d$Stars <- ifelse(!is.finite(d$P_value)|d$P_value<=0,"",ifelse(d$P_value<.0001,"****",
    ifelse(d$P_value<.001,"***",ifelse(d$P_value<.01,"**",ifelse(d$P_value<.05,"*","")))))
  # One color scale for all pages of this query, matching category-wide source scaling.
  finite_fc <- abs(result$scores$log2FC[is.finite(result$scores$log2FC)])
  fc_limit <- if(length(finite_fc)) max(finite_fc) else 1
  if(!is.finite(fc_limit)||fc_limit==0) fc_limit <- 1
  p_fc <- ggplot2::ggplot(d,ggplot2::aes(X,Y)) +
    ggplot2::geom_rect(data=d[d$Present,,drop=FALSE],
      ggplot2::aes(xmin=X-.43,xmax=Bar_End,ymin=Y-.28,ymax=Y+.28,fill=log2FC),
      color="#777777",linewidth=.25,alpha=.97) +
    ggplot2::geom_text(data=d[d$Present & nzchar(d$Stars),,drop=FALSE],
      ggplot2::aes(x=Bar_End+.015,label=Stars),hjust=0,size=font_size/(72.27/25.4),color="black") +
    ggplot2::scale_x_continuous(breaks=seq_along(bundle$comparisons),labels=bundle$comparisons,
      limits=c(.5,length(bundle$comparisons)+.62),expand=ggplot2::expansion(mult=0)) +
    ggplot2::scale_y_continuous(breaks=seq_along(proteins),labels=unname(labels[rev(proteins)]),
      limits=c(.5,length(proteins)+.5),expand=ggplot2::expansion(mult=0)) +
    ggplot2::scale_fill_gradient2(low="#356AA0",mid="white",high="#C94343",midpoint=0,
      limits=c(-fc_limit,fc_limit),oob=scales::squish,na.value="#BDBDBD", guide=ggplot2::guide_colorbar(raster=FALSE)) +
    ggplot2::labs(title="Protein pathway recovery and fold change",x=NULL,y=NULL)+common
  abundance <- bundle$abundance[bundle$abundance$Protein %in% proteins,,drop=FALSE]
  abundance$Protein <- factor(abundance$Protein,levels=proteins)
  groups <- unique(as.character(bundle$abundance$abundance_group))
  groups <- groups[!is.na(groups) & nzchar(trimws(groups))]
  abundance$abundance_group <- factor(abundance$abundance_group,levels=groups)
  abundance <- abundance[is.finite(abundance$Abundance)&!is.na(abundance$abundance_group),,drop=FALSE]
  means <- if(nrow(abundance)) stats::aggregate(Abundance~Protein+abundance_group,abundance,mean) else abundance
  # Retain every selected protein facet even when abundance is unavailable.
  placeholder <- data.frame(Protein=factor(proteins,levels=proteins),
    abundance_group=factor(rep(if(length(groups)) groups[1] else NA_character_,length(proteins)),levels=groups),Abundance=NA_real_)
  p_abundance <- ggplot2::ggplot(rbind(abundance[,c("Protein","abundance_group","Abundance")],placeholder),
      ggplot2::aes(abundance_group,Abundance)) +
    ggplot2::geom_point(data=abundance,ggplot2::aes(color=abundance_group),
      position=ggplot2::position_jitter(width=.12,height=0,seed=1),size=1.25,alpha=.82,na.rm=TRUE,show.legend=FALSE) +
    ggplot2::geom_crossbar(data=means,ggplot2::aes(y=Abundance,ymin=Abundance,ymax=Abundance,group=abundance_group),
      width=.55,linewidth=.45,color="black",na.rm=TRUE) +
    ggplot2::facet_grid(Protein~.,scales="free_y",drop=FALSE) +
    ggplot2::scale_y_continuous(breaks=three_breaks,labels=function(x) format(signif(x,3),trim=TRUE),minor_breaks=NULL) +
    ggplot2::scale_color_manual(values=stats::setNames(grDevices::hcl.colors(max(1L,length(groups)), "Dark 3")[seq_along(groups)],groups),drop=FALSE) +
    ggplot2::labs(title="Raw abundance across all original groups",x=NULL,y="Abundance")+common +
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=35,hjust=1))
  if (!nrow(abundance)) p_abundance <- p_abundance + ggplot2::geom_text(data=placeholder,
    ggplot2::aes(x=1,y=0,label="No abundance data"),inherit.aes=FALSE,size=3,color="black")
  ranks <- prepare_query_rank_data(bundle$ranks)
  uses_log <- FALSE  # Display original abundance values on every query page.
  ranks$Plot_Abundance <- if(uses_log) log10(ranks$median_abundance) else ranks$median_abundance
  ranks$Fraction <- ranks$all_plot_fraction
  selected <- ranks[ranks$Protein %in% proteins,,drop=FALSE]
  background <- merge(data.frame(Facet=factor(proteins,levels=proteins)),ranks,by=NULL)
  selected$Facet <- factor(selected$Protein,levels=proteins)
  if (!nrow(background)) background <- data.frame(
    Facet=factor(proteins,levels=proteins),Fraction=NA_real_,Plot_Abundance=NA_real_)
  p_rank <- ggplot2::ggplot(background,ggplot2::aes(Fraction,Plot_Abundance)) +
    ggplot2::geom_line(color="#6F8FAF",linewidth=.5,alpha=.95,na.rm=TRUE) +
    ggplot2::geom_point(data=selected,color="#E07A5F",size=1.7,na.rm=TRUE) +
    ggplot2::facet_grid(Facet~.,scales="free_y",drop=FALSE) +
    ggplot2::scale_y_continuous(breaks=three_breaks,labels=function(x) format(signif(x,3),trim=TRUE),minor_breaks=NULL) +
    ggplot2::scale_x_continuous(limits=c(0,1.03),breaks=c(0,.5,1),labels=c("Top","50%","Bottom"),expand=ggplot2::expansion(mult=0)) +
    ggplot2::labs(title="Median abundance rank",x=NULL,y=if(uses_log) "log10 median abundance" else "Median abundance")+common +
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=0,hjust=.5),
      panel.grid.major=ggplot2::element_line(color="#EBEBEB",linewidth=.25))
  coverage_key <- data.frame(xmin=c(.14,.17,.21),coverage=c(.25,.5,1))
  coverage_key$xmax <- coverage_key$xmin+.025*coverage_key$coverage
  fc_key <- data.frame(x=seq(.455,.565,length.out=256),fc=seq(-fc_limit,fc_limit,length.out=256))
  ticks <- data.frame(x=c(.455,.510,.565),label=format(signif(c(-fc_limit,0,fc_limit),2),trim=TRUE))
  footer <- ggplot2::ggplot()+
    ggplot2::geom_rect(data=coverage_key,ggplot2::aes(xmin=xmin,xmax=xmax,ymin=.40,ymax=.68),fill="#A0A0A0",color=NA)+
    ggplot2::annotate("text",x=.25,y=.54,hjust=0,label="Length = pathway coverage\nk / N significant pathways",size=font_size/(72.27/25.4),color="black")+
    ggplot2::geom_tile(data=fc_key,ggplot2::aes(x=x,y=.54,fill=fc),width=.110/255*1.02,height=.24)+
    ggplot2::scale_fill_gradient2(low="#356AA0",mid="white",high="#C94343",midpoint=0,limits=c(-fc_limit,fc_limit),guide="none")+
    ggplot2::annotate("text",x=.45,y=.54,label="log2FC",hjust=1,size=font_size/(72.27/25.4),color="black")+
    ggplot2::geom_text(data=ticks,ggplot2::aes(x=x,y=.28,label=label),size=font_size/(72.27/25.4),color="black")+
    ggplot2::annotate("text",x=.65,y=.54,hjust=0,label="* p < 0.05; ** p < 0.01; *** p < 0.001; **** p < 0.0001",size=font_size/(72.27/25.4),color="black")+
    ggplot2::coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand=FALSE,clip="off")+
    ggplot2::theme_void()+ggplot2::theme(plot.margin=ggplot2::margin(0,14,0,14))
  title <- if(length(result$ids)==1L) unname(labels[1]) else "Protein query"
  if(as_components) return(list(plots=list(p_fc,p_abundance,p_rank),footer=footer,title=title))
  patchwork::wrap_plots(p_fc,p_abundance,p_rank,footer,design="ABC\nDDD",widths=c(2,2.25,1.60),heights=c(max(5,length(proteins)+1.5),1.4))+
    patchwork::plot_annotation(title=title)
}

query_page_slice <- function(ids, page, page_size = 12L) {
  pages <- max(1L, ceiling(length(ids) / page_size))
  page <- suppressWarnings(as.integer(page))
  if (length(page) != 1L || is.na(page)) page <- 1L
  page <- max(1L, min(page, pages))
  first <- (page - 1L) * page_size + 1L
  chosen <- if (length(ids)) ids[seq.int(first, min(length(ids), page * page_size))] else character()
  list(page = page, pages = pages, ids = chosen)
}

# Draw independent ggplot grobs: no Shiny/patchwork coordinate-map conversion.
draw_query_figure <- function(bundle, result, ids, show_values = FALSE) {
  components <- query_plot(bundle, result, ids, show_values, as_components = TRUE)
  grobs <- lapply(components$plots, ggplot2::ggplotGrob)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 3,
    widths = grid::unit(c(2.0,2.25,1.60), "null"),
    heights = grid::unit.c(grid::unit(.45, "in"), grid::unit(1, "null"), grid::unit(1.4, "in")))))
  on.exit(grid::popViewport(), add = TRUE)
  grid::grid.text(components$title,gp=grid::gpar(fontsize=14,fontface="bold"),
    vp=grid::viewport(layout.pos.row=1,layout.pos.col=1:3))
  # Align panel rows across the independent ggplot grobs, without coordinate-map conversion.
  for(i in seq_along(grobs)) {
    panel <- grepl("^panel",grobs[[i]]$layout$name)
    rows <- unique(grobs[[i]]$layout$t[panel])
    if(length(rows)) grobs[[i]]$heights[rows] <- grid::unit(rep(1,length(rows)),"null")
  }
  for (i in seq_along(grobs)) {
    grid::pushViewport(grid::viewport(layout.pos.row=2,layout.pos.col=i))
    grid::grid.draw(grobs[[i]])
    grid::popViewport()
  }
  grid::pushViewport(grid::viewport(layout.pos.row=3,layout.pos.col=1:3))
  grid::grid.draw(ggplot2::ggplotGrob(components$footer))
  grid::popViewport()
}

export_query_png <- function(bundle, result, ids, path) {
  width <- max(24, 1.5 * length(bundle$comparisons) + 12)
  height <- max(5.5, 1.0 * length(ids) + 3)
  dpi <- min(300, 10000 / max(width, height), sqrt(24000000 / (width * height)))
  open_web_png_device(path,width=width,height=height,dpi=dpi)
  device <- grDevices::dev.cur()
  on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(which=device), add=TRUE)
  grDevices::dev.set(device)
  draw_query_figure(bundle, result, ids, show_values = FALSE)
  grDevices::dev.off(which=device)
  invisible(path)
}


query_identifier_columns <- function(data) {
  fields <- intersect(c("Protein_name", "Gene_name", "Gene_ID", "Protein_ID"),names(data))
  fields <- fields[vapply(fields,function(x) any(!is.na(data[[x]]) & nzchar(trimws(as.character(data[[x]])))),logical(1))]
  if (!any(fields %in% c("Protein_name", "Gene_name")) &&
      any(!is.na(data$Name) & nzchar(data$Name))) fields <- c("Name", fields)
  if (!any(fields %in% c("Gene_ID", "Protein_ID"))) fields <- c(fields, "Protein")
  fields
}
query_display_table <- function(data) {
  out <- data[,c(query_identifier_columns(data),"Comparison","log2FC","P_value","FinalScore"),drop=FALSE]
  names(out)[names(out)=="FinalScore"] <- "Final_score"
  out
}


export_query_svg <- function(bundle, result, ids, path) {
  if (!length(ids)) stop("No matched proteins on the selected page.")
  if (!requireNamespace("svglite",quietly=TRUE)) stop("The svglite package is required for protein previews.")
  path <- file.path(normalizePath(dirname(path),winslash="/",mustWork=TRUE),basename(path))
  width <- max(24,1.5*length(bundle$comparisons)+12)
  height <- max(5.5,1.0*length(ids)+3)
  # SVG is independent of platform-specific PNG/Cairo/Quartz devices.
  # Close this specific device before checking or serving the output file.
  editable_svg_device(file=path,width=width,height=height,bg="white")
  device <- grDevices::dev.cur()
  on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(which=device),add=TRUE)
  grDevices::dev.set(device)
  draw_query_figure(bundle,result,ids,show_values=FALSE)
  grDevices::dev.off(which=device)
  if (!file.exists(path) || !is.finite(file.info(path)$size) || file.info(path)$size<=0) {
    stop("SVG preview export did not create a file: ",basename(path))
  }
  header <- paste(readLines(path,n=20,warn=FALSE),collapse=" ")
  if (!grepl("<svg",header,fixed=TRUE)) stop("The preview file is not a valid SVG document.")
  invisible(path)
}

# Export all pages from the current query, regardless of which page is visible.
export_query_results_zip <- function(bundle, result, path) {
  folder <- tempfile("protein_query_results_")
  if (!dir.create(folder)) stop("Could not create the query export folder.")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)

  export_query_excel(bundle, result, file.path(folder, "Protein_query_calculations.xlsx"))
  for (format in c("png", "pdf", "svg")) {
    target <- file.path(folder, paste0("Protein_query_heatmap.", format))
    export_query_heatmap(bundle, result, target, format)
  }

  page_count <- query_page_slice(result$ids, 1L)$pages
  for (page in seq_len(page_count)) {
    ids <- query_page_slice(result$ids, page)$ids
    stem <- file.path(folder, sprintf("Protein_query_page_%03d", page))
    export_query_png(bundle, result, ids, paste0(stem, ".png"))
    export_query_svg(bundle, result, ids, paste0(stem, ".svg"))
  }
  export_query_pdf(bundle, result, file.path(folder, "Protein_query_figures.pdf"))

  zip::zipr(zipfile = path, files = list.files(folder), root = folder)
  invisible(path)
}

export_query_pdf <- function(bundle, result, path) {
  first_page <- query_page_slice(result$ids, 1L)
  width <- max(24, 1.5 * length(bundle$comparisons) + 12)
  height <- max(5.5, length(first_page$ids) + 3)
  grDevices::pdf(file = path, width = width, height = height, onefile = TRUE, bg = "white")
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(which = device), add = TRUE)
  for (page in seq_len(first_page$pages)) {
    ids <- query_page_slice(result$ids, page)$ids
    draw_query_figure(bundle, result, ids, show_values = FALSE)
  }
  invisible(path)
}
