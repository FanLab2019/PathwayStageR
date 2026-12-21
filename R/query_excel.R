# Excel formulas reproduce the reference candidate scores plus supplemental E/S/A scores, without final ranking.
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

export_query_excel <- function(bundle, result, path) {
  if (!identical(bundle$scoring_policy,"supplemental_scores_without_ranking")) {
    stop("This analysis used the earlier scoring policy. Re-run analysis with this version before exporting calculations.")
  }
  d <- result$scores
  if (!nrow(d)) stop("No matched protein rows to export.")
  # Score rows only for the queried proteins: each row's formulas use that row, its saved comparison Q95
  # and abundance rank, and the category sheets, which keep their whole reference population.
  full <- bundle$scores[bundle$scores$Protein %in% d$Protein, , drop = FALSE]
  fields <- query_identifier_columns(d)
  wb <- openxlsx::createWorkbook()
  # Formula inputs live in hidden Results columns.
  offsets <- c(Results=0L,Score_calculations=20L,Category_calculations=40L,
    Protein_categories=60L,Methods=0L)
  openxlsx::addWorksheet(wb,"Results")
  openxlsx::addWorksheet(wb,"Methods")
  relocate_formula <- function(formula,sheet) {
    pattern <- "(?<![A-Za-z0-9_])(?:'?(?:Results|Score_calculations|Category_calculations|Protein_categories|Methods)'?!)?\\$?[A-Z]{1,3}\\$?[0-9]+(?::\\$?[A-Z]{1,3}\\$?[0-9]+)?(?![A-Za-z0-9_(])"
    positions <- gregexpr(pattern,formula,perl=TRUE)
    tokens <- regmatches(formula,positions)[[1]]
    if (!length(tokens)) return(formula)
    shifted <- vapply(tokens,function(token) {
      target <- sheet
      if (grepl("!",token,fixed=TRUE)) {
        target <- gsub("'","",sub("!.*$","",token),fixed=TRUE)
        token <- sub("^.*!","",token)
      }
      if (target=="Methods") return(paste0("\'Methods\'!",token))
      cells <- strsplit(token,":",fixed=TRUE)[[1]]
      paste(vapply(cells,function(cell) {
        letters <- sub("^\\$?([A-Z]+).*","\\1",cell)
        number <- openxlsx::convertFromExcelRef(letters)+unname(offsets[target])
        paste0(if(startsWith(cell,"$")) "$" else "",openxlsx::int2col(number),
          sub("^\\$?[A-Z]+","",cell))
      },character(1)),collapse=":")
    },character(1))
    regmatches(formula,positions) <- list(shifted)
    formula
  }
  write_data <- function(wb,sheet,x,startCol=1,startRow=1,...) {
    destination <- if (sheet=="Methods") "Methods" else "Results"
    openxlsx::writeData(wb,destination,x,startCol=startCol+unname(offsets[sheet]),startRow=startRow,...)
  }
  write_formula_block <- function(wb,sheet,x,startCol,startRow) {
    x <- as.matrix(x)
    x[] <- vapply(as.vector(x),relocate_formula,character(1),sheet=sheet)
    block <- as.data.frame(x,stringsAsFactors=FALSE)
    for (j in seq_along(block)) class(block[[j]]) <- c("formula",class(block[[j]]))
    write_data(wb,sheet,block,startCol=startCol,startRow=startRow,colNames=FALSE,rowNames=FALSE)
  }
  key <- function(protein,comparison) paste(protein,comparison,sep="\r")
  mapping <- match(key(d$Protein,d$Comparison),key(full$Protein,full$Comparison))
  if (anyNA(mapping)) stop("Query rows are missing from the full score reference.")
  n <- nrow(full); last <- n+1L
  id_n <- length(fields)
  # User-facing Results: identities, Comparison, FC, P, E, S, A, P, final score.
  comp <- id_n+1L; fc <- comp+1L; pv <- comp+2L
  ecol <- comp+3L; scol <- comp+4L; acol <- comp+5L; pcol <- comp+6L
  final <- comp+7L
  col <- openxlsx::int2col
  main <- d[,c(fields,"Comparison","log2FC","P_value"),drop=FALSE]
  for (name in c("E(p)","S(p)","A(p)","P(p)","Final_score")) main[[name]] <- NA_real_
  write_data(wb,"Results",main,keepNA=FALSE)

  # Category score: retain its whole database/comparison reference population.
  categories <- bundle$category_inputs
  category_n <- if (is.null(categories)) 0L else nrow(categories)
  if (category_n) {
    cat <- categories[,c("Database","Category","Comparison","N_tree","N_detected","N_significant","Median_neg_log10_p"),drop=FALSE]
    for (name in c("Detection_fraction","Significant_fraction","D_rank","S_rank","P_rank","Category_score")) cat[[name]] <- NA_real_
    write_data(wb,"Category_calculations",cat)
    end <- category_n+1L
    for (i in seq_len(category_n)) {
      row <- i+1L
      group_count <- sprintf('COUNTIFS($A$2:$A$%d,A%d,$C$2:$C$%d,C%d)',end,row,end,row)
      rank01 <- function(value_col) {
        greater <- sprintf('COUNTIFS($A$2:$A$%d,A%d,$C$2:$C$%d,C%d,$%s$2:$%s$%d,">"&%s%d)',
          end,row,end,row,value_col,value_col,end,value_col,row)
        sprintf('IF(%s=1,1,(%s-1-%s)/(%s-1))',group_count,group_count,greater,group_count)
      }
      formulas <- c(sprintf('IF(D%d>0,E%d/D%d,0)',row,row,row),
        sprintf('IF(E%d>0,F%d/E%d,0)',row,row,row),rank01("H"),rank01("I"),rank01("G"),
        sprintf('(J%d*K%d*L%d)^(1/3)',row,row,row))
      write_formula_block(wb,"Category_calculations",t(formulas),startCol=8,startRow=row)
    }
  } else write_data(wb,"Category_calculations",data.frame(Note="Category-level inputs unavailable in this earlier analysis; rerun the updated analysis to regenerate them."))

  pc <- bundle$protein_category_inputs
  pc_n <- if (is.null(pc)) 0L else nrow(pc)
  if (pc_n && category_n) {
    pc <- pc[order(pc$Protein,pc$Comparison,pc$Database,pc$Category),,drop=FALSE]
    pc_data <- pc[,c("Protein","Database","Category","Comparison","k_protein_pathways"),drop=FALSE]
    for (name in c("N_significant","Coverage","Coverage_rank","Category_score","P_category")) pc_data[[name]] <- NA_real_
    write_data(wb,"Protein_categories",pc_data)
    cat_rows <- match(paste(pc$Database,pc$Category,pc$Comparison,sep="\r"),
      paste(categories$Database,categories$Category,categories$Comparison,sep="\r"))+1L
    if (anyNA(cat_rows)) stop("Protein-category inputs do not match category evidence.")
    end <- pc_n+1L
    for (i in seq_len(pc_n)) {
      row <- i+1L
      count <- sprintf('COUNTIFS($B$2:$B$%d,B%d,$C$2:$C$%d,C%d,$D$2:$D$%d,D%d)',end,row,end,row,end,row)
      greater <- sprintf('COUNTIFS($B$2:$B$%d,B%d,$C$2:$C$%d,C%d,$D$2:$D$%d,D%d,$G$2:$G$%d,">"&G%d)',
        end,row,end,row,end,row,end,row)
      coverage_rank <- sprintf('IF(%s=1,1,(%s-1-%s)/(%s-1))',count,count,greater,count)
      formulas <- c(sprintf("'Category_calculations'!F%d",cat_rows[i]),
        sprintf('IF(F%d>0,E%d/F%d,0)',row,row,row),coverage_rank,
        sprintf("'Category_calculations'!M%d",cat_rows[i]),sprintf('SQRT(I%d*H%d)',row,row))
      write_formula_block(wb,"Protein_categories",t(formulas),startCol=6,startRow=row)
    }
  } else {
    pc_n <- 0L
    write_data(wb,"Protein_categories",data.frame(Note="No protein-category context supplied; P(p) uses the saved run input."))
  }

  # Preserve the original candidate scale for all supplemental calculations.
  calc <- full[,c("Protein","Comparison","log2FC","P_value","Q95_abs_log2FC","Rank_abundance","N_abundance","P_representation"),drop=FALSE]
  names(calc)[8] <- "Saved_P_input"
  for (name in c("E(p)","S(p)","A(p)","P(p)","Final_score")) calc[[name]] <- NA_real_
  calc$In_Candidate_Universe <- full$In_Candidate_Universe
  write_data(wb,"Score_calculations",calc,keepNA=FALSE)
  # Changing queried FC/P in Results updates its score and its supporting calculations.
  for (j in seq_len(nrow(d))) {
    row <- mapping[j]+1L
    write_formula_block(wb,"Score_calculations",
      t(c(sprintf('IF(ISNUMBER(Results!%s%d),Results!%s%d,"")',col(fc),j+1L,col(fc),j+1L),
          sprintf('IF(ISNUMBER(Results!%s%d),Results!%s%d,"")',col(pv),j+1L,col(pv),j+1L))),startCol=3,startRow=row)
  }
  pc_keys <- if (pc_n) key(pc$Protein,pc$Comparison) else character()
  ranges <- if (pc_n) split(seq_len(pc_n)+1L,pc_keys) else list()
  effect_formula <- function(fc, p, q95) {
    sprintf('IFERROR(IF(AND(ISNUMBER(%1$s),ISNUMBER(%2$s),%2$s>0,%2$s<=1,ISNUMBER(%3$s)),IF(%3$s>0,MIN(ABS(%1$s),%3$s)/%3$s,IF(AND(%3$s=0,%1$s=0),0,"")),""),"")',
            fc, p, q95)
  }
  significance_formula <- function(p) {
    sprintf('IFERROR(IF(AND(ISNUMBER(%1$s),%1$s>0,%1$s<=1),MIN(-LOG10(%1$s),%2$s)/%2$s,""),"")',
            p, "'Methods'!$B$4")
  }
  weights <- saved_score_weights(bundle$parameters)
  final_score_formula <- function(e, s, a, p) {
    sprintf('IF(COUNT(%1$s:%4$s)=4,\'Methods\'!$B$13*%1$s+\'Methods\'!$B$14*%2$s+\'Methods\'!$B$15*%3$s+\'Methods\'!$B$16*%4$s,"")',
            e, s, a, p)
  }
  formula_rows <- vector("list",n)
  for (i in seq_len(n)) {
    row <- i+1L
    pf <- if (pc_n) {
      rows <- ranges[[key(full$Protein[i],full$Comparison[i])]]
      if (length(rows)) sprintf("MAX('Protein_categories'!J%d:J%d)",min(rows),max(rows)) else "0"
    } else sprintf('IF(ISNUMBER(H%d),H%d,0)',row,row)
    ef <- effect_formula(paste0("C", row), paste0("D", row), paste0("E", row))
    sf <- significance_formula(paste0("D", row))
    af <- sprintf('IFERROR(IF(AND(ISNUMBER(F%d),ISNUMBER(G%d),G%d>=1),IF(G%d=1,1,(G%d-F%d)/(G%d-1)),""),"")',row,row,row,row,row,row,row)
    ff <- do.call(final_score_formula, as.list(paste0(c("I", "J", "K", "L"), row)))
    # Supplemental proteins share the original Q95 scale and have no pathway contribution.
    pf <- sprintf('IF(N%d,%s,0)',row,pf)
    formula_rows[[i]] <- c(ef,sf,af,pf,ff)
  }
  write_formula_block(wb,"Score_calculations",do.call(rbind,formula_rows),startCol=9,startRow=2)
  for (i in seq_len(nrow(d))) {
    row <- i+1L; source <- mapping[i]+1L
    # Keep the actual calculation visible in each requested component column.
    ef <- effect_formula(paste0(col(fc), row), paste0(col(pv), row),
                         paste0("'Score_calculations'!E", source))
    sf <- significance_formula(paste0(col(pv), row))
    af <- sprintf('IFERROR(IF(AND(ISNUMBER(\'Score_calculations\'!F%d),ISNUMBER(\'Score_calculations\'!G%d),\'Score_calculations\'!G%d>=1),IF(\'Score_calculations\'!G%d=1,1,(\'Score_calculations\'!G%d-\'Score_calculations\'!F%d)/(\'Score_calculations\'!G%d-1)),""),"")',source,source,source,source,source,source,source)
    pf <- sprintf("'Score_calculations'!L%d",source)
    ff <- do.call(final_score_formula, as.list(paste0(col(c(ecol, scol, acol, pcol)), row)))
    write_formula_block(wb,"Results",t(c(ef,sf,af,pf,ff)),startCol=ecol,startRow=row)
  }
  # Fixed locations are part of the formula contract: B4 is the P-score cap.
  method <- data.frame(Setting=c("Final_score","Scoring scope","P_score_cap","E(p)","S(p)","A(p)","P(p)","Q95","Reference population","Editing","Legacy inputs",paste(names(weights), "weight (%)")),
    Value=c("E weight × E + S weight × S + A weight × A + P weight × P", "Original candidates retain reference scores; other uploaded proteins receive E/S/A with P=0; no final-score ranking",
      as.character(if (is.null(bundle$p_score_cap)) 4 else bundle$p_score_cap),
      "MIN(ABS(log2FC), comparison Q95) / comparison Q95", "MIN(-LOG10(P_value), P_score_cap) / P_score_cap; P must be in [0, 1]; P = 0 scores 1",
      "(N - abundance rank)/(N - 1); N=1 gives 1", "MAX over categories of SQRT(category score * protein coverage rank); zero if no context",
      "Saved Q95 of absolute log2FC across all valid unique IDs in that comparison; fixed when editing query FC/P",
      "Comparison-wide Q95 remains the common scale; supplemental proteins do not change candidate scores or Top-N selection",
      "FC/P cells on Results may be changed; Excel recalculates E/S/final score. Supporting reference inputs remain editable on calculation sheets.",
      if (category_n && pc_n) "Full category and coverage formulas included" else "No molecular pathway links were available for the full P formula chain",
      as.character(weights)),stringsAsFactors=FALSE)
  write_data(wb,"Methods",method)
  write_data(wb,"Methods",as.numeric(if (is.null(bundle$p_score_cap)) 4 else bundle$p_score_cap),startCol=2,startRow=4,colNames=FALSE)
  write_data(wb,"Methods",unname(weights),startCol=2,startRow=13,colNames=FALSE)
  header <- openxlsx::createStyle(fontColour="#FFFFFF",fgFill="#58736A",textDecoration="bold",wrapText=TRUE)
  openxlsx::freezePane(wb,"Results",firstRow=TRUE)
  openxlsx::addStyle(wb,"Results",header,rows=1,cols=seq_len(ncol(main)),gridExpand=TRUE)
  openxlsx::setColWidths(wb,"Results",cols=seq_len(ncol(main)),widths=19)
  openxlsx::setColWidths(wb,"Results",cols=seq_len(id_n),widths=25)
  openxlsx::setColWidths(wb,"Results",cols=21:82,widths=19,hidden=TRUE)
  openxlsx::setRowHeights(wb,"Results",rows=1,heights=32)
  openxlsx::addStyle(wb,"Results",openxlsx::createStyle(numFmt="0.00000"),rows=2:(nrow(d)+1L),cols=c(fc,ecol,scol,acol,pcol,final),gridExpand=TRUE)
  openxlsx::addStyle(wb,"Results",openxlsx::createStyle(numFmt="0.000E+00"),rows=2:(nrow(d)+1L),cols=pv,gridExpand=TRUE)
  openxlsx::freezePane(wb,"Methods",firstRow=TRUE)
  openxlsx::addStyle(wb,"Methods",header,rows=1,cols=1:2,gridExpand=TRUE)
  openxlsx::setColWidths(wb,"Methods",cols=1,widths=25)
  openxlsx::setColWidths(wb,"Methods",cols=2,widths=110)
  openxlsx::addStyle(wb,"Methods",openxlsx::createStyle(wrapText=TRUE),rows=2:16,cols=2,gridExpand=TRUE)
  openxlsx::addWorksheet(wb, "Matches")
  openxlsx::writeData(wb, "Matches", result$matches, keepNA = TRUE, na.string = "NA")
  openxlsx::freezePane(wb, "Matches", firstRow = TRUE)
  openxlsx::saveWorkbook(wb,path,overwrite=TRUE)
  strip_dangling_xlsx_rels(path)
}
