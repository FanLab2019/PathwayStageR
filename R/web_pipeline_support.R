# Web hand-off for the PathwayStageR analysis scripts (PathwayStageR_IPA.R, PathwayStageR_Reactome.R).
# run_analysis.R points PATHWAYSTAGER_WEB_HOOK at this file. After candidate scoring, the script loads it
# and calls pathwaystager_web_export() with its scoring inputs (see export_for_web() in the scripts).
# Two files are written into the script's output folder; run_analysis.R moves both out of the download:
#   web_query_bundle.rds       everything the Protein Query tab needs
#   web_preview_manifest.csv   the six figures shown in the results viewer
# The scripts' own outputs are never changed here.

# Shiny also loads every file in R/ when the app starts; the helper below is only needed inside a run.
if (nzchar(Sys.getenv("PATHWAYSTAGER_WEB_HOOK"))) {
  source(file.path(dirname(Sys.getenv("PATHWAYSTAGER_WEB_HOOK")), "view_files.R"), local = environment())
}
`%>%` <- dplyr::`%>%`

pathwaystager_web_export <- function(a) {
  write_query_bundle(a)
  write_preview_manifest(a)
  invisible(NULL)
}

# Comparison keys are the scripts' internal (normalized) names; the web app shows the sheet names.
relabel_comparisons <- function(d, a) {
  d <- as.data.frame(d)
  d$Comparison <- a$comparisons$Label[match(d$Comparison, a$comparisons$Comparison)]
  d
}

# Kind of identifier held in a Name / ID column, judged from its original header.
identity_field <- function(role, header) {
  if (is.null(header) || is.na(header)) return(NA_character_)
  key <- tolower(gsub("[^[:alnum:]]", "", header))
  if (role == "Name") {
    if (grepl("gene|symbol", key)) return("Gene_name")
    if (grepl("protein", key)) return("Protein_name")
  } else {
    if (grepl("gene|entrez|ensembl", key)) return("Gene_ID")
    if (grepl("protein|uniprot|accession", key)) return("Protein_ID")
  }
  NA_character_
}

# Protein Query bundle
# Every uploaded ID gets a row per comparison. Candidates (IDs linked to a significant pathway in that
# comparison) keep the script's own E/S/A/P and FinalScore. Other IDs get supplemental E/S/A on the same
# scales (comparison Q95, p-score cap, global abundance rank) with P = 0; they are never ranked.
write_query_bundle <- function(a) {
  w <- a$settings$score_weights
  cap <- a$settings$p_score_cap
  ids <- unique(c(a$scores$Protein, a$differential$Protein, a$abundance_rank$Protein))
  ids <- ids[!is.na(ids) & nzchar(ids) & !startsWith(ids, "UNRESOLVED::")]
  if (!length(ids)) return(invisible(NULL))

  # Aliases: the uploaded Name and ID of each row, plus the display name, all point to the ID.
  aliases <- data.frame(Alias = a$normalize_id(ids), Protein = ids)
  identity_rows <- list()
  for (info in a$identity_tables) {
    if (is.null(info)) next
    table <- if (!is.null(info$identity_data)) info$identity_data else info$data
    protein <- a$normalize_id(table$ID)
    keep <- !is.na(protein) & protein %in% ids
    for (role in c("Name", "ID")) {
      values <- as.character(table[[role]][keep])
      aliases <- rbind(aliases, data.frame(Alias = a$normalize_id(values), Protein = protein[keep]))
      field <- identity_field(role, info$identity_headers[[role]])
      if (!is.na(field)) {
        identity_rows[[length(identity_rows) + 1L]] <- data.frame(Protein = protein[keep], Field = field, Value = values)
      }
    }
  }

  candidates <- a$scores %>%
    dplyr::filter(Linked) %>%
    dplyr::select(Protein, Comparison, E_saved = E, S_saved = S, A_saved = A,
                  P_saved = P_representation, Final_saved = FinalScore, Complete_saved = Score_Complete)
  totals <- a$links %>%
    dplyr::distinct(Comparison, Database, Pathway) %>%
    dplyr::count(Comparison, name = "Total_Significant_Pathways")
  recovered <- a$links %>%
    dplyr::distinct(Protein, Comparison, Database, Pathway) %>%
    dplyr::count(Protein, Comparison, name = "Pathways_Recovered")
  scores <- tidyr::expand_grid(Protein = ids, Comparison = a$comparisons$Comparison) %>%
    dplyr::left_join(dplyr::distinct(a$differential, Protein, Comparison, .keep_all = TRUE),
                     by = c("Protein", "Comparison")) %>%
    dplyr::left_join(dplyr::select(a$q95, Comparison, Q95_abs_log2FC), by = "Comparison") %>%
    dplyr::left_join(dplyr::transmute(a$abundance_rank, Protein, Rank_abundance = all_abundance_rank,
                                      N_abundance = all_protein_total), by = "Protein") %>%
    dplyr::left_join(candidates, by = c("Protein", "Comparison")) %>%
    dplyr::left_join(totals, by = "Comparison") %>%
    dplyr::left_join(recovered, by = c("Protein", "Comparison")) %>%
    dplyr::mutate(
      In_Candidate_Universe = !is.na(Complete_saved),
      valid_p = is.finite(P_value) & P_value >= 0 & P_value <= 1,
      E_new = dplyr::case_when(!is.finite(log2FC) | !valid_p ~ NA_real_,
                               Q95_abs_log2FC > 0 ~ pmin(abs(log2FC), Q95_abs_log2FC) / Q95_abs_log2FC,
                               Q95_abs_log2FC == 0 & log2FC == 0 ~ 0),
      S_new = dplyr::if_else(valid_p, pmin(-log10(P_value), cap) / cap, NA_real_),
      A_new = dplyr::if_else(N_abundance > 1, (N_abundance - Rank_abundance) / (N_abundance - 1), 1),
      E = dplyr::if_else(In_Candidate_Universe, E_saved, E_new),
      S = dplyr::if_else(In_Candidate_Universe, S_saved, S_new),
      A = dplyr::if_else(In_Candidate_Universe, A_saved, A_new),
      P_representation = dplyr::if_else(In_Candidate_Universe, P_saved, 0),
      FinalScore = dplyr::if_else(In_Candidate_Universe, Final_saved,
                                  w[["E"]] * E + w[["S"]] * S + w[["A"]] * A),
      Score_Complete = dplyr::if_else(In_Candidate_Universe, Complete_saved,
                                      is.finite(E) & is.finite(S) & is.finite(A)),
      Pathways_Recovered = tidyr::replace_na(Pathways_Recovered, 0L),
      Pathway_Recovery = dplyr::if_else(Total_Significant_Pathways > 0,
                                        Pathways_Recovered / Total_Significant_Pathways, NA_real_),
      Name = a$display_name(Protein)) %>%
    dplyr::select(-dplyr::ends_with("_saved"), -dplyr::ends_with("_new"), -valid_p)

  identity_rows <- dplyr::bind_rows(identity_rows)
  for (field in c("Protein_name", "Gene_name", "Gene_ID", "Protein_ID")) {
    values <- if (nrow(identity_rows)) identity_rows %>%
      dplyr::filter(Field == field, !is.na(Value), nzchar(trimws(Value))) %>%
      dplyr::group_by(Protein) %>%
      dplyr::summarise(Value = paste(unique(Value), collapse = "; "), .groups = "drop") else NULL
    scores[[field]] <- if (is.null(values)) NA_character_ else values$Value[match(scores$Protein, values$Protein)]
  }
  aliases <- unique(rbind(aliases, data.frame(Alias = a$normalize_id(scores$Name), Protein = scores$Protein)))
  # Protein groups often list several genes or accessions in one cell ("Ano3;Ano4"). Also index each
  # part, so a query for one member finds the group. A part shared by several groups matches all of them.
  multi <- grepl(";", aliases$Alias, fixed = TRUE)
  if (any(multi)) {
    parts <- strsplit(aliases$Alias[multi], ";", fixed = TRUE)
    split_aliases <- data.frame(Alias = a$normalize_id(trimws(unlist(parts, use.names = FALSE))),
                                Protein = rep(aliases$Protein[multi], lengths(parts)))
    aliases <- unique(rbind(aliases, split_aliases))
  }
  aliases <- aliases[!is.na(aliases$Alias) & nzchar(aliases$Alias), , drop = FALSE]

  saveRDS(list(
    scores = relabel_comparisons(scores, a),
    aliases = aliases,
    abundance = as.data.frame(dplyr::select(a$abundance_long(ids), Protein, abundance_group, sample_column, Abundance)),
    ranks = as.data.frame(a$abundance_rank),
    comparisons = a$comparisons$Label,
    category_inputs = relabel_comparisons(a$category_evidence, a),
    protein_category_inputs = relabel_comparisons(a$protein_category, a),
    p_score_cap = cap,
    scoring_policy = "supplemental_scores_without_ranking",
    parameters = list(pathway_p = a$settings$p_cutoff, protein_p = a$settings$max_p,
                      abs_log2fc = a$settings$min_abs_log2fc, top_n = a$settings$top_n,
                      score_weights_pct = w)
  ), file.path(a$output_dir, "web_query_bundle.rds"), compress = TRUE)
}

# Results viewer
# Shows the overviews of one database and the detail figures of one category. The category is the first
# that is readable on screen (>= 5 significant pathways in a comparison, 1-50 linked proteins), preferring
# the preferred database (IPA: Broad biological), then categories with more z-coloured pathways, then
# comparisons with more significant pathways, then CategoryScore. A category with both detail figures wins.
# If no category is readable (e.g. every Reactome top-level category links > 50 proteins), the best-ranked
# category with significant pathways is shown instead; its paginated detail figure opens on page 1.
write_preview_manifest <- function(a) {
  protein_counts <- a$links %>%
    dplyr::distinct(Database, Category, Protein) %>%
    dplyr::count(Database, Category, name = "Category_Protein_Count")
  comparison_totals <- a$significant %>%
    dplyr::distinct(Comparison, Database, Pathway) %>%
    dplyr::count(Comparison, name = "Comparison_Significant_Pathway_Count")
  colored <- a$significant %>%
    dplyr::filter(is.finite(z), z != 0) %>%
    dplyr::group_by(Database, Category, Comparison) %>%
    dplyr::summarise(Colored_Pathway_Count = dplyr::n_distinct(Pathway), .groups = "drop")
  ranked <- a$category_evidence %>%
    dplyr::left_join(protein_counts, by = c("Database", "Category")) %>%
    dplyr::left_join(comparison_totals, by = "Comparison") %>%
    dplyr::left_join(colored, by = c("Database", "Category", "Comparison")) %>%
    dplyr::mutate(dplyr::across(c(Category_Protein_Count, Comparison_Significant_Pathway_Count,
                                  Colored_Pathway_Count), ~ tidyr::replace_na(.x, 0L)),
                  Preferred = Database %in% a$preferred_database) %>%
    dplyr::arrange(dplyr::desc(Preferred), dplyr::desc(Colored_Pathway_Count),
                   dplyr::desc(Comparison_Significant_Pathway_Count), dplyr::desc(CategoryScore),
                   dplyr::desc(N_significant), Database, Category, Comparison)
  if (!nrow(ranked)) return(invisible(NULL))
  pool <- which(is.finite(ranked$CategoryScore) & ranked$N_significant >= 5L &
                  ranked$Category_Protein_Count >= 1L & ranked$Category_Protein_Count <= 50L)
  if (!length(pool)) pool <- which(is.finite(ranked$CategoryScore) & ranked$N_significant > 0L)

  selected <- NA_integer_
  best <- -1L
  for (i in pool) {
    paths <- a$figures(ranked$Database[i], ranked$Category[i])[c("pathway_category", "protein_category")]
    found <- sum(!is.na(vapply(paths, web_existing_figure, character(1))))
    if (found > best) { selected <- i; best <- found }
    if (found == 2L) break
  }
  has_category <- !is.na(selected)
  row <- ranked[if (has_category) selected else 1L, ]
  category <- if (has_category) row$Category else "No eligible category"
  sources <- a$figures(row$Database, category)
  resolved <- vapply(sources, web_existing_figure, character(1))
  sources[!is.na(resolved)] <- resolved[!is.na(resolved)]

  utils::write.csv(data.frame(
    Panel = names(sources), Source = unname(sources),
    Database = row$Database, Category = category,
    Comparison = if (has_category) a$comparisons$Label[match(row$Comparison, a$comparisons$Comparison)] else NA_character_,
    CategoryScore = if (has_category) row$CategoryScore else NA_real_,
    Reason = if (has_category) "" else "No category has significant pathways with linked proteins.",
    stringsAsFactors = FALSE
  ), file.path(a$output_dir, "web_preview_manifest.csv"), row.names = FALSE)
}
