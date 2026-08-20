suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(clusterProfiler)
  library(msigdbr)
})

PADJ_THRESH <- 0.05

##input files to evaluate
configs <- list(
  populations            = "populations_enrichment_all.tsv", 
  splicing_factor_tumors = "splicing_factor_tumors_enrichment_all.tsv" 
)

## get the gene sets from MSigDB - can add more here if desired
cat("Loading MSigDB gene sets...\n")
h_t2g     <- as.data.frame(msigdbr(species = "Homo sapiens", category = "H"))[, c("gs_name", "gene_symbol")]
r_t2g     <- as.data.frame(msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME"))[, c("gs_name", "gene_symbol")]
go_bp_t2g <- as.data.frame(msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP"))[, c("gs_name", "gene_symbol")]
go_cc_t2g <- as.data.frame(msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:CC"))[, c("gs_name", "gene_symbol")]
go_mf_t2g <- as.data.frame(msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:MF"))[, c("gs_name", "gene_symbol")]
kegg_t2g  <- as.data.frame(msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG_LEGACY"))[, c("gs_name", "gene_symbol")]
cat(sprintf("Hallmark: %d | Reactome: %d | GO BP: %d | GO CC: %d | GO MF: %d | KEGG: %d\n",
            length(unique(h_t2g$gs_name)), length(unique(r_t2g$gs_name)),
            length(unique(go_bp_t2g$gs_name)), length(unique(go_cc_t2g$gs_name)),
            length(unique(go_mf_t2g$gs_name)), length(unique(kegg_t2g$gs_name))))

cm_t2g <- tryCatch({
  df <- as.data.frame(msigdbr(species = "Homo sapiens", category = "C8"))[, c("gs_name", "gene_symbol")]
  cat(sprintf("CellMarker (C8): %d gene sets\n", length(unique(df$gs_name))))
  df
}, error = function(e) { cat("CellMarker (C8) not available — skipping\n"); NULL })


## ---- functions ----

## make a plot showing details of the pathway enrichment
make_pathway_plot <- function(dt, grp_name, db_label, n_background, n_top = 15) {
  if (is.null(dt) || nrow(dt) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0.5, y = 0.5, hjust = 0.5, vjust = 0.5, size = 5,
                 label = sprintf("No significant %s pathways\n(FDR < 0.05)", db_label)) +
        theme_void() +
        labs(title = sprintf("%s | %s", grp_name, db_label))
    )
  }
  top <- copy(dt[order(p.adjust)][seq_len(min(n_top, .N))])
  top[, label := gsub("^HALLMARK_|^REACTOME_|^GOBP_|^GOCC_|^GOMF_|^KEGG_|^CELLTYPE_", "", Description)]
  top[, label := gsub("_", " ", label)]
  top[, label := sapply(label, function(x) paste(strwrap(x, 45), collapse = "\n"))]
  top[, label := make.unique(label)]
  top[, label := factor(label, levels = rev(label))]
  top[, neg_log10_fdr := -log10(p.adjust + 1e-300)]
  top[, n_gene := as.numeric(Count)]

  ggplot(top, aes(x = n_gene, y = label, colour = neg_log10_fdr, size = n_gene)) +
    geom_point() +
    scale_colour_gradient(low = "#FDBB84", high = "#D6604D", name = "-log10(FDR)") +
    scale_size_continuous(range = c(3, 9), name = "Gene count") +
    labs(
      title    = sprintf("%s | %s enrichment", grp_name, db_label),
      subtitle = sprintf("Input: enriched+specific genes; Background: %d detected genes", n_background),
      x = "Gene count", y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(axis.text.y = element_text(size = 8), plot.subtitle = element_text(size = 8))
}

## run the overrepresentation analysis - only check those with at least 5 genes
run_ora <- function(input_genes, grp_name, background_genes) {
  if (length(input_genes) < 5) {
    cat(sprintf("  ORA skipped: %d input genes (< 5)\n", length(input_genes)))
    return(list(H = NULL, R = NULL, GO_BP = NULL, GO_CC = NULL, GO_MF = NULL,
                KEGG = NULL, CM = NULL))
  }
  do_enrich <- function(t2g, db_label) {
    er <- tryCatch(
      enricher(gene = input_genes, TERM2GENE = t2g, universe = background_genes,
               pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1),
      error = function(e) { cat(sprintf("  ORA %s error: %s\n", db_label, conditionMessage(e))); NULL }
    )
    if (is.null(er)) return(NULL)
    result <- as.data.table(er@result)[p.adjust < PADJ_THRESH][order(p.adjust)]
    if (nrow(result) == 0) { cat(sprintf("  %s: 0 significant pathways\n", db_label)); return(NULL) }
    cat(sprintf("  %s: %d significant pathways\n", db_label, nrow(result)))
    result
  }
  list(
    H     = do_enrich(h_t2g,     "Hallmark"),
    R     = do_enrich(r_t2g,     "Reactome"),
    GO_BP = do_enrich(go_bp_t2g, "GO:BP"),
    GO_CC = do_enrich(go_cc_t2g, "GO:CC"),
    GO_MF = do_enrich(go_mf_t2g, "GO:MF"),
    KEGG  = do_enrich(kegg_t2g,  "KEGG"),
    CM    = if (!is.null(cm_t2g)) do_enrich(cm_t2g, "CellMarker") else NULL
  )
}

## Use these background genes - just the ones that are detectable in these AML/normal cells
background_genes <- fread("background_genes.txt", header = FALSE)[[1]]
cat(sprintf("Background: %d expressed genes with symbol\n", length(background_genes)))

## go through each input/config and test enrichment of each one in all of the pathway dbs
db_labels <- c(H = "Hallmark", R = "Reactome", GO_BP = "GO:BP",
               GO_CC = "GO:CC", GO_MF = "GO:MF", KEGG = "KEGG", CM = "CellMarker")

for (cfg_label in names(configs)) {
  cat(sprintf("\n========== %s ==========\n", cfg_label))

  dt <- fread(configs[[cfg_label]])
  cat(sprintf("Loaded %d rows, %d groups\n", nrow(dt), length(unique(dt$group))))

  ora_tables <- list()
  n_bg <- length(background_genes)

  for (grp_name in unique(dt$group)) {
    res         <- dt[group == grp_name]
    input_genes <- na.omit(unique(res[category %in% c("specific_to", "enriched_in"), gene_symbol]))
    cat(sprintf("[%s] %s ORA: %d input genes\n", cfg_label, grp_name, length(input_genes)))

    ora <- run_ora(input_genes, grp_name, background_genes)

    for (db_key in names(db_labels)) {
      if (!is.null(ora[[db_key]])) {
        ora_tables[[length(ora_tables) + 1]] <-
          cbind(group = grp_name, db = db_labels[[db_key]], ora[[db_key]])
      }
    }
  }

  if (length(ora_tables) > 0) {
    ora_all  <- rbindlist(ora_tables, fill = TRUE)
    tsv_path <- sprintf("%s_pathway_results.tsv", cfg_label)
    fwrite(ora_all, tsv_path, sep = "\t")
    cat(sprintf("Wrote %s (%d significant pathway associations)\n", tsv_path, nrow(ora_all)))
  } else {
    cat("No significant pathway results for", cfg_label, "\n")
  }
}

cat("\n\nDone.\n")
