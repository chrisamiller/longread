suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(parallel)
  library(matrixTests)
})

## some parameters that can be modified
PADJ_THRESH  <- 0.1    #adjusted p-value threshold for significance
PSEUDO       <- 0.001  #pseudocount value to use for log-transforming zero values
MIN_DET_FRAC <- 0.20   #in order to be considered for enrichment, must be detected
                       #in at least N% of of group or comparator
N_CORES      <- max(1, detectCores() - 1)

## categories of enrichment/deenrichment to consider
cat_levels <- c("specific_to", "enriched_in", "NS", "deenriched_in", "absent_in")
cat_colors <- c(
  specific_to   = "#C0392B",
  enriched_in   = "#F4A582",
  NS            = "#E5E5E5",
  deenriched_in = "#92C5DE",
  absent_in     = "#2166AC"
)

#read in the gene expression matrix
cat("Reading CPM matrix...\n")
esp <- fread("../expression_matrix_cpm.tsv.gz", header = TRUE)
sample_cols <- setdiff(names(esp), c("transcript_ID", "transcript_name", "gene_ID"))
cat(sprintf("Loaded: %d isoforms x %d samples\n", nrow(esp), length(sample_cols)))

## Exclude mobilized CD34 samples from all comparisons
EXCLUDE_SAMPLES <- c("CD34-RO03938-dn", "CD34-RO03958-dn")
sample_cols <- setdiff(sample_cols, EXCLUDE_SAMPLES)
cat(sprintf("Excluding %d sample(s): %s\n", length(EXCLUDE_SAMPLES), paste(EXCLUDE_SAMPLES, collapse = ", ")))
cat(sprintf("Remaining: %d isoforms x %d samples\n", nrow(esp), length(sample_cols)))

esp_mat          <- as.matrix(esp[, ..sample_cols])
colnames(esp_mat) <- sample_cols
transcript_ids   <- esp$transcript_ID
gene_ids         <- esp$gene_ID

#read in the sample groups
cat("Reading sample metadata...\n")
groups_raw <- fread("../groups.txt", header = FALSE,
                    colClasses = "character",
                    col.names  = c("upn", "class", "group"))

tumor_upns  <- groups_raw[class != "normal", upn]
normal_upns <- groups_raw[class == "normal",  upn]
tumor_cols  <- intersect(sample_cols, tumor_upns)
normal_cols <- intersect(sample_cols, normal_upns)
cat(sprintf("Tumor samples in matrix: %d | Normal: %d\n",
            length(tumor_cols), length(normal_cols)))

get_class_cols <- function(cls) intersect(sample_cols, groups_raw[class %in% cls, upn])

#map ENS ids to symbols - we'll need these for pathway analysis later
cat("Mapping gene IDs to symbols...\n")
all_gene_ids <- unique(esp$gene_ID[esp$gene_ID != "NA" & !is.na(esp$gene_ID)])
sym_map <- suppressMessages(
  AnnotationDbi::mapIds(org.Hs.eg.db,
                        keys      = sub("\\..*$", "", all_gene_ids),
                        keytype   = "ENSEMBL",
                        column    = "SYMBOL",
                        multiVals = "first")
)
gid2sym <- data.table(gene_ID     = all_gene_ids,
                      gene_symbol = as.character(sym_map))
gid2sym[gene_symbol == "NA", gene_symbol := NA_character_]

## as background, we use all of the genes with detectable expression
background_genes <- na.omit(unique(gid2sym$gene_symbol)) 
cat(sprintf("Background: %d detected genes, %d with symbol\n",
            length(all_gene_ids), length(background_genes)))
fwrite(data.table(gene_symbol = background_genes), "background_genes.txt", col.names = FALSE)

## ----Group definitions----
## We want to run an arbitrary number of different comparisons. Let's do that with the same code
## so first build lists assigning samples to groups for each of the comps.
## Returns named list: group_name → character vector of expression sample column names

## 7 cell-type populations + all AML tumors
build_populations <- function() {
  list(
    CD19  = grep("^CD19-pos", sample_cols, value = TRUE),
    CD3   = grep("^CD3-pos",  sample_cols, value = TRUE),
    CD34  = grep("^CD34",     sample_cols, value = TRUE),
    Mono  = grep("^Mono",     sample_cols, value = TRUE),
    PMN   = grep("^PMN",      sample_cols, value = TRUE),
    Pros  = grep("^Pros",     sample_cols, value = TRUE),
    Tumor = tumor_cols
  )
}

## the 4 named splicing-factor-mutant groups, shared by build_splicing_factor_tumors()
## and build_splicing_factor_summary() so their group definitions can't drift apart
named_splice_groups <- function() {
  list(
    SRSF2      = get_class_cols("SRSF2"),
    SF3B1      = get_class_cols("SF3B1"),
    U2AF1_S34  = get_class_cols("U2AF1_S34"),
    U2AF1_Q157 = get_class_cols("U2AF1_Q157P")
  )
}

#all splicing-factor mutant tumors + other tumors in separate groups
build_splicing_factor_tumors <- function() {
  named      <- named_splice_groups()
  named_cols <- unlist(named, use.names = FALSE)
  c(named, list(OtherAML = setdiff(tumor_cols, named_cols)))
}

## summary table: for each group, how many tx are detected/enriched
## and how many are unique, as compared to all samples, or non-splice AML/normal
build_splicing_factor_summary <- function() {
  named          <- named_splice_groups()
  named_cols     <- unlist(named, use.names = FALSE)
  other_aml_cols <- setdiff(tumor_cols, named_cols)
  use_cores      <- min(N_CORES, length(named))

  cat(sprintf("\n[splicing_factor_tumors summary] Running %d group comparisons on %d core(s)...\n",
              length(named), use_cores))

  rows <- mclapply(names(named), function(grp_name) {
    group_samps <- named[[grp_name]]
    cat(sprintf("  [summary] %s (n=%d)\n", grp_name, length(group_samps)))

    ## tx_detected: transcripts with any detectable expression in this group alone
    tx_detected <- sum(rowSums(esp_mat[, group_samps, drop = FALSE] > 0) >= 1)

    ## comparator A: every other sample in the dataset (other splice groups + OtherAML + normal)
    comparator_A <- setdiff(c(tumor_cols, normal_cols), group_samps)
    res_A        <- classify_group(esp_mat, group_samps, comparator_A, transcript_ids, gene_ids)
    tx_enriched  <- sum(res_A$category %in% c("enriched_in", "specific_to"))
    unique_all   <- sum(res_A$category == "specific_to")

    ## comparator B: non-splice-AML (OtherAML) + normal only, excluding other splice groups
    comparator_B     <- c(other_aml_cols, normal_cols)
    res_B            <- classify_group(esp_mat, group_samps, comparator_B, transcript_ids, gene_ids)
    unique_nonsplice <- sum(res_B$category == "specific_to")

    fmt_pct <- function(n) sprintf("%d (%.2f%%)", n, if (tx_enriched > 0) 100 * n / tx_enriched else 0)

    data.table(
      group       = grp_name,
      tx_detected = tx_detected,
      tx_enriched = tx_enriched,
      `enriched_unique vs all other samples`        = fmt_pct(unique_all),
      `enriched_unique vs non-splice-AML or normal` = fmt_pct(unique_nonsplice)
    )
  }, mc.cores = use_cores)

  rbindlist(rows)
}

## Quick report - acrossall 4 splicing-factor-mutant groups: what fraction of tx
## observed in these samples are not seen in any non-spliceosome-altered sample
## (OtherAML + normal)? Also pulls out transcripts private to a single genotype
## vs. shared across all the groups.
report_splice_specific_pct <- function() {
  named               <- named_splice_groups()
  other_aml_cols      <- setdiff(tumor_cols, unlist(named, use.names = FALSE))
  nonspliceosome_cols <- c(other_aml_cols, normal_cols)

  ## per-genotype detection (>=1 sample of that genotype), and how many of the 4
  ## genotypes detect each transcript at all
  det_by_geno          <- sapply(named, function(cols) rowSums(esp_mat[, cols, drop = FALSE] > 0) >= 1)
  n_genotypes_detecting <- rowSums(det_by_geno)
  det_splice            <- n_genotypes_detecting >= 1
  det_other             <- rowSums(esp_mat[, nonspliceosome_cols, drop = FALSE] > 0) >= 1

  tx_observed <- sum(det_splice)

  ## "general": observed in any splicing-factor-mutant genotype, absent from all
  ## non-spliceosome-altered samples
  tx_unique     <- sum(det_splice & !det_other)
  pct_unique    <- 100 * tx_unique / tx_observed

  ## "genotype specific": observed in exactly ONE splicing-factor-mutant genotype
  ## (not shared with the others), and likewise absent from all non-spliceosome-altered samples
  tx_geno_specific  <- sum(n_genotypes_detecting == 1 & !det_other)
  pct_geno_specific <- 100 * tx_geno_specific / tx_observed

  cat(sprintf("Transcripts observed in splicing-factor-mutant samples: %d\n", tx_observed))
  cat(sprintf("  ...genotype specific (private to one genotype, absent from non-spliceosome-altered samples): %d (%.2f%%)\n",
              tx_geno_specific, pct_geno_specific))
  cat(sprintf("  ...specific to splicing-factor-mutant samples in general (absent from non-spliceosome-altered samples): %d (%.2f%%)\n",
              tx_unique, pct_unique))
  invisible(list(pct_geno_specific = pct_geno_specific, pct_unique = pct_unique))
}

##---- Classification ----
classify_group <- function(mat, group_samps, other_samps,
                           transcript_ids, gene_ids,
                           padj_thresh  = PADJ_THRESH,
                           min_det_frac = MIN_DET_FRAC,
                           pseudo       = PSEUDO) {
  n1 <- length(group_samps)
  n2 <- length(other_samps)

  grp_mat   <- mat[, group_samps, drop = FALSE]
  other_mat <- mat[, other_samps, drop = FALSE]

  ## Detection filter: keep rows detected in >= min_det_frac of group OR other
  ## (in this group for specific, in other group for "absent in")
  ## na.rm=TRUE: rows that are all-NA (e.g. no-gene-ID transcripts in frac_mat)
  ## produce NaN from rowMeans, which compares as NA, so coerce to
  ## FALSE to exclude.
  det_grp   <- rowMeans(grp_mat   > 0, na.rm = TRUE)
  det_other <- rowMeans(other_mat > 0, na.rm = TRUE)
  keep      <- (det_grp >= min_det_frac) | (det_other >= min_det_frac)
  keep[is.na(keep)] <- FALSE

  grp_mat   <- grp_mat[keep,   , drop = FALSE]
  other_mat <- other_mat[keep, , drop = FALSE]
  tids      <- transcript_ids[keep]
  gids      <- gene_ids[keep]
  n_keep    <- sum(keep)
  cat(sprintf("  Detection filter: %d / %d transcripts kept\n", n_keep, length(keep)))

  ## Metrics
  sum_grp    <- rowSums(grp_mat)
  sum_other  <- rowSums(other_mat)
  total_sum  <- sum_grp + sum_other
  group_frac <- ifelse(total_sum > 0, sum_grp / total_sum, NA_real_)
  mean_grp   <- rowMeans(grp_mat)
  mean_other <- rowMeans(other_mat)
  log2fc     <- log2((mean_grp + pseudo) / (mean_other + pseudo))

  ## Wilcoxon rank-sum (skip if n < 2 in either group)
  cat(sprintf("  Wilcoxon: n1=%d, n2=%d, %d tests ...", n1, n2, n_keep))
  if (n1 >= 2 && n2 >= 2) {
      ## ~100x faster than row-by-row vapply
      pvals <- matrixTests::row_wilcoxon_twosample(
      grp_mat, other_mat, alternative = "two.sided", exact = FALSE
    )$pvalue
  } else {
    cat(" [SKIPPED: n<2]")
    pvals <- rep(NA_real_, n_keep)
  }
  padj <- p.adjust(pvals, method = "BH")

  ## Category assignment (priority order opposite of what's listed below - "specific_to" is highest priority, etc
  category <- rep("NS", n_keep)
  ## depleted: must be significantly lower than the other samples
  deenrich_mask <- !is.na(padj) & padj < padj_thresh & log2fc < 0
  ## absent: must NEVER be found in this group
  absent_mask   <- !is.na(total_sum) & total_sum > 0 & !is.na(group_frac) & group_frac == 0
  ## enriched: must be significantly higher than the other samples
  enrich_mask   <- !is.na(padj) & padj < padj_thresh & log2fc > 0
  ##specific must ONLY be found in this group
  specific_mask <- enrich_mask & !is.na(group_frac) & group_frac == 1

  category[deenrich_mask] <- "deenriched_in"
  category[absent_mask]   <- "absent_in"
  category[enrich_mask]   <- "enriched_in"
  category[specific_mask] <- "specific_to"

  data.table(
    transcript_ID = tids,
    gene_ID       = gids,
    group_frac    = group_frac,
    mean_group    = mean_grp,
    mean_other    = mean_other,
    log2fc        = log2fc,
    pval          = pvals,
    padj          = padj,
    category      = category
  )
}

## ---- Plotting functions ----

make_volcano <- function(res_dt, grp_name, n_group, n_other) {
  dt <- copy(res_dt)
  dt[, neg_log10p := pmin(-log10(pmax(padj, 1e-300)), 50)]
  dt[, cat_f := factor(category, levels = cat_levels)]

  ## Top labels: enriched/specific, ranked by neg_log10p × log2fc
  top_lab <- dt[category %in% c("specific_to", "enriched_in") & !is.na(gene_symbol)
                ][order(-(neg_log10p * pmax(log2fc, 0)))][seq_len(min(10, .N))]

  cnt     <- dt[, .N, by = category]
  cnt_map <- setNames(cnt$N, cnt$category)
  get_n   <- function(cat) if (!is.na(cnt_map[cat])) cnt_map[cat] else 0L

  x_lim <- max(abs(dt$log2fc), na.rm = TRUE)

  ggplot(dt, aes(x = log2fc, y = neg_log10p)) +
    geom_point(data = dt[cat_f == "NS"],
               colour = cat_colors["NS"], alpha = 0.25, size = 0.4) +
    geom_point(data = dt[cat_f != "NS"],
               aes(colour = cat_f), alpha = 0.7, size = 0.8) +
    geom_hline(yintercept = -log10(PADJ_THRESH),
               linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    { if (nrow(top_lab) > 0)
        geom_text_repel(data = top_lab, aes(label = gene_symbol),
                        size = 3, colour = "black",
                        max.overlaps = 20, segment.size = 0.3, box.padding = 0.3) } +
    scale_colour_manual(
      values = cat_colors, limits = cat_levels,
      labels = c(
        specific_to   = sprintf("specific_to (%d)",   get_n("specific_to")),
        enriched_in   = sprintf("enriched_in (%d)",   get_n("enriched_in")),
        deenriched_in = sprintf("deenriched_in (%d)", get_n("deenriched_in")),
        absent_in     = sprintf("absent_in (%d)",     get_n("absent_in")),
        NS            = "NS"
      ),
      name = "Category", drop = FALSE
    ) +
    labs(
      title    = sprintf("Transcript enrichment: %s", grp_name),
      subtitle = sprintf("n(%s)=%d vs n(other)=%d | BH-corrected Wilcoxon",
                         grp_name, n_group, n_other),
      x = "log2 fold change (group / other)",
      y = "-log10(BH-adjusted p-value)"
    ) +
    coord_cartesian(xlim = c(-x_lim, x_lim)) +
    theme_classic(base_size = 11) +
    theme(legend.position = "right")
}

##make a barplot with a summary per group of the different categories
make_summary_bar <- function(enrichment_all_dt, config_label, novel_only = FALSE) {
  cnt <- enrichment_all_dt[, .N, by = .(group, category)]
  grp_order <- unique(enrichment_all_dt$group)
  cnt[, group    := factor(group,    levels = rev(grp_order))]
  cnt[, category := factor(category, levels = rev(cat_levels))]

  title_txt <- sprintf(
    if (novel_only) "%s: Novel Transcript counts per group and category"
    else            "%s: Transcript counts per group and category",
    config_label
  )

  ggplot(cnt, aes(x = N, y = group, fill = category)) +
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(values = cat_colors, limits = rev(cat_levels), name = "Category") +
    labs(
      title = title_txt,
      x = "Number of transcripts", y = NULL
    ) +
    theme_classic(base_size = 11)
}

## ---- Main function -----
run_config <- function(config_label, groups_list, novel_summary_only = FALSE) {
  all_sample_ids <- unlist(groups_list, use.names = FALSE)
  ## Run all group comparisons in parallel — each is independent
  n_grps     <- length(groups_list)
  use_cores  <- min(N_CORES, n_grps)
  cat(sprintf("\n[%s] Running %d group comparisons on %d core(s)...\n",
              config_label, n_grps, use_cores))

  raw_results <- mclapply(names(groups_list), function(grp_name) {
    group_samps <- groups_list[[grp_name]]
    other_samps <- setdiff(all_sample_ids, group_samps)
    n1 <- length(group_samps)
    n2 <- length(other_samps)
    cat(sprintf("  [%s] %s (n=%d) vs other (n=%d)\n", config_label, grp_name, n1, n2))
    if (n1 == 0) return(NULL)

    res <- classify_group(esp_mat, group_samps, other_samps, transcript_ids, gene_ids)
    res[, group   := grp_name]
    res[, n_group := n1]
    res[, n_other := n2]
    res <- merge(res, gid2sym, by = "gene_ID", all.x = TRUE)
    res[is.na(gene_ID) | gene_ID == "NA", gene_symbol := NA_character_]
    res
  }, mc.cores = use_cores)

  names(raw_results) <- names(groups_list)
  all_results <- Filter(Negate(is.null), raw_results)

  if (length(all_results) == 0) {
    cat("No results for config", config_label, "— skipping outputs\n")
    return(invisible(NULL))
  }

  enrichment_all <- rbindlist(all_results, fill = TRUE)
  ##write tsvs
  tsv_path <- sprintf("%s_enrichment_all.tsv", config_label)
  fwrite(enrichment_all, tsv_path, sep = "\t")
  cat(sprintf("Wrote %s (%d rows)\n", tsv_path, nrow(enrichment_all)))
  ## write pdf
  pdf_path <- sprintf("%s_enrichment_plots.pdf", config_label)
  pdf(pdf_path, width = 10, height = 5)

  ## Summary bar chart — all categories, non-NS only, enriched/specific only
  ## optionally restricted to novel (ESPRESSO) transcripts, excluding known/reference ones
  summary_dt <- if (novel_summary_only) enrichment_all[grepl("^ESPRESSO", transcript_ID)] else enrichment_all
  print(make_summary_bar(summary_dt, config_label, novel_only = novel_summary_only))
  print(make_summary_bar(summary_dt[category != "NS"], config_label, novel_only = novel_summary_only))
  print(make_summary_bar(summary_dt[category %in% c("enriched_in", "specific_to")], config_label, novel_only = novel_summary_only))
  print(make_summary_bar(summary_dt[category == "specific_to"], config_label, novel_only = novel_summary_only))

  ##volcano plots
  for (grp_name in names(all_results)) {
    res <- all_results[[grp_name]]
    print(make_volcano(res, grp_name, res$n_group[1], res$n_other[1]))
  }
  invisible(dev.off())
  cat(sprintf("Wrote %s\n", pdf_path))

  invisible(enrichment_all)
}

## ── Run ────────────────────────────────────────────────────────────────────────

cat("\ntesting populations\n")
run_config("populations", build_populations(), novel_summary_only = TRUE)

cat("\ntesting splicing_factor_tumors\n")
run_config("splicing_factor_tumors", build_splicing_factor_tumors(), novel_summary_only = TRUE)

cat("\nbuilding splicing_factor_tumors summary table\n")
summary_dt <- build_splicing_factor_summary()
fwrite(summary_dt, "splicing_factor_tumors_summary.tsv", sep = "\t")
cat("Wrote splicing_factor_tumors_summary.tsv\n")

cat("\ncomputing splicing-factor-mutant transcript specificity\n")
report_splice_specific_pct()

cat("\n\nCompleted\n")
