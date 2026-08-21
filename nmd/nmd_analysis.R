library(tidyverse)
library(patchwork)

## functions
## ----------------------
## run a two-sample test, silencing the ties error from wilcox or t-test
run_test <- function(x, y, method = c("wilcox", "t"), ...) {
  method <- match.arg(method)
  tryCatch(
    withCallingHandlers(
      if (method == "wilcox") wilcox.test(x, y, ...) else t.test(x, y, ...),
      warning = function(w) {
        if (grepl("cannot compute exact p-value with ties", conditionMessage(w)))
          invokeRestart("muffleWarning")
      }
    ),
    error = function(e) NULL
  )
}

wilcox_p <- function(x, y, ...) {
  test <- run_test(x, y, method = "wilcox", ...)
  if (is.null(test)) NA_real_ else test$p.value
}

## ---- Load data ----

## sqanti outputs
sqanti <- read_tsv("../sqanti_filtered.tsv.gz", show_col_types = FALSE) %>%
  select(isoform, associated_gene, predicted_NMD, coding, subcategory)

tpm <- read_tsv("../expression_matrix_tpm.tsv.gz", show_col_types = FALSE) %>%
  rename(isoform = transcript_ID) %>%
  select(-transcript_name, -gene_ID)
sample_cols <- setdiff(names(tpm), "isoform")

groups <- read_tsv("groups.txt", col_names = c("sample", "normal_tumor", "group"),
                   show_col_types = FALSE) %>%
  mutate(sample = as.character(sample))

## canonical per-sample normal/tumor classification, used everywhere below.
## CD34 samples are listed as "normal"
sample_classification <- tibble(sample = sample_cols) %>%
  left_join(groups %>% select(sample, normal_tumor, group), by = "sample") %>%
  mutate(normal_tumor = if_else(
    is.na(normal_tumor) & str_starts(sample, "CD34"), "normal", normal_tumor
  ))

## mapping from transcripts to genes from ens95
gene_names <- read_tsv("gene_id_mapping.ens95.tsv", show_col_types = FALSE) %>%
  rename(gene_id = `Gene stable ID`, gene_name = `HGNC symbol`) %>%
  distinct(gene_id, .keep_all = TRUE)

## proteomics abundance from LFQ
prot_raw <- read_tsv("protein_lfq.tsv", show_col_types = FALSE) %>%
  rename(
    `CD34-RO03938-dn` = HD4_CD34,
    `CD34-RO03958-dn` = HD5_CD34,
    `CD34-pos-051023` = HD6_CD34
  )

protein <- prot_raw %>%
  pivot_longer(-Protein, names_to = "sample", values_to = "abundance") %>%
  rename(gene_name = Protein) %>%
  mutate(normal_tumor = if_else(str_detect(sample, "CD34"), "normal", "tumor"))

## gather stats from sqanti: coding ORF % and NMD rate 
novel_tx <- sqanti %>% filter(str_starts(isoform, "ESPRESSO"))
pct_novel_coding <- mean(novel_tx$coding == "coding", na.rm = TRUE) * 100
cat(sprintf("Novel transcripts with protein-coding ORFs: %.1f%%\n", pct_novel_coding))

nmd_contingency <- sqanti %>%
  mutate(
    is_novel = str_starts(isoform, "ESPRESSO"),
    is_nmd   = predicted_NMD == TRUE & !is.na(predicted_NMD)
  ) %>%
  count(is_novel, is_nmd) %>%
  pivot_wider(names_from = is_nmd, values_from = n, values_fill = 0) %>%
  select(`FALSE`, `TRUE`) %>%
  as.matrix()

chi_res <- chisq.test(nmd_contingency)
pval_str <- if (chi_res$p.value == 0) "< 2.2e-16" else sprintf("%.2e", chi_res$p.value)
cat(sprintf("NMD rate novel vs known transcripts (chi-square): p %s\n", pval_str))

## Create a tpm matrix that also has the NMD/novel annotations
tx <- tpm %>%
  left_join(sqanti %>% select(isoform, associated_gene, predicted_NMD), by = "isoform") %>%
  mutate(
    is_novel     = str_starts(isoform, "ESPRESSO"),
    is_nmd       = predicted_NMD == TRUE & !is.na(predicted_NMD),
    is_novel_nmd = is_novel & is_nmd
  )

tx_long <- tx %>%
  pivot_longer(where(is.numeric), names_to = "sample", values_to = "tpm")

## calculate the proportions of NMD per sample
sample_props <- tx_long %>%
  group_by(sample) %>%
  summarise(
    total_tpm      = sum(tpm, na.rm = TRUE),
    nmd_tpm        = sum(tpm[is_nmd],       na.rm = TRUE),
    novel_nmd_tpm  = sum(tpm[is_novel_nmd], na.rm = TRUE),
    prop_nmd       = nmd_tpm       / total_tpm,
    prop_novel_nmd = novel_nmd_tpm / total_tpm,
    .groups = "drop"
  )

## write_tsv(sample_props, "nmd_sample_proportions.tsv")
## cat("Written: nmd_sample_proportions.tsv\n")

## spit out the stat for whether NMD and novel NMD proportions are higher in tumors
sample_groups <- sample_props %>%
  left_join(sample_classification %>% select(sample, normal_tumor), by = "sample") %>%
  filter(normal_tumor %in% c("normal", "tumor"))

nt_pvals <- c(
  nmd       = wilcox_p(sample_groups$prop_nmd[sample_groups$normal_tumor == "tumor"],
                       sample_groups$prop_nmd[sample_groups$normal_tumor == "normal"],
                       alternative = "greater"),
  novel_nmd = wilcox_p(sample_groups$prop_novel_nmd[sample_groups$normal_tumor == "tumor"],
                       sample_groups$prop_novel_nmd[sample_groups$normal_tumor == "normal"],
                       alternative = "greater")
)
nt_fdr <- p.adjust(nt_pvals, method = "BH")
cat(sprintf("NMD proportion higher in tumor vs normal (Wilcoxon FDR):       %.2e\n", nt_fdr["nmd"]))
cat(sprintf("Novel NMD proportion higher in tumor vs normal (Wilcoxon FDR): %.2e\n", nt_fdr["novel_nmd"]))

## test whether nmd proportions are different within specific genes
gene_long <- tx_long %>%
  group_by(associated_gene, sample, is_nmd) %>%
  summarise(tpm = sum(tpm, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = is_nmd, values_from = tpm,
              names_prefix = "nmd_", values_fill = 0) %>%
  rename(nmd_tpm = nmd_TRUE, non_nmd_tpm = nmd_FALSE) %>%
  mutate(
    total_gene_tpm = nmd_tpm + non_nmd_tpm,
    nmd_prop       = nmd_tpm / total_gene_tpm
  ) %>%
  left_join(sample_classification, by = "sample")

gene_novel_nmd <- tx_long %>%
  filter(is_nmd, is_novel) %>%
  group_by(associated_gene, sample) %>%
  summarise(novel_nmd_tpm = sum(tpm, na.rm = TRUE), .groups = "drop")

gene_long <- gene_long %>%
  left_join(gene_novel_nmd, by = c("associated_gene", "sample")) %>%
  mutate(
    novel_nmd_tpm  = replace_na(novel_nmd_tpm, 0),
    novel_nmd_prop = if_else(nmd_tpm > 0, novel_nmd_tpm / nmd_tpm, NA_real_)
  )

## get the genes with testable NMD fraction in protein data (normal vs tumor)
prot_genes <- gene_long %>%
  mutate(grp = if_else(normal_tumor == "normal", "ctrl", "case")) %>%
  group_by(associated_gene) %>%
  summarise(
    n_unique = n_distinct(nmd_prop[!is.nan(nmd_prop) & !is.na(nmd_prop)]),
    n_case   = sum(grp == "case"),
    n_ctrl   = sum(grp == "ctrl"),
    .groups  = "drop"
  ) %>%
  filter(n_unique > 1, n_case >= 2 | n_ctrl >= 2) %>% #has at least 2 cases in nrm and tum
    pull(associated_gene)
cat(sprintf("Genes testable in TPM NMD analysis (prot_genes filter): %d\n", length(prot_genes)))

prot_long <- gene_names %>%
  inner_join(protein, by = "gene_name", relationship = "many-to-many") %>%
  distinct(gene_id, sample, .keep_all = TRUE)

#this is the FDR to use when deciding when an isoform shift is significant
SHIFT_FDR_THRESH <- 0.1

## generic function to compare two groups.  takes in matrix and columns
## for each group. can do t or wilcoxon test.
## no use comparing groups with too few samples, so set min-n (default 3)
## fc_stat controls whether log2fc uses the median or mean of each group.
run_group_test <- function(mat, cols_a, cols_b, method = c("wilcox", "t"),
                            eps = 1e-4, min_n = 3,
                            fc_stat = c("median", "mean"),
                            alternative = "two.sided") {
  method  <- match.arg(method)
  fc_stat <- match.arg(fc_stat)
  fc_fun  <- if (fc_stat == "median") median else mean
  n <- nrow(mat)
  pval <- log2fc <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    a <- mat[i, cols_a]; a <- a[!is.na(a)]
    b <- mat[i, cols_b]; b <- b[!is.na(b)]
    if (sum(a > 0) < min_n || sum(b > 0) < min_n) next
    if (length(unique(c(a, b))) < 2) next
    test <- run_test(a, b, method = method, alternative = alternative)
    if (is.null(test)) next
    pval[i]   <- test$p.value
    log2fc[i] <- log2((fc_fun(a) + eps) / (fc_fun(b) + eps))
  }
  tibble(pval = pval, log2fc = log2fc)
}

tumor_cols  <- sample_groups$sample[sample_groups$normal_tumor == "tumor"]
normal_cols <- sample_groups$sample[sample_groups$normal_tumor == "normal"]

## Protein test: tumor (case) vs CD34/normal (ctrl)
## is protein level different/down?
prot_gene_ids <- unique(prot_long$gene_id)

prot_wide <- prot_long %>%
  distinct(gene_id, sample, abundance) %>%
  pivot_wider(names_from = sample, values_from = abundance)
prot_mat <- as.matrix(prot_wide %>% select(-gene_id))
rownames(prot_mat) <- prot_wide$gene_id

ctrl_cols <- protein %>% filter(normal_tumor == "normal") %>% distinct(sample) %>% pull(sample) %>%
  intersect(colnames(prot_mat))
case_cols <- setdiff(colnames(prot_mat), ctrl_cols)

prot_shift_res <- run_group_test(prot_mat, case_cols, ctrl_cols, method = "t",
                                  eps = 1e-6, fc_stat = "mean") %>%
  rename(prot.pval = pval, prot.log2fc = log2fc) %>%
  mutate(
    gene_id         = prot_wide$gene_id,
    prot.fdr        = p.adjust(prot.pval, method = "BH"),
    protein_changed = !is.na(prot.fdr) & prot.fdr < SHIFT_FDR_THRESH,
    protein_down    = !is.na(prot.fdr) & prot.fdr < SHIFT_FDR_THRESH & prot.log2fc < 0
  )
cat(sprintf("Protein test - genes with protein data: %d | testable: %d | significant (FDR<%.2f): %d\n",
            nrow(prot_shift_res), sum(!is.na(prot_shift_res$prot.pval)), SHIFT_FDR_THRESH,
            sum(prot_shift_res$protein_changed, na.rm = TRUE)))

## mRNA test: grab the total gene TPM for all genes with protein data, then
## find any that are not significantly decreased (keep equal or up)
tx_shift <- tx %>%
  filter(!is.na(associated_gene), associated_gene != "", !str_starts(associated_gene, "novelGene"),
         associated_gene %in% prot_gene_ids)

gene_tpm_wide <- tx_shift %>%
  group_by(associated_gene) %>%
  summarise(across(all_of(sample_cols), ~ sum(.x, na.rm = TRUE)), .groups = "drop")
gene_mat <- as.matrix(gene_tpm_wide %>% select(-associated_gene))
rownames(gene_mat) <- gene_tpm_wide$associated_gene

mrna_shift_res <- run_group_test(gene_mat, tumor_cols, normal_cols, method = "wilcox",
                                  eps = 1, fc_stat = "median") %>%
  rename(mrna.pval = pval, mrna.log2fc = log2fc) %>%
  mutate(
    associated_gene    = gene_tpm_wide$associated_gene,
    mrna.fdr           = p.adjust(mrna.pval, method = "BH"),
    ## two-sided test, filtered by sign.  Looking to remove genes that are "not decreased"
    ## so both significant AND decreased in tumor; untestable genes are excluded
    mrna_not_decreased = !is.na(mrna.fdr) & !(mrna.fdr < SHIFT_FDR_THRESH & mrna.log2fc < 0)
  )
cat(sprintf("mRNA test - genes tested: %d | not significantly decreased: %d\n",
            sum(!is.na(mrna_shift_res$mrna.pval)), sum(mrna_shift_res$mrna_not_decreased, na.rm = TRUE)))

# Gene NMD stats: tumor vs normal
testable_genes <- gene_long %>%
  filter(nmd_tpm > 0, !str_starts(associated_gene, "novelGene"),
         associated_gene %in% prot_genes) %>%
  count(associated_gene) %>%
  filter(n >= 3) %>%
  pull(associated_gene)

gene_stats <- gene_long %>%
  filter(associated_gene %in% testable_genes) %>%
  group_by(associated_gene) %>%
  summarise(
    median_nmd_tpm     = median(nmd_tpm,                            na.rm = TRUE),
    median_non_nmd_tpm = median(non_nmd_tpm,                        na.rm = TRUE),
    median_nmd_prop    = median(nmd_prop,                           na.rm = TRUE),
    median_prop_tumor  = median(nmd_prop[normal_tumor == "tumor"],  na.rm = TRUE),
    median_prop_normal = median(nmd_prop[normal_tumor == "normal"], na.rm = TRUE),
    p_value = tryCatch(
      wilcox_p(nmd_prop[normal_tumor == "tumor"],
               nmd_prop[normal_tumor == "normal"],
               alternative = "greater"),
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    log2fc = log2((median_prop_tumor + 1e-6) / (median_prop_normal + 1e-6)),
    fdr    = p.adjust(p_value, method = "BH")
  ) %>%
  left_join(gene_names, by = c("associated_gene" = "gene_id")) %>%
  select(
    gene_id               = associated_gene,
    gene_name,
    median_nmd_tpm,
    median_non_nmd_tpm,
    median_nmd_proportion = median_nmd_prop,
    log2fc,
    p_value,
    fdr
  ) %>%
  arrange(fdr, p_value)

n_sig_tumor <- sum(gene_stats$fdr < 0.05, na.rm = TRUE)
cat(sprintf("Genes tested (tumor vs normal): %d\n", length(testable_genes)))
cat(sprintf("Genes with significantly higher NMD in tumor vs normal (FDR < 0.05): %d\n", n_sig_tumor))
write_tsv(filter(gene_stats, fdr < 0.05), "nmd_gene_tumor_vs_normal_sig.tsv")
cat("Written: nmd_gene_tumor_vs_normal_sig.tsv\n")

# Gene NMD stats: splicing mutant vs normal 
splicing_groups <- c("SF3B1", "SRSF2", "U2AF1_Q157P", "U2AF1_S34")

gene_long_spl <- gene_long %>%
  filter(normal_tumor == "normal" | group %in% splicing_groups) %>%
  mutate(spl_group = if_else(normal_tumor == "normal", "normal", "splicing_mutant"))

testable_genes_spl <- gene_long_spl %>%
  filter(nmd_tpm > 0, !str_starts(associated_gene, "novelGene"),
         associated_gene %in% prot_genes) %>%
  count(associated_gene) %>%
  filter(n >= 3) %>%
  pull(associated_gene)

gene_stats_spl <- gene_long_spl %>%
  filter(associated_gene %in% testable_genes_spl) %>%
  group_by(associated_gene) %>%
  summarise(
    median_nmd_tpm     = median(nmd_tpm,                                  na.rm = TRUE),
    median_non_nmd_tpm = median(non_nmd_tpm,                              na.rm = TRUE),
    median_nmd_prop    = median(nmd_prop,                                  na.rm = TRUE),
    median_prop_spl    = median(nmd_prop[spl_group == "splicing_mutant"], na.rm = TRUE),
    median_prop_normal = median(nmd_prop[spl_group == "normal"],          na.rm = TRUE),
    p_value = tryCatch(
      wilcox_p(nmd_prop[spl_group == "splicing_mutant"],
               nmd_prop[spl_group == "normal"],
               alternative = "greater"),
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    log2fc = log2((median_prop_spl + 1e-6) / (median_prop_normal + 1e-6)),
    fdr    = p.adjust(p_value, method = "BH")
  ) %>%
  left_join(gene_names, by = c("associated_gene" = "gene_id")) %>%
  select(
    gene_id               = associated_gene,
    gene_name,
    median_nmd_tpm,
    median_non_nmd_tpm,
    median_nmd_proportion = median_nmd_prop,
    log2fc,
    p_value,
    fdr
  ) %>%
  arrange(fdr, p_value)

n_sig_spl <- sum(gene_stats_spl$fdr < 0.05, na.rm = TRUE)
cat(sprintf("Genes tested (splicing mutant vs normal): %d\n", length(testable_genes_spl)))
cat(sprintf("Genes with significantly higher NMD in splicing mutant vs normal (FDR < 0.05): %d\n", n_sig_spl))
write_tsv(filter(gene_stats_spl, fdr < 0.05), "nmd_gene_splicing_vs_normal_sig.tsv")
cat("Written: nmd_gene_splicing_vs_normal_sig.tsv\n")

# genes with NMD up, mRNA stable, protein down
sig_joined <- gene_stats %>%
  filter(fdr < 0.1) %>%
  left_join(prot_shift_res %>% select(gene_id, prot.log2fc, prot.fdr, protein_down), by = "gene_id") %>%
  left_join(mrna_shift_res %>% select(associated_gene, mrna_not_decreased),
            by = c("gene_id" = "associated_gene"))

n_integration <- sig_joined %>%
  filter(mrna_not_decreased == TRUE, protein_down == TRUE) %>%
  nrow()
cat(sprintf(
  "Genes with NMD increase + stable mRNA + lower protein (FDR < 0.1 each): %d\n",
  n_integration
))

## Novel isoform usage shift vs protein change: select data 
## Criteria: mRNA not significantly decreased in tumor, novel isoform usage
## significantly shifted (either direction), protein significantly changed
## (tumor vs CD34, the only protein normal).
cat(sprintf("Shift analysis - transcripts in protein-testable genes: %d (%d genes)\n",
            nrow(tx_shift), n_distinct(tx_shift$associated_gene)))

## novel isoform usage-shift test (two-sided: tumor vs normal, either direction)
tx_novel_shift <- tx_shift %>% filter(!is.na(is_nmd), is_novel)
tx_mat <- as.matrix(tx_novel_shift %>% select(all_of(sample_cols)))
rownames(tx_mat) <- tx_novel_shift$isoform

gene_total_for_tx <- gene_mat[tx_novel_shift$associated_gene, , drop = FALSE]
frac_mat <- tx_mat / gene_total_for_tx
frac_mat[!is.finite(frac_mat)] <- NA

mean_tumor_frac  <- suppressWarnings(apply(frac_mat[, tumor_cols,  drop = FALSE], 1, mean, na.rm = TRUE))
mean_normal_frac <- suppressWarnings(apply(frac_mat[, normal_cols, drop = FALSE], 1, mean, na.rm = TRUE))

usage_res <- run_group_test(frac_mat, tumor_cols, normal_cols, method = "wilcox",
                             eps = 1e-6, fc_stat = "mean", alternative = "two.sided") %>%
  rename(usage.pval = pval, usage.log2fc = log2fc) %>%
  mutate(
    isoform          = tx_novel_shift$isoform,
    associated_gene  = tx_novel_shift$associated_gene,
    is_nmd           = tx_novel_shift$is_nmd,
    mean_tumor_frac  = mean_tumor_frac,
    mean_normal_frac = mean_normal_frac,
    usage.fdr        = p.adjust(usage.pval, method = "BH"),
    usage_shift      = !is.na(usage.fdr) & usage.fdr < SHIFT_FDR_THRESH
  )
cat(sprintf("Shift analysis - novel transcripts tested: %d | significantly shifted, either direction (FDR<%.2f): %d\n",
            sum(!is.na(usage_res$usage.pval)), SHIFT_FDR_THRESH, sum(usage_res$usage_shift, na.rm = TRUE)))

## combine all three criteria and filter
shift_results <- usage_res %>%
  left_join(mrna_shift_res %>% select(associated_gene, mrna.pval, mrna.log2fc, mrna.fdr, mrna_not_decreased),
            by = "associated_gene") %>%
  left_join(prot_shift_res %>% select(gene_id, prot.pval, prot.log2fc, prot.fdr, protein_changed),
            by = c("associated_gene" = "gene_id")) %>%
  left_join(gene_names, by = c("associated_gene" = "gene_id"))

filtered_shifts <- shift_results %>%
  filter(mrna_not_decreased == TRUE, usage_shift == TRUE, protein_changed == TRUE)

cat(sprintf("Novel isoforms meeting all 3 criteria (mRNA stable, usage shifted, protein changed): %d\n",
            nrow(filtered_shifts)))

## bottom-right quadrant: isoform usage up in tumor AND protein down in tumor -
## the quadrant consistent with NMD-mediated loss of protein (increased decay
## of the isoform coincides with less protein from that gene)
bottom_right <- filtered_shifts %>%
  filter(usage.log2fc > 0, prot.log2fc < 0)

cat(sprintf("Bottom-right quadrant (usage up, protein down): %d transcripts\n", nrow(bottom_right)))
write_tsv(bottom_right, "nmd_shifts_bottom_right_quadrant.tsv")
cat("Written: nmd_shifts_bottom_right_quadrant.tsv\n")

## is_nmd enriched in the bottom-right quadrant vs the rest of filtered_shifts?
nmd_enrichment_tab <- filtered_shifts %>%
  mutate(in_bottom_right = usage.log2fc > 0 & prot.log2fc < 0) %>%
  count(in_bottom_right, is_nmd) %>%
  pivot_wider(names_from = is_nmd, values_from = n, values_fill = 0) %>%
  arrange(desc(in_bottom_right)) %>%
  select(`TRUE`, `FALSE`) %>%
  as.matrix()
rownames(nmd_enrichment_tab) <- c("bottom_right", "rest")

nmd_enrichment_test <- fisher.test(nmd_enrichment_tab)
cat(sprintf(
  "NMD transcripts in bottom-right quadrant: %d/%d (%.1f%%) vs %d/%d (%.1f%%) elsewhere | Fisher's exact p = %.3f\n",
  nmd_enrichment_tab["bottom_right", "TRUE"], sum(nmd_enrichment_tab["bottom_right", ]),
  100 * nmd_enrichment_tab["bottom_right", "TRUE"] / sum(nmd_enrichment_tab["bottom_right", ]),
  nmd_enrichment_tab["rest", "TRUE"], sum(nmd_enrichment_tab["rest", ]),
  100 * nmd_enrichment_tab["rest", "TRUE"] / sum(nmd_enrichment_tab["rest", ]),
  nmd_enrichment_test$p.value
))

## make plots
group_colors <- c(normal = "#4BACC6", tumor = "#E06666")

## Plots 1 & 2: sample-level NMD proportions (normal vs tumor)
plot_data <- sample_groups %>%
  mutate(group = factor(normal_tumor, levels = c("normal", "tumor")))

p1 <- ggplot(plot_data, aes(x = group, y = prop_nmd * 100, fill = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
  scale_fill_manual(values = group_colors) +
  labs(x = NULL, y = "% of total TPM", title = "All NMD transcripts") +
  theme_bw() +
  theme(legend.position = "none")

p2 <- ggplot(plot_data, aes(x = group, y = prop_novel_nmd * 100, fill = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
  scale_fill_manual(values = group_colors) +
  labs(x = NULL, y = "% of total TPM", title = "Novel NMD transcripts") +
  theme_bw() +
  theme(legend.position = "none")

ggsave("plot_nmd_proportions.pdf", p1 | p2, width = 7, height = 5)
cat("Written: plot_nmd_proportions.pdf\n")

## Plot 3: novel isoform usage shift vs protein change (quadrant plot)
nmd_colours <- c(`TRUE` = "#D6604D", `FALSE` = "#4393C3")

p3 <- ggplot(filtered_shifts, aes(x = usage.log2fc, y = prot.log2fc, colour = factor(is_nmd))) +
  geom_point(size = 2, alpha = 0.75) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = nmd_colours, name = "Predicted NMD") +
  labs(title = "Novel isoform usage shift vs protein change",
       subtitle = "mRNA not significantly decreased  |  novel isoform significantly shifted, either direction  |  protein significantly changed",
       x = "log2FC isoform usage (tumor vs normal)",
       y = "log2FC protein (tumor vs CD34)") +
  theme_classic(base_size = 12)

ggsave("plot_nmd_shifts_quadrant.pdf", p3, width = 7, height = 6)
cat("Written: plot_nmd_shifts_quadrant.pdf\n")
