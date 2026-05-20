library(tidyverse)
library(patchwork)

wilcox_p <- function(x, y, ...) {
  withCallingHandlers(
    wilcox.test(x, y, ...)$p.value,
    warning = function(w) {
      if (grepl("cannot compute exact p-value with ties", conditionMessage(w)))
        invokeRestart("muffleWarning")
    }
  )
}

## ---- Load data ----

## sqanti outputs
sqanti <- read_tsv("../sqanti_filtered.tsv.gz", show_col_types = FALSE) %>%
  select(isoform, associated_gene, predicted_NMD, coding, subcategory)

tpm <- read_tsv("../expression_matrix_tpm.tsv.gz", show_col_types = FALSE) %>%
  rename(isoform = transcript_ID) %>%
  select(-transcript_name, -gene_ID)

groups <- read_tsv("groups.txt", col_names = c("sample", "normal_tumor", "group"),
                   show_col_types = FALSE) %>%
  mutate(sample = as.character(sample))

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

## write out the proportions of NMD per sample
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

write_tsv(sample_props, "nmd_sample_proportions.tsv")
cat("Written: nmd_sample_proportions.tsv\n")

## spit out the stat for whether NMD and novel NMD proportions are higher in tumors
sample_groups <- sample_props %>%
  left_join(groups %>% select(sample, normal_tumor), by = "sample") %>%
  mutate(normal_tumor = if_else(
    is.na(normal_tumor) & str_starts(sample, "CD34"), "normal", normal_tumor
  )) %>%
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

## test whether nmd proportions are different within genes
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
  left_join(groups %>% select(sample, normal_tumor, group), by = "sample") %>%
  mutate(normal_tumor = if_else(
    is.na(normal_tumor) & str_starts(sample, "CD34"), "normal", normal_tumor
  ))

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

## get the genes with testable NMD fraction (normal vs tumor)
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


## criteria 1 - proteins where tumor is lower than normal
prot_long <- gene_names %>%
  inner_join(protein, by = "gene_name", relationship = "many-to-many") %>%
  distinct(gene_id, sample, .keep_all = TRUE)

prot_stats <- prot_long %>%
  group_by(gene_id) %>%
  filter(
    sum(!is.na(abundance[normal_tumor == "tumor"]))  >= 2,
    sum(!is.na(abundance[normal_tumor == "normal"])) >= 1 ##there are only 3, so this is pretty restrictive
  ) %>%
  summarise(
    prot.log2fc = log2(
      (mean(abundance[normal_tumor == "tumor"],  na.rm = TRUE) + 1) /
      (mean(abundance[normal_tumor == "normal"], na.rm = TRUE) + 1)
    ),
    prot.pval = tryCatch(
      wilcox_p(abundance[normal_tumor == "tumor"],
               abundance[normal_tumor == "normal"],
               alternative = "less"),
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(prot.fdr = p.adjust(prot.pval, method = "BH"))

# criteria 2 - mRNA, not lower in tumors than normals
mrna_stats <- gene_long %>%
  group_by(associated_gene) %>%
  summarise(
    expr.log2fc = log2(
      (median(total_gene_tpm[normal_tumor == "tumor"],  na.rm = TRUE) + 1) /
      (median(total_gene_tpm[normal_tumor == "normal"], na.rm = TRUE) + 1)
    ),
    expr.pval = tryCatch(
      wilcox_p(total_gene_tpm[normal_tumor == "tumor"],
               total_gene_tpm[normal_tumor == "normal"],
               alternative = "less"),
      error = function(e) NA
    ),
    .groups = "drop"
  ) %>%
  mutate(expr.fdr = p.adjust(expr.pval, method = "BH")) %>%
  select(gene_id = associated_gene, expr.log2fc, expr.fdr)

# ── 10. Gene NMD stats: tumor vs normal → nmd_gene_tumor_vs_normal_sig.tsv ───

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

# ── 11. Gene NMD stats: splicing mutant vs normal → nmd_gene_splicing_vs_normal_sig.tsv ──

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

# ── 12. Stat: genes with NMD up, mRNA stable, protein down ───────────────────

sig_joined <- gene_stats %>%
  filter(fdr < 0.1) %>%
  left_join(prot_stats %>% select(gene_id, prot.log2fc, prot.fdr), by = "gene_id") %>%
  left_join(mrna_stats, by = "gene_id")

n_integration <- sig_joined %>%
  filter(
    is.na(expr.fdr) | expr.fdr >= 0.1,
    !is.na(prot.fdr) & prot.fdr < 0.1
  ) %>%
  nrow()
cat(sprintf(
  "Genes with NMD increase + stable mRNA + lower protein (FDR < 0.1 each): %d\n",
  n_integration
))

# ── 13. Stat: AAMP novel NMD fraction in tumor samples ───────────────────────

aamp_id <- gene_names %>% filter(gene_name == "AAMP") %>% pull(gene_id)
aamp_tumor_novel <- gene_long %>%
  filter(associated_gene == aamp_id, normal_tumor == "tumor") %>%
  pull(novel_nmd_prop) %>%
  na.omit()

cat(sprintf(
  "AAMP: mean novel NMD fraction in tumor = %.0f%% (range %.0f%%–%.0f%%, n=%d)\n",
  mean(aamp_tumor_novel) * 100,
  min(aamp_tumor_novel)  * 100,
  max(aamp_tumor_novel)  * 100,
  length(aamp_tumor_novel)
))

# ── 14. Plots ─────────────────────────────────────────────────────────────────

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

## Plot 3: AAMP triplot
aamp_long <- gene_long %>%
  filter(associated_gene == aamp_id, normal_tumor %in% c("normal", "tumor")) %>%
  mutate(group = factor(normal_tumor, levels = c("normal", "tumor")))

aamp_prot <- prot_long %>%
  filter(gene_id == aamp_id, normal_tumor %in% c("normal", "tumor")) %>%
  mutate(group = factor(normal_tumor, levels = c("normal", "tumor")))

p3a <- ggplot(aamp_long, aes(x = group, y = nmd_prop * 100, fill = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
  scale_fill_manual(values = group_colors) +
  labs(x = NULL, y = "NMD % of gene TPM") +
  theme_bw() +
  theme(legend.position = "none")

p3b <- ggplot(aamp_long, aes(x = group, y = total_gene_tpm, fill = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
  scale_fill_manual(values = group_colors) +
  labs(x = NULL, y = "mRNA (TPM)") +
  theme_bw() +
  theme(legend.position = "none")

p3c <- ggplot(aamp_prot, aes(x = group, y = abundance, fill = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
  scale_fill_manual(values = group_colors) +
  labs(x = NULL, y = "Protein abundance (LFQ)") +
  theme_bw() +
  theme(legend.position = "none")

ggsave("plot_aamp_triplot.pdf",
       p3a + p3b + p3c + plot_annotation(title = "AAMP"),
       width = 9, height = 4)
cat("Written: plot_aamp_triplot.pdf\n")
