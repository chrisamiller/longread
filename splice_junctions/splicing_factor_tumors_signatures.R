suppressPackageStartupMessages({
    library(data.table)
    library(rtracklayer)
    library(Rsamtools)
    library(Biostrings)
    library(ggplot2)
    library(patchwork)
})

## input files
ENRICHMENT_TSV <- "../tx_enrichment/splicing_factor_tumors_enrichment_all.tsv"
GTF_FILE       <- "../assembly_plus_ensembl95.gtf.bz2"
FASTA_FILE     <- "../b38.fa.gz"
FILTER_PY      <- "filter_gtf.py"
OUTFILE        <- "splicing_factor_tumors_signatures.tsv"
TMP_DIR        <- "/tmp"
MAX_LEN        <- 300

for (f in c(ENRICHMENT_TSV, GTF_FILE, FASTA_FILE, FILTER_PY))
    if (!file.exists(f)) stop("Required file not found: ", f, call. = FALSE)
dir.create(TMP_DIR, showWarnings = FALSE)

#for reproducibility, use a seed
set.seed(314170)

## Load enrichment, filter to enriched categories
enriched_all <- fread(ENRICHMENT_TSV)
enriched     <- enriched_all[category %in% c("enriched_in", "specific_to")]

## Read in the GTF grabbing enriched transcripts and ensembl exons
tx_ids       <- unique(enriched$transcript_ID)
id_file      <- file.path(TMP_DIR, "tx_ids.txt")
gtf_filt     <- file.path(TMP_DIR, "enriched_transcripts.gtf")
gtf_ens_filt <- file.path(TMP_DIR, "ensembl_exons.gtf")
writeLines(tx_ids, id_file)
#run the gtf parsing in python, since the R implementation would be complicated
ret <- system2("python3",
               args = c(shQuote(FILTER_PY), shQuote(GTF_FILE),
                        shQuote(id_file), shQuote(gtf_filt), shQuote(gtf_ens_filt)))
if (ret != 0) stop("filter_gtf.py failed.", call. = FALSE)

## go through the GTF, getting all of the junctions from exons of enriched transcripts
gtf_enriched <- import(gtf_filt)
exon_dt <- as.data.table(as.data.frame(gtf_enriched[gtf_enriched$type == "exon"]))[
    , .(seqnames = as.character(seqnames), start, end,
        strand = as.character(strand), transcript_id)]
setorder(exon_dt, transcript_id, start)

multi_tx  <- exon_dt[, .N, by = transcript_id][N >= 2, transcript_id]
junctions <- exon_dt[transcript_id %in% multi_tx][, {
    str         <- strand[1]
    lower_end   <- end[-.N]
    upper_start <- start[-1]
    if (str == "+") #handle strandedness
        data.table(donor_pos = lower_end,   acceptor_pos = upper_start,
                   seqnames = seqnames[1], strand = str)
    else #str == "-"
        data.table(donor_pos = upper_start, acceptor_pos = lower_end,
                   seqnames = seqnames[1], strand = str)
}, by = transcript_id]
#create an id for the junction that uses chr, pos, strand
junctions[, junction_id := paste0(seqnames, ":",
                                   pmin(donor_pos, acceptor_pos), "-",
                                   pmax(donor_pos, acceptor_pos), ":", strand)]
junctions <- merge(junctions,
                   unique(enriched[, .(transcript_ID, gene_ID, gene_symbol,
                                       log2fc, padj, group)]),
                   by.x = "transcript_id", by.y = "transcript_ID", all.x = TRUE)

## now handle ensembl reference junctions and create per-gene site lookup tables
ens_exon_dt <- as.data.table(as.data.frame(import(gtf_ens_filt)))[
    , .(seqnames = as.character(seqnames), start, end,
        strand = as.character(strand), transcript_id, gene_id)]
setorder(ens_exon_dt, transcript_id, start)

multi_ens     <- ens_exon_dt[, .N, by = transcript_id][N >= 2, transcript_id]
ref_junctions <- ens_exon_dt[transcript_id %in% multi_ens][, {
    str         <- strand[1]
    gid         <- gene_id[1]
    lower_end   <- end[-.N]
    upper_start <- start[-1]
    ##handle both strands
    if (str == "+")
        data.table(donor_pos = lower_end,   acceptor_pos = upper_start,
                   seqnames = seqnames[1], strand = str, gene_id = gid)
    else ## str == "-"
        data.table(donor_pos = upper_start, acceptor_pos = lower_end,
                   seqnames = seqnames[1], strand = str, gene_id = gid)
}, by = transcript_id]
#same id format
ref_junctions[, junction_id := paste0(seqnames, ":",
                                       pmin(donor_pos, acceptor_pos), "-",
                                       pmax(donor_pos, acceptor_pos), ":", strand)]

ref_junction_set <- unique(ref_junctions$junction_id)
##set up tables of all the reference donor and acceptors
ref_donor_tbl <- unique(ref_junctions[, .(
    gene_id, donor_uid = paste0(seqnames, ":", donor_pos, ":", strand))])
setkey(ref_donor_tbl, gene_id, donor_uid)

ref_acceptor_tbl <- unique(ref_junctions[, .(
    gene_id, acceptor_uid = paste0(seqnames, ":", acceptor_pos, ":", strand))])
setkey(ref_acceptor_tbl, gene_id, acceptor_uid)

## go through the junctions, classifing them as novel or known and by type
junctions[, is_novel     := !(junction_id %in% ref_junction_set)]
junctions[, donor_uid    := paste0(seqnames, ":", donor_pos,    ":", strand)]
junctions[, acceptor_uid := paste0(seqnames, ":", acceptor_pos, ":", strand)]
junctions[, novel_donor    := TRUE]
junctions[, novel_acceptor := TRUE]
junctions[ref_donor_tbl,    novel_donor    := FALSE, on = .(gene_ID = gene_id, donor_uid)]
junctions[ref_acceptor_tbl, novel_acceptor := FALSE, on = .(gene_ID = gene_id, acceptor_uid)]
junctions[, junction_type := fcase(
     novel_donor &  novel_acceptor, "NE",  ##novel exon
     novel_donor & !novel_acceptor, "A5SS", ##alt 3' SS
    !novel_donor &  novel_acceptor, "A3SS", ##alt 5' SS
    default = "NJ" ## novel junction
)]

novel_junctions <- junctions[is_novel == TRUE]

## deduplicate so there's only one row per junction - keep the one with the highest log2fc as representative
groups_per_junc <- novel_junctions[, .(
    groups_enriched_in = paste(sort(unique(na.omit(group))), collapse = ",")
), by = junction_id]
usage_per_junc <- novel_junctions[, .(
    n_isoforms_using = uniqueN(transcript_id)), by = junction_id]

junc_uniq <- novel_junctions[order(-log2fc)][!duplicated(junction_id)]
junc_uniq <- merge(junc_uniq, usage_per_junc,  by = "junction_id")
junc_uniq <- merge(junc_uniq, groups_per_junc, by = "junction_id")
junc_uniq[, intron_len := abs(donor_pos - acceptor_pos)]

## Look at exon sequences for SRSF2 CCNG/GGNG motifs
fa <- FaFile(FASTA_FILE)

donor_to_exon_start    <- exon_dt[, .(exon_start = start),
                                      keyby = .(transcript_id, donor_pos    = end)]
acceptor_to_exon_end   <- exon_dt[, .(exon_end   = end),
                                      keyby = .(transcript_id, acceptor_pos = start)]
exon_start_to_exon_end <- exon_dt[, .(exon_end   = end),
                                      keyby = .(transcript_id, exon_start   = start)]

get_regulated_seq <- function(jtype, chr, donor, acceptor, strand, rep_tx) {
    if (jtype == "NE") {
        up   <- get_regulated_seq("A5SS", chr, donor, acceptor, strand, rep_tx)
        down <- get_regulated_seq("A3SS", chr, donor, acceptor, strand, rep_tx)
        if (is.na(up) && is.na(down)) return(NA)
        return(paste0(if (is.na(up)) "" else up, "NNNN",
                      if (is.na(down)) "" else down))
    }
    if (strand == "+") {
        if (jtype == "A5SS") {
            exon_s <- donor_to_exon_start[.(rep_tx, donor), exon_start, nomatch = NA]
            if (is.na(exon_s)) exon_s <- donor - MAX_LEN + 1
            g_start <- max(exon_s, donor - MAX_LEN + 1); g_end <- donor
        } else {
            exon_e <- acceptor_to_exon_end[.(rep_tx, acceptor), exon_end, nomatch = NA]
            if (is.na(exon_e)) exon_e <- acceptor + MAX_LEN
            g_start <- acceptor; g_end <- min(exon_e, acceptor + MAX_LEN - 1)
        }
    } else {
        if (jtype == "A5SS") {
            exon_e <- exon_start_to_exon_end[.(rep_tx, donor), exon_end, nomatch = NA]
            if (is.na(exon_e)) exon_e <- donor + MAX_LEN - 1
            g_start <- donor; g_end <- min(exon_e, donor + MAX_LEN - 1)
        } else {
            exon_s <- donor_to_exon_start[.(rep_tx, acceptor), exon_start, nomatch = NA]
            if (is.na(exon_s)) exon_s <- acceptor - MAX_LEN + 1
            g_start <- max(exon_s, acceptor - MAX_LEN + 1); g_end <- acceptor
        }
    }
    if (g_end < g_start || g_start < 1) return(NA)
    gr  <- GRanges(seqnames = chr, ranges = IRanges(start = g_start, end = g_end))
    seq <- tryCatch(as.character(scanFa(fa, gr)[[1]]), error = function(e) return(NA))
    if (is.na(seq) || seq == "") return(NA)
    if (strand == "-") seq <- as.character(reverseComplement(DNAString(seq)))
    return(seq)
}
## count how many times a given motif is seen (CCNG/GGNG)
count_motif <- function(seq_vec, pattern) {
    return(vapply(seq_vec, function(s) {
        if (is.na(s) || nchar(s) == 0) return(0L)
        return(lengths(regmatches(s, gregexpr(pattern, s, perl = TRUE))))
    }, integer(1)))
}

junc_uniq[, ese_seq := mapply(get_regulated_seq,
    junction_type, seqnames, donor_pos, acceptor_pos, strand, transcript_id)]
junc_uniq[, n_ccng := count_motif(ese_seq, "CC[ACGT]G")]
junc_uniq[, n_ggng := count_motif(ese_seq, "GG[ACGT]G")]
junc_uniq[, ccng_ratio := fifelse(
    n_ccng + n_ggng > 0, n_ccng / (n_ccng + n_ggng), NA)]
junc_uniq[, motif_class := fcase(
    is.na(ccng_ratio), "No CCNG/GGNG",
    ccng_ratio > 0.6,  "CCNG-enriched",
    ccng_ratio < 0.4,  "GGNG-enriched",
    default            = "Mixed (0.4-0.6)"
)]

## calculate a background CCNG/GGNG distribution for comparison from 5000 exons
bg_genes <- unique(c(
    ens_exon_dt[transcript_id %in%
        junc_uniq[startsWith(transcript_id, "ENST"), transcript_id], gene_id],
    na.omit(junc_uniq$gene_ID)
))
bg_exons <- ens_exon_dt[gene_id %in% bg_genes][end - start + 1 >= 20]
if (nrow(bg_exons) > 5000) bg_exons <- bg_exons[sample(.N, 5000)]

bg_exons[, ese_seq := mapply(function(chr, g_start, g_end, str) {
    g_end_cap <- min(g_end, g_start + MAX_LEN - 1)
    if (g_start < 1 || g_end_cap < g_start) return(NA)
    gr  <- GRanges(seqnames = chr, ranges = IRanges(start = g_start, end = g_end_cap))
    seq <- tryCatch(as.character(scanFa(fa, gr)[[1]]), error = function(e) return(NA))
    if (is.na(seq)) return(NA)
    if (str == "-") seq <- as.character(reverseComplement(DNAString(seq)))
    return(seq)
}, seqnames, start, end, strand)]

bg_exons[, n_ccng_bg     := count_motif(ese_seq, "CC[ACGT]G")]
bg_exons[, n_ggng_bg     := count_motif(ese_seq, "GG[ACGT]G")]
bg_exons[, ccng_ratio_bg := fifelse(
    n_ccng_bg + n_ggng_bg > 0,
    n_ccng_bg / (n_ccng_bg + n_ggng_bg), NA)]
bg_ccng_vals <- na.omit(bg_exons$ccng_ratio_bg)

## now test U2AF1 3'SS motifs, only looking at A3SS sites
## grabs 4 bases [-3,-2,-1,+1] from the fasta, considering strandedness
get_ss3_seq <- function(chr, acceptor, strand) {
    if (strand == "+") { g_start <- acceptor - 3; g_end <- acceptor      }
    else               { g_start <- acceptor;       g_end <- acceptor + 3 }
    if (g_start < 1) return(NA)
    gr  <- GRanges(seqnames = chr, ranges = IRanges(start = g_start, end = g_end))
    seq <- tryCatch(as.character(scanFa(fa, gr)[[1]]), error = function(e) return(NA))
    if (is.na(seq) || nchar(seq) != 4) return(NA)
    if (strand == "-") seq <- as.character(reverseComplement(DNAString(seq)))
    return(seq)
}

junc_uniq[, ss3_seq         := NA_character_]
junc_uniq[, u2af1_s34_cag   := NA]
junc_uniq[, u2af1_s34_tag   := NA]
junc_uniq[, u2af1_q157_flag := NA]

junc_uniq[junction_type == "A3SS",
    ss3_seq := mapply(get_ss3_seq, seqnames, acceptor_pos, strand)]

ss3_vals <- junc_uniq[junction_type == "A3SS" & !is.na(ss3_seq), ss3_seq]
## sanity check - most SS positions should be "AG",
## if not, something has gone wrong
pct_ag   <- if (length(ss3_vals) > 0) mean(substr(ss3_vals, 2, 3) == "AG") else 0
if (pct_ag < 0.95)
    stop(sprintf("3'SS AG sanity check failed: %.1f%%", pct_ag * 100), call. = FALSE)

junc_uniq[junction_type == "A3SS", u2af1_s34_cag   := substr(ss3_seq, 1, 1) == "C"]
junc_uniq[junction_type == "A3SS", u2af1_s34_tag   := substr(ss3_seq, 1, 1) == "T"]
junc_uniq[junction_type == "A3SS", u2af1_q157_flag := substr(ss3_seq, 4, 4) == "G"]

## look for SF3B1 motifs - A3SS within 10-50 nt of nearest known 3'SS
ref_acc_dt <- unique(ref_junctions[, .(seqnames, strand, gene_id, ref_acc = acceptor_pos)])
setkey(ref_acc_dt, seqnames, strand, gene_id, ref_acc)

junc_uniq[, sf3b1_dist         := NA_integer_]
junc_uniq[, sf3b1_cryptic_flag := NA]

junc_uniq[junction_type == "A3SS",
    sf3b1_dist := mapply(function(chr, str, acc, gid) {
        if (is.na(gid)) return(NA)
        cands <- ref_acc_dt[.(chr, str, gid), ref_acc]
        if (length(cands) == 0 || all(is.na(cands))) return(NA)
        if (str == "+") {
            cands <- cands[cands > acc]
            if (length(cands) == 0) return(NA)
            return(as.integer(min(cands) - acc))
        } else {
            cands <- cands[cands < acc]
            if (length(cands) == 0) return(NA)
            return(as.integer(acc - max(cands)))
        }
    }, seqnames, strand, acceptor_pos, gene_ID)]

junc_uniq[junction_type == "A3SS",
    sf3b1_cryptic_flag := !is.na(sf3b1_dist) & sf3b1_dist >= 10 & sf3b1_dist <= 50]

## Now per group, test whether there is enrichment for the specific splice pattern
group_has <- function(col, G) {
    return(vapply(strsplit(col, ",", fixed = TRUE), function(x) return(G %in% x), logical(1)))
}

groups_present <- sort(unique(unlist(strsplit(junc_uniq$groups_enriched_in, ","))))

run_group_tests <- function(G) {
    in_G  <- group_has(junc_uniq$groups_enriched_in, G)
    out_G <- !in_G

    ccng_in  <- na.omit(junc_uniq$ccng_ratio[in_G])
    ccng_out <- na.omit(junc_uniq$ccng_ratio[out_G])
    n_cl_in  <- sum(!is.na(junc_uniq$ccng_ratio[in_G]))
    n_cl_out <- sum(!is.na(junc_uniq$ccng_ratio[out_G]))
    n_ce_in  <- sum(junc_uniq$motif_class[in_G]  == "CCNG-enriched", na.rm = TRUE)
    n_ce_out <- sum(junc_uniq$motif_class[out_G] == "CCNG-enriched", na.rm = TRUE)

    wt_others   <- if (length(ccng_in) >= 2 && length(ccng_out) >= 2)
        suppressWarnings(wilcox.test(ccng_in, ccng_out))$p.value else NA
    wt_bg       <- if (length(ccng_in) >= 2 && length(bg_ccng_vals) >= 2)
        suppressWarnings(wilcox.test(ccng_in, bg_ccng_vals))$p.value else NA
    fisher_ccng <- if (n_cl_in >= 2 && n_cl_out >= 2)
        suppressWarnings(fisher.test(matrix(
            c(n_ce_in,  n_cl_in  - n_ce_in,
              n_ce_out, n_cl_out - n_ce_out), nrow = 2)))$p.value else NA

    aa       <- junc_uniq[junction_type == "A3SS"]
    in_G_aa  <- group_has(aa$groups_enriched_in, G)
    out_G_aa <- !in_G_aa
    n_aa_in  <- sum(in_G_aa)
    n_aa_out <- sum(out_G_aa)

    n_s34_in  <- sum(aa$u2af1_s34_cag[in_G_aa]    == TRUE, na.rm = TRUE)
    n_s34_out <- sum(aa$u2af1_s34_cag[out_G_aa]   == TRUE, na.rm = TRUE)
    n_tag_in  <- sum(aa$u2af1_s34_tag[in_G_aa]    == TRUE, na.rm = TRUE)
    n_tag_out <- sum(aa$u2af1_s34_tag[out_G_aa]   == TRUE, na.rm = TRUE)
    n_q157_in  <- sum(aa$u2af1_q157_flag[in_G_aa]  == TRUE, na.rm = TRUE)
    n_q157_out <- sum(aa$u2af1_q157_flag[out_G_aa] == TRUE, na.rm = TRUE)
    n_sf3_in   <- sum(aa$sf3b1_cryptic_flag[in_G_aa]  == TRUE, na.rm = TRUE)
    n_sf3_out  <- sum(aa$sf3b1_cryptic_flag[out_G_aa] == TRUE, na.rm = TRUE)
    n_cag_tag_in  <- n_s34_in  + n_tag_in
    n_cag_tag_out <- n_s34_out + n_tag_out

    fisher_s34         <- if (n_aa_in >= 2 && n_aa_out >= 2)
        suppressWarnings(fisher.test(matrix(
            c(n_s34_in,  n_aa_in  - n_s34_in,
              n_s34_out, n_aa_out - n_s34_out), nrow = 2)))$p.value else NA
    fisher_s34_cag_tag <- if (n_cag_tag_in >= 2 && n_cag_tag_out >= 2)
        suppressWarnings(fisher.test(matrix(
            c(n_s34_in,  n_tag_in,
              n_s34_out, n_tag_out), nrow = 2)))$p.value else NA
    fisher_q157        <- if (n_aa_in >= 2 && n_aa_out >= 2)
        suppressWarnings(fisher.test(matrix(
            c(n_q157_in,  n_aa_in  - n_q157_in,
              n_q157_out, n_aa_out - n_q157_out), nrow = 2)))$p.value else NA
    fisher_sf3         <- if (n_aa_in >= 2 && n_aa_out >= 2)
        suppressWarnings(fisher.test(matrix(
            c(n_sf3_in,  n_aa_in  - n_sf3_in,
              n_sf3_out, n_aa_out - n_sf3_out), nrow = 2)))$p.value else NA
    dist_in     <- na.omit(aa$sf3b1_dist[in_G_aa])
    dist_out    <- na.omit(aa$sf3b1_dist[out_G_aa])
    wt_sf3_dist <- if (length(dist_in) >= 2 && length(dist_out) >= 2)
        suppressWarnings(wilcox.test(dist_in, dist_out))$p.value else NA

    return(data.table(
        group                   = G,
        n_junctions             = sum(in_G),
        n_u2af1_elig            = n_aa_in,
        n_sf3b1_elig            = n_aa_in,
        pct_ccng_enriched       = if (n_cl_in > 0) n_ce_in / n_cl_in * 100 else NA,
        fisher_p_ccng_enriched  = fisher_ccng,
        n_cag_tag_elig          = n_cag_tag_in,
        pct_cag_of_cag_tag      = if (n_cag_tag_in > 0) n_s34_in / n_cag_tag_in * 100 else NA,
        fisher_p_s34_cag_tag    = fisher_s34_cag_tag,
        pct_u2af1_q157_flag     = if (n_aa_in > 0) n_q157_in / n_aa_in * 100 else NA,
        fisher_p_q157           = fisher_q157,
        pct_sf3b1_cryptic       = if (n_aa_in > 0) n_sf3_in  / n_aa_in * 100 else NA,
        fisher_p_sf3b1          = fisher_sf3
    ))
}

group_summary <- rbindlist(lapply(groups_present, run_group_tests))
group_summary[, fisher_padj_ccng_enriched := p.adjust(fisher_p_ccng_enriched,  method = "BH")]
group_summary[, fisher_padj_s34_cag_tag   := p.adjust(fisher_p_s34_cag_tag,    method = "BH")]
group_summary[, fisher_padj_q157          := p.adjust(fisher_p_q157,           method = "BH")]
group_summary[, fisher_padj_sf3b1         := p.adjust(fisher_p_sf3b1,          method = "BH")]

write.table(group_summary, OUTFILE, sep = "\t", row.names = FALSE, quote = FALSE)
cat("Wrote", OUTFILE, "\n")

## Create a figure plot  with the enrichment of each signatures in the samples
## of interest vs the "Other AMLs" category
hm_cols   <- c("pct_ccng_enriched",      "pct_cag_of_cag_tag",
               "pct_u2af1_q157_flag",    "pct_sf3b1_cryptic")
hm_padj   <- c("fisher_padj_ccng_enriched", "fisher_padj_s34_cag_tag",
               "fisher_padj_q157",          "fisher_padj_sf3b1")
hm_labels <- c("CCNG-enriched\n(SRSF2)", "U2AF1 S34\n(CAG/CAG+TAG)",
               "U2AF1 Q157P\n(G at +1)", "SF3B1 cryptic\n(10-50 nt)")
panel_cols <- c("#D6604D", "#4DAC26", "#762A83", "#2166AC")

poi_groups    <- c("SRSF2",        "U2AF1_S34",      "U2AF1_Q157",   "SF3B1")
bygroup_denom <- c("n_junctions",  "n_cag_tag_elig", "n_u2af1_elig", "n_sf3b1_elig")

fmt_padj <- function(p) {
    if (is.na(p)) return(return(""))
    if (p < 0.001) return("p<0.001")
    return(sprintf("p=%.3f", p))
}

fig_panels <- lapply(seq_along(hm_labels), function(i) {
    poi  <- poi_groups[i]
    dcol <- bygroup_denom[i]
    pcol <- hm_cols[i]

    poi_row <- group_summary[group == poi]
    if (nrow(poi_row) == 0) return(NULL)

    poi_pct  <- poi_row[[pcol]]
    poi_padj <- poi_row[[hm_padj[i]]]
    poi_n    <- poi_row[[dcol]]

    others      <- group_summary[group != poi]
    n_sig_other <- others[[pcol]] * others[[dcol]] / 100
    other_n     <- sum(others[[dcol]], na.rm = TRUE)
    other_pct   <- sum(n_sig_other, na.rm = TRUE) / other_n * 100

    other_label <- sprintf("Other AMLs\n(n=%d)", other_n)
    poi_label   <- sprintf("%s\n(n=%d)", poi, poi_n)

    dat <- data.table(
        bar      = factor(c(other_label, poi_label),
                          levels = c(other_label, poi_label)),
        pct      = c(other_pct, poi_pct),
        pval_lbl = c("", fmt_padj(poi_padj))
    )

    return(ggplot(dat, aes(x = bar, y = pct, fill = bar)) +
        geom_col(alpha = 0.85) +
        geom_text(data = dat[pval_lbl != ""],
                  aes(label = pval_lbl), vjust = -0.4, size = 3.2,
                  colour = "black") +
        scale_fill_manual(
            values = setNames(c("grey60", panel_cols[i]),
                              c(other_label, poi_label)),
            guide  = "none") +
        scale_y_continuous(expand = expansion(mult = c(0.02, 0.18)),
                           labels = function(x) paste0(x, "%")) +
        labs(title = hm_labels[i], x = NULL,
             y = if (i == 2) "% junctions (CAG+TAG only)" else "% junctions") +
        theme_classic(base_size = 10) +
        theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
              plot.title  = element_text(size = 10, face = "bold")))
})
fig_panels <- Filter(Negate(is.null), fig_panels)

fig <- wrap_plots(fig_panels, ncol = 2) +
    plot_annotation(title = "Novel transcript signatures")

PLOT_OUTFILE <- "splice_attribution_by_group.pdf"
ggsave(PLOT_OUTFILE, fig, width = 4, height = 5)
cat("Wrote", PLOT_OUTFILE, "\n")
