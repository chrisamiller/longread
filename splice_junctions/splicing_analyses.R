suppressPackageStartupMessages({
    library(data.table)
    library(rtracklayer)
    library(Rsamtools)
    library(Biostrings)
    library(ggplot2)
    library(patchwork)
})

## take all novel junctions, and assign them to an rMATS category:
## RI/SE/A5SS/A3SS, plus "NJ" which indicates novel junctions that
## do not neatly match one of the existing categories (both donor and
## acceptor sites are not in the pooled reference). Do testing for prevalance
## of particular splice motifs in transcripts enriched in certain sample groups.

## input files
## --test runs the whole pipeline against the small synthetic fixture in
## tests/ (see tests/generate_fixture.py) instead of the real data -- every
## output file also gets an OUT_PREFIX so a test run can never overwrite real
## pipeline output.
TEST_MODE <- "--test" %in% commandArgs(trailingOnly = TRUE)
FILTER_PY <- "filter_gtf.py"

if (TEST_MODE) {
    ENRICHMENT_TSV <- "tests/synthetic_enrichment.tsv"
    GTF_FILE       <- "tests/synthetic_test.gtf"
    CPM_FILE       <- "tests/synthetic_cpm.tsv"
    GENE_MAP_FILE  <- "tests/synthetic_gene_mappings.tsv"
    FASTA_FILE     <- "../b38.fa.gz"     ## real genome -- the fixture uses real loci,
                                          ## so real sequence is required (and correct) here
    TMP_DIR        <- "tests/tmp"
    OUT_PREFIX     <- "tests/test_"
    cat("*** TEST MODE: running against the tests/ synthetic fixture, not real data ***\n")
} else {
    ENRICHMENT_TSV <- "../tx_enrichment/splicing_factor_tumors_enrichment_all.tsv"
    GTF_FILE       <- "../assembly_plus_ensembl95.gtf.bz2"
    CPM_FILE       <- "../expression_matrix_cpm.tsv.gz"
    GENE_MAP_FILE  <- "../gene_mappings.tsv"
    FASTA_FILE     <- "../b38.fa.gz"
    TMP_DIR        <- "/tmp"
    OUT_PREFIX     <- ""
}
outfile <- function(name) paste0(OUT_PREFIX, name)

for (f in c(ENRICHMENT_TSV, GTF_FILE, FILTER_PY, CPM_FILE, GENE_MAP_FILE, FASTA_FILE))
    if (!file.exists(f)) stop("Required file not found: ", f, call. = FALSE)
dir.create(TMP_DIR, showWarnings = FALSE, recursive = TRUE)

## ------------------------------------------------------------
## Step 1: identify novel junctions in novel transcripts
## This uses the same methodology as splicing_factor_tumors_signatures.R,
## where we only consider non-ENST ("novel") transcripts
##
## We're calculating this for every single transcript, then later on we'll filter
## to subsets as necessary (like enriched_in/specific_to).

## get all the transcript ids
cat("Step 1: identifying novel junctions in novel transcripts...\n")
esp_full            <- fread(CPM_FILE, header = TRUE, select = c("transcript_ID", "gene_ID"))
all_transcript_ids  <- esp_full$transcript_ID
gene_map_full <- unique(esp_full[, .(transcript_ID, gene_ID)], by = "transcript_ID")

## The lookups below that are gene-restricted key on one gene_id,
## but some of the transcripts that span multiple genes may have csv
## (gene1,gene2). Explode to one row per (transcript, gene)
## here so every gene gets checked properly
tx_gene_pairs <- gene_map_full[!is.na(gene_ID),
    .(gene_ID = strsplit(gene_ID, ",", fixed = TRUE)[[1]]), by = transcript_ID]
#also pull in the HGNC gene names
gene_mappings <- fread(GENE_MAP_FILE)
gene_symbol_map <- gene_mappings[, .(
    gene_symbol = paste(gene_name[gene_name != ""], collapse = ",")
), by = transcript_id]
setnames(gene_symbol_map, "transcript_id", "transcript_ID")
gene_symbol_map[gene_symbol == "", gene_symbol := NA_character_]

gene_map_all <- merge(gene_map_full, gene_symbol_map, by = "transcript_ID", all.x = TRUE)

#subset to just novel transcripts
tx_ids       <- all_transcript_ids[!startsWith(all_transcript_ids, "ENST")]
cat(sprintf("  found %d novel transcripts in CPM matrix\n", length(tx_ids)))
id_file      <- file.path(TMP_DIR, "rmats_tx_ids.txt")
gtf_filt     <- file.path(TMP_DIR, "rmats_novel_transcripts.gtf")
gtf_ens_filt <- file.path(TMP_DIR, "rmats_ensembl_exons.gtf")
writeLines(tx_ids, id_file)

## use filter_gtf.py to grab all the exon lines more quickly than R can do it
ret <- system2("python3",
               args = c(shQuote(FILTER_PY), shQuote(GTF_FILE),
                        shQuote(id_file), shQuote(gtf_filt), shQuote(gtf_ens_filt)))
if (ret != 0) stop("filter_gtf.py failed.", call. = FALSE)

#parse the gtf lines and extract SS coordinates and junctions
gtf_novel <- import(gtf_filt)
exon_dt <- as.data.table(as.data.frame(gtf_novel[gtf_novel$type == "exon"]))[
    , .(seqnames = as.character(seqnames), start, end,
        strand = as.character(strand), transcript_id)]
setorder(exon_dt, transcript_id, start)

multi_tx  <- exon_dt[, .N, by = transcript_id][N >= 2, transcript_id]
junctions <- exon_dt[transcript_id %in% multi_tx][, {
    str         <- strand[1]
    lower_end   <- end[-.N]
    upper_start <- start[-1]
    if (str == "+")
        data.table(donor_pos = lower_end,   acceptor_pos = upper_start,
                   seqnames = seqnames[1], strand = str)
    else
        data.table(donor_pos = upper_start, acceptor_pos = lower_end,
                   seqnames = seqnames[1], strand = str)
}, by = transcript_id]
junctions[, junction_id := paste0(seqnames, ":",
                                   pmin(donor_pos, acceptor_pos), "-",
                                   pmax(donor_pos, acceptor_pos), ":", strand)]
junctions <- merge(junctions, gene_map_all,
                   by.x = "transcript_id", by.y = "transcript_ID", all.x = TRUE)

## for comparison, we're going to use
## Ensembl reference junctions -- pooled across ALL annotated transcripts of
## each gene (a per-gene "splicing graph", not a single canonical transcript;
## this is the same basic way rMATS does things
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
    if (str == "+")
        data.table(donor_pos = lower_end,   acceptor_pos = upper_start,
                   seqnames = seqnames[1], strand = str, gene_id = gid)
    else
        data.table(donor_pos = upper_start, acceptor_pos = lower_end,
                   seqnames = seqnames[1], strand = str, gene_id = gid)
}, by = transcript_id]
ref_junctions[, junction_id := paste0(seqnames, ":",
                                       pmin(donor_pos, acceptor_pos), "-",
                                       pmax(donor_pos, acceptor_pos), ":", strand)]

ref_junction_set <- unique(ref_junctions$junction_id)
ref_donor_tbl <- unique(ref_junctions[, .(
    gene_id, donor_uid = paste0(seqnames, ":", donor_pos, ":", strand))])
setkey(ref_donor_tbl, gene_id, donor_uid)
ref_acceptor_tbl <- unique(ref_junctions[, .(
    gene_id, acceptor_uid = paste0(seqnames, ":", acceptor_pos, ":", strand))])
setkey(ref_acceptor_tbl, gene_id, acceptor_uid)

junctions[, is_novel     := !(junction_id %in% ref_junction_set)]
junctions[, donor_uid    := paste0(seqnames, ":", donor_pos,    ":", strand)]
junctions[, acceptor_uid := paste0(seqnames, ":", acceptor_pos, ":", strand)]

## go through all of the transcript's genes (could be more than one
## in csv - see above). Check whether each donor and acceptor is novel
## and call a site known if it appears in any known transcript.
junctions[, jrow := .I] #add an index in jrow
jg <- merge(junctions[, .(jrow, transcript_id, donor_uid, acceptor_uid)],
            tx_gene_pairs, by.x = "transcript_id", by.y = "transcript_ID",
            allow.cartesian = TRUE)
jg[, donor_known    := FALSE]
jg[, acceptor_known := FALSE]
jg[ref_donor_tbl,    donor_known    := TRUE, on = .(gene_ID = gene_id, donor_uid)]
jg[ref_acceptor_tbl, acceptor_known := TRUE, on = .(gene_ID = gene_id, acceptor_uid)]
## `donor_known`/`acceptor_known` (any()'d across candidate genes) answer
## "is this site known in *some* gene" -- needed for the novel_donor/
## novel_acceptor calls below. `same_gene_both_known` additionally asks
## whether there's a *single* candidate gene explaining BOTH sites at once:
## for a multi-gene ESPRESSO transcript, the donor can be a known site of
## gene A while the acceptor is a known site of gene B with neither gene
## explaining the whole junction -- that's a chimeric/read-through-looking
## junction, not a genuine same-gene skip, even though both sites
## individually look "known".
known_by_jrow <- jg[, .(donor_known = any(donor_known), acceptor_known = any(acceptor_known),
                         same_gene_both_known = any(donor_known & acceptor_known)),
                     by = jrow]

junctions[, novel_donor    := TRUE]
junctions[, novel_acceptor := TRUE]
junctions[, same_gene_both_known := FALSE]
junctions[known_by_jrow, novel_donor    := !donor_known,    on = "jrow"]
junctions[known_by_jrow, novel_acceptor := !acceptor_known, on = "jrow"]
junctions[known_by_jrow, same_gene_both_known := i.same_gene_both_known, on = "jrow"]
junctions[, jrow := NULL]

## give an initial rough categorization
## both sites novel -> NJ ("novel junction", no site shared with the
## reference at all); one site novel -> A5SS/A3SS; both sites individually
## known but this exact pairing is novel -> SE (skipped exon) -- UNLESS the
## two sites are only known in different candidate genes (no single gene
## explains both), in which case it's left as NJ rather than a false SE.
junctions[, junction_type := fcase(
     novel_donor &  novel_acceptor, "NJ",
     novel_donor & !novel_acceptor, "A5SS",
    !novel_donor &  novel_acceptor, "A3SS",
    !same_gene_both_known,          "NJ",
    default = "SE"
)]

novel_junctions <- junctions[is_novel == TRUE]
cat(sprintf("  Novel junctions found: %d (in %d novel transcripts)\n",
            nrow(novel_junctions), uniqueN(novel_junctions$transcript_id)))
cat("  junction_type counts:\n")
print(novel_junctions[, .N, by = junction_type])

## Load the table of transcripts enriched in particular groups here,
## so Step 2 can tag exon spans with their enriched group as it
## sees them (used later on in step5)
enriched_all <- fread(ENRICHMENT_TSV)
enriched     <- enriched_all[category %in% c("enriched_in", "specific_to")]
enriched     <- enriched[!startsWith(transcript_ID, "ENST")]
enriched[, group := fifelse(group == "OtherAML", "Other_tumors", group)]

## ================================================================
## Step 2: classify each junction as RI / SE / A5SS / A3SS / NJ

cat("\nStep 2: mapping to rMATS event types...\n")
mapped <- novel_junctions
mapped[, event_type := junction_type]

setkey(ens_exon_dt, gene_id, seqnames, strand)

## A3SS/A5SS refinement. Having a novel donor or acceptor isn't
## enough. Require the novel site to be anchored to a known exon,
## in one of two ways:
## 1) "extension" - the novel site is farther into the intron,
##    (and pulls in extra intronic sequence), adding on to an exon
##    example:   [known 5'SS] -> [novel 3'SS](novel seq)[known 3'SS, unused](known exon seq)
##
## 2) "shortening" - the novel site is past the normal site and inside the exon,
##    thus splicing out more sequence and making the exon shorter
##    example:   [known 5'SS] -> [known 3'SS, unused](missing exon seq)[novel 3'SS](known exon seq)
## A5SS is the mirror situation.
##
## Junctions that satisfy none of these fall back to NJ
setkey(exon_dt, transcript_id)
setindex(ref_junctions, gene_id, seqnames, strand, donor_pos)
setindex(ref_junctions, gene_id, seqnames, strand, acceptor_pos)

## take a3ss sites and do some additional checks
## this could be written more simply, but it was very slow. Vectorizing
## it with joins speeds it up substantially.
classify_a3ss_sites_vec <- function(sub) {
    sub <- copy(sub)
    sub[, rn := .I]                              ## rn = 1..nrow(sub), one id per input junction
    result <- rep(NA_character_, nrow(sub))       ## final answer, indexed by rn

    ## no gene_ID means no comparison, so can't be "alternate" anything
    na_gid <- is.na(sub$gene_ID)
    result[sub$rn[na_gid]] <- "no_gene_ID"
    work <- sub[!na_gid]
    if (nrow(work) == 0) return(result)

    ## find the novel exon with boundary at the acceptor position
    exon_lookup <- exon_dt[, .(transcript_id, ex_start = start, ex_end = end)]
    wp <- work[strand == "+", .(rn, transcript_id, key_pos = acceptor_pos)]
    wm <- work[strand == "-", .(rn, transcript_id, key_pos = acceptor_pos)]
    hit_plus  <- merge(wp, exon_lookup, by.x = c("transcript_id", "key_pos"),
                        by.y = c("transcript_id", "ex_start"))
    hit_plus[, ex_start := key_pos]
    hit_minus <- merge(wm, exon_lookup, by.x = c("transcript_id", "key_pos"),
                        by.y = c("transcript_id", "ex_end"))
    hit_minus[, ex_end := key_pos]
    exon_hit <- rbind(hit_plus[, .(rn, ex_start, ex_end)],
                       hit_minus[, .(rn, ex_start, ex_end)])
    exon_hit <- unique(exon_hit, by = "rn")
    ## if there's no matching exon, punt
    result[setdiff(work$rn, exon_hit$rn)] <- "no_exon_match"

    ## gather up every junction that found a matching exon
    work <- merge(work, exon_hit, by = "rn")
    if (nrow(work) == 0) return(result)

    ## handle csv gene_IDs ("ENSG1,ENSG2"), get genes for lookup
    cand_genes <- work[, .(gene_id = strsplit(gene_ID, ",", fixed = TRUE)[[1]]), by = rn]
    cand_genes <- merge(cand_genes,
                         work[, .(rn, seqnames, strand, donor_pos, acceptor_pos, ex_start, ex_end)],
                         by = "rn")
    
    ## grab every known acceptor position that pairs with this donor
    acc_ref_dt <- merge(cand_genes,
                         ref_junctions[, .(gene_id, seqnames, strand, donor_pos, acc_ref = acceptor_pos)],
                         by = c("gene_id", "seqnames", "strand", "donor_pos"), allow.cartesian = TRUE)

    ## if known acceptor falls inside the novel exon, means that extra
    ## sequence was pulled in from the intron - this is the extension case
    ext_rn <- unique(acc_ref_dt[acc_ref >= ex_start & acc_ref <= ex_end, rn])

    ## if the novel acceptor falls inside a reference exon, we've skipped
    ## that sequence and made it smaller - the shortened case
    cand_exons <- merge(cand_genes,
                         ens_exon_dt[, .(gene_id, seqnames, strand, ce_start = start, ce_end = end)],
                         by = c("gene_id", "seqnames", "strand"), allow.cartesian = TRUE)

    #complicated merge to get everything together
    short_plus  <- merge(cand_exons[strand == "+"], acc_ref_dt[, .(rn, acc_ref)],
                          by.x = c("rn", "ce_start"), by.y = c("rn", "acc_ref"))
    short_plus  <- short_plus[acceptor_pos >= ce_start & acceptor_pos <= ce_end]
    short_minus <- merge(cand_exons[strand == "-"], acc_ref_dt[, .(rn, acc_ref)],
                          by.x = c("rn", "ce_end"), by.y = c("rn", "acc_ref"))
    short_minus <- short_minus[acceptor_pos >= ce_start & acceptor_pos <= ce_end]
    short_rn <- unique(c(short_plus$rn, short_minus$rn))

    ## tabulate the final answer 
    result[work$rn]  <- "none" #default
    result[short_rn] <- "shortening" # matched the shortened case
    result[ext_rn]   <- "extension"   # matched the extension case
    return(result)
}

## mirrors classify_a3ss_sites_vec() with donor/acceptor and start/end swapped
classify_a5ss_sites_vec <- function(sub) {
    sub <- copy(sub)
    sub[, rn := .I]
    result <- rep(NA_character_, nrow(sub))

    na_gid <- is.na(sub$gene_ID)
    result[sub$rn[na_gid]] <- "no_gene_ID"
    work <- sub[!na_gid]
    if (nrow(work) == 0) return(result)

    ## novel exon: the exon whose boundary equals the novel donor
    ## (end, on + strand; start, on - strand)
    exon_lookup <- exon_dt[, .(transcript_id, ex_start = start, ex_end = end)]
    wp <- work[strand == "+", .(rn, transcript_id, key_pos = donor_pos)]
    wm <- work[strand == "-", .(rn, transcript_id, key_pos = donor_pos)]
    hit_plus  <- merge(wp, exon_lookup, by.x = c("transcript_id", "key_pos"),
                        by.y = c("transcript_id", "ex_end"))
    hit_plus[, ex_end := key_pos]
    hit_minus <- merge(wm, exon_lookup, by.x = c("transcript_id", "key_pos"),
                        by.y = c("transcript_id", "ex_start"))
    hit_minus[, ex_start := key_pos]
    exon_hit <- rbind(hit_plus[, .(rn, ex_start, ex_end)],
                       hit_minus[, .(rn, ex_start, ex_end)])
    exon_hit <- unique(exon_hit, by = "rn")

    result[setdiff(work$rn, exon_hit$rn)] <- "no_exon_match"
    work <- merge(work, exon_hit, by = "rn")
    if (nrow(work) == 0) return(result)

    cand_genes <- work[, .(gene_id = strsplit(gene_ID, ",", fixed = TRUE)[[1]]), by = rn]
    cand_genes <- merge(cand_genes,
                         work[, .(rn, seqnames, strand, donor_pos, acceptor_pos, ex_start, ex_end)],
                         by = "rn")

    ## don_ref: known donor positions sharing this acceptor, across all candidate genes
    don_ref_dt <- merge(cand_genes,
                         ref_junctions[, .(gene_id, seqnames, strand, acceptor_pos, don_ref = donor_pos)],
                         by = c("gene_id", "seqnames", "strand", "acceptor_pos"), allow.cartesian = TRUE)

    ext_rn <- unique(don_ref_dt[don_ref >= ex_start & don_ref <= ex_end, rn])

    cand_exons <- merge(cand_genes,
                         ens_exon_dt[, .(gene_id, seqnames, strand, ce_start = start, ce_end = end)],
                         by = c("gene_id", "seqnames", "strand"), allow.cartesian = TRUE)
    short_plus  <- merge(cand_exons[strand == "+"], don_ref_dt[, .(rn, don_ref)],
                          by.x = c("rn", "ce_end"), by.y = c("rn", "don_ref"))
    short_plus  <- short_plus[donor_pos >= ce_start & donor_pos <= ce_end]
    short_minus <- merge(cand_exons[strand == "-"], don_ref_dt[, .(rn, don_ref)],
                          by.x = c("rn", "ce_start"), by.y = c("rn", "don_ref"))
    short_minus <- short_minus[donor_pos >= ce_start & donor_pos <= ce_end]
    short_rn <- unique(c(short_plus$rn, short_minus$rn))

    result[work$rn]  <- "none"
    result[short_rn] <- "shortening"
    result[ext_rn]   <- "extension"
    return(result)
}
## take all of the junctions putatively labelled A3SS and run them through this
## more strict classifier
mapped[, site_type := NA_character_]
a3ss_site_idx <- which(mapped$event_type == "A3SS")
if (length(a3ss_site_idx) > 0) {
    mapped[a3ss_site_idx, site_type := classify_a3ss_sites_vec(
        mapped[a3ss_site_idx, .(transcript_id, gene_ID, seqnames, strand, donor_pos, acceptor_pos)])]
}
## take all of the junctions putatively labelled A5SS and run them through this
## more strict classifier
a5ss_site_idx <- which(mapped$event_type == "A5SS")
if (length(a5ss_site_idx) > 0) {
    mapped[a5ss_site_idx, site_type := classify_a5ss_sites_vec(
        mapped[a5ss_site_idx, .(transcript_id, gene_ID, seqnames, strand, donor_pos, acceptor_pos)])]
}
cat("  A3SS/A5SS site-type breakdown (before reclassification):\n")
print(mapped[event_type %in% c("A3SS", "A5SS"), .N, by = .(event_type, site_type)])

n_reclassified <- mapped[event_type %in% c("A3SS", "A5SS") &
                          !site_type %in% c("extension", "shortening"), .N]
mapped[event_type %in% c("A3SS", "A5SS") & !site_type %in% c("extension", "shortening"),
       event_type := "NJ"]
cat(sprintf("  reclassified %d A3SS/A5SS junctions to NJ (novel site doesn't anchor to a known exon)\n",
            n_reclassified))

## take putative SE sites (known donor and acceptor, with a novel pairing) and see if the skip
## is "clean" - that is there's one known transcript in which both sites appear as exon boundaries.
## also reports how many exons lie in the middle.
check_skip <- function(gid, chr, str, donor, acceptor) {
    #first, grab all of the exons from matching gene ids (multi-gene csv possibility again)
    if (is.na(gid)) return("no_gene_ID")
    gid_vec    <- strsplit(gid, ",", fixed = TRUE)[[1]]
    cand_exons <- ens_exon_dt[.(gid_vec, chr, str), on = .(gene_id, seqnames, strand), nomatch = NULL]
    if (nrow(cand_exons) == 0) return("no_single_ref_transcript")
    ## sort explicitly
    tx_ids_g <- sort(unique(cand_exons$transcript_id))
    ## see if it has exon donor/acceptor matches for both sides
    for (tx in tx_ids_g) {
        ex <- cand_exons[transcript_id == tx]
        if (nrow(ex) < 3) next #can't have exon skipping with less than three exons
        if (str == "+") {
            donor_idx <- which(ex$end   == donor)
            acc_idx   <- which(ex$start == acceptor)
        } else {
            donor_idx <- which(ex$start == donor)
            acc_idx   <- which(ex$end   == acceptor)
        }
        ## if matches, counts the number of exons between them for future reference
        if (length(donor_idx) > 0 && length(acc_idx) > 0) {
            d <- donor_idx[1]; a <- acc_idx[1]
            if (str == "+") { if (a > d + 1) return(sprintf("clean_skip_%d_exons", a - d - 1)) }
            else             { if (d > a + 1) return(sprintf("clean_skip_%d_exons", d - a - 1)) }
        }
    }
    return("no_single_ref_transcript")
}
mapped[, skip_check := NA_character_]
se_idx <- which(mapped$event_type == "SE")
if (length(se_idx) > 0) {
    mapped[se_idx, skip_check := mapply(check_skip, gene_ID, seqnames, strand, donor_pos, acceptor_pos)]
}
cat("  SE skip_check breakdown:\n")
print(mapped[event_type == "SE", .N, by = grepl("^clean_skip", skip_check)])


## RI: we can't get ret introns from junctions (there's no junction, the
## exon just continues through). To find these, we scan each
## novel transcript's exons for one that fully encompasses a known
## intron
cat("  Scanning novel-transcript exons for retained introns...\n")
ref_junctions[, intron_lo := pmin(donor_pos, acceptor_pos) + 1]
ref_junctions[, intron_hi := pmax(donor_pos, acceptor_pos) - 1]
ref_introns_uniq <- unique(ref_junctions[intron_hi > intron_lo,
    .(gene_id, seqnames, strand, intron_lo, intron_hi, donor_pos, acceptor_pos)])
setkey(ref_introns_uniq, gene_id, seqnames, strand)

## merge against the exploded (transcript, gene) pairs to handle
## multi-gene transcripts
exon_gene <- merge(exon_dt, tx_gene_pairs,
                    by.x = "transcript_id", by.y = "transcript_ID",
                    all.x = TRUE, allow.cartesian = TRUE)
exon_gene <- exon_gene[!is.na(gene_ID)]

## Require the encompassing exon's own start and end to each be a known
## site too (not just novel coordinates that happen to span a known
## intron). Reuses the same ref_donor_tbl/ref_acceptor_tbl lookups used
## above. The "donor" vs "acceptor" side depends on strand, as above.
## also handles edge case of first or last exon
tx_span_ens <- ens_exon_dt[, .(seqnames = seqnames[1], strand = strand[1],
                                tx_start = min(start), tx_end = max(end)),
                            by = .(transcript_id, gene_id)]
ref_tx_start_tbl <- unique(tx_span_ens[, .(
    gene_id, start_uid = paste0(seqnames, ":", tx_start, ":", strand))])
setkey(ref_tx_start_tbl, gene_id, start_uid)
ref_tx_end_tbl <- unique(tx_span_ens[, .(
    gene_id, end_uid = paste0(seqnames, ":", tx_end, ":", strand))])
setkey(ref_tx_end_tbl, gene_id, end_uid)

exon_gene[, start_uid := paste0(seqnames, ":", start, ":", strand)]
exon_gene[, end_uid   := paste0(seqnames, ":", end,   ":", strand)]

exon_gene[, start_is_donor    := FALSE]
exon_gene[, start_is_acceptor := FALSE]
exon_gene[, end_is_donor      := FALSE]
exon_gene[, end_is_acceptor   := FALSE]
exon_gene[, start_is_tx_term   := FALSE]   ## start_uid is some annotated transcript's OUTER edge
exon_gene[, end_is_tx_term     := FALSE]   ## end_uid   is some annotated transcript's OUTER edge
exon_gene[ref_donor_tbl,    start_is_donor    := TRUE, on = .(gene_ID = gene_id, start_uid = donor_uid)]
exon_gene[ref_acceptor_tbl, start_is_acceptor := TRUE, on = .(gene_ID = gene_id, start_uid = acceptor_uid)]
exon_gene[ref_donor_tbl,    end_is_donor      := TRUE, on = .(gene_ID = gene_id, end_uid = donor_uid)]
exon_gene[ref_acceptor_tbl, end_is_acceptor   := TRUE, on = .(gene_ID = gene_id, end_uid = acceptor_uid)]
exon_gene[ref_tx_start_tbl, start_is_tx_term   := TRUE, on = .(gene_ID = gene_id, start_uid)]
exon_gene[ref_tx_end_tbl,   end_is_tx_term     := TRUE, on = .(gene_ID = gene_id, end_uid)]

exon_gene[, both_boundaries_known := fifelse(
    strand == "+", (start_is_acceptor | start_is_tx_term) & (end_is_donor    | end_is_tx_term),
                   (start_is_donor    | start_is_tx_term) & (end_is_acceptor | end_is_tx_term)
)]
n_before <- nrow(exon_gene)
exon_gene <- exon_gene[both_boundaries_known == TRUE]
cat(sprintf("  Exons with both boundaries known: %d / %d\n", nrow(exon_gene), n_before))

## fancy join for speed: for every candidate exon, find all
## reference introns of the same gene/chr/strand fully contained within it
## (intron_lo >= exon start, intron_hi <= exon end).
ri_events <- ref_introns_uniq[exon_gene,
    on = .(gene_id = gene_ID, seqnames = seqnames, strand = strand,
           intron_lo >= start, intron_hi <= end),
    nomatch = NULL,
    .(transcript_id = i.transcript_id, seqnames = i.seqnames, strand = i.strand,
      donor_pos = x.donor_pos, acceptor_pos = x.acceptor_pos)]
if (nrow(ri_events) > 0) {
    ri_events[, junction_id := paste0(seqnames, ":", pmin(donor_pos, acceptor_pos),
                                       "-", pmax(donor_pos, acceptor_pos), ":", strand, ":RI")]
    ri_events <- unique(ri_events)
    ri_events[, event_type := "RI"]
}
cat(sprintf("  Retained-intron events found: %d (in %d novel transcripts)\n",
            nrow(ri_events), if (nrow(ri_events) > 0) uniqueN(ri_events$transcript_id) else 0L))

## the SE class is really the union of two different phenomena:
## 1) exon exclusion: the case where the reference has three exons,
## and the splicing removes the central one - the intuitive version
## of "exon skipping"
## 2) exon inclusion: a novel exon inserted between two exons that
## the reference splices directly together.  The junction type assignment
## above already handles case 1 - where two exons that were formerly not
## connected now are.
## This code has to test for case2, where the reference doesn't contain
## the middle exon, so we have to do some more complex gymnastics:
## Check every novel transcript for exon triplets where a "shortcut" junction
## connecting the left and right exon exists (but the triplet does not exist)
## If so, it's a cassette exon being included.
## we also require the same exact coordinate match of the left/right exons
cat("  Scanning novel-transcript exons for cassette-exon inclusion (SE)...\n")
ref_junction_lookup <- unique(ref_junctions[, .(junction_id, donor_pos, acceptor_pos)], by = "junction_id")

## build every candidate "shortcut" junction id first, and record the
## two flanking junction ids (left -> newly included -> right).
cassette_cand <- exon_dt[, {
    n <- .N
    if (n >= 3) {
        list(junction_id  = paste0(seqnames[1], ":", end[1:(n - 2)], "-", start[3:n],     ":", strand[1]),
             flank1_junction_id = paste0(seqnames[1], ":", end[1:(n - 2)], "-", start[2:(n - 1)], ":", strand[1]),
             flank2_junction_id = paste0(seqnames[1], ":", end[2:(n - 1)], "-", start[3:n],       ":", strand[1]),
             seqnames = seqnames[1])
    } else {
        list(junction_id = character(0), flank1_junction_id = character(0),
             flank2_junction_id = character(0), seqnames = character(0))
    }
}, by = transcript_id]

se_inclusion_events <- merge(cassette_cand, ref_junction_lookup, by = "junction_id")
if (nrow(se_inclusion_events) > 0) {
    se_inclusion_events[, event_type := "SE"]
    se_inclusion_events[, skip_check := "cassette_inclusion"]
}
cat(sprintf("  Cassette-exon inclusion events found: %d (in %d novel transcripts)\n",
            nrow(se_inclusion_events),
            if (nrow(se_inclusion_events) > 0) uniqueN(se_inclusion_events$transcript_id) else 0L))

## if we confirm that it's SE/Cassette, then remove these junctions
## so that they don't get double counted as NJ
if (nrow(se_inclusion_events) > 0) {
    cassette_constituents <- unique(rbind(
        se_inclusion_events[, .(transcript_id, junction_id = flank1_junction_id)],
        se_inclusion_events[, .(transcript_id, junction_id = flank2_junction_id)]
    ))
    mapped[, is_cassette_constituent := FALSE]
    mapped[cassette_constituents, is_cassette_constituent := TRUE, on = .(transcript_id, junction_id)]
    n_before_strip <- nrow(mapped)
    mapped <- mapped[!(is_cassette_constituent & event_type == "NJ")]
    mapped[, is_cassette_constituent := NULL]
    cat(sprintf("  %d constituent NJ junctions absorbed by a cassette-inclusion SE call\n",
                n_before_strip - nrow(mapped)))
}

## Store the skipped/included exon's coords because we use them later
## in the CCNG test for SRSF2.
cat("  Capturing exon spans (for Step 5)...\n")

## save only 1-exon skips here to keep things clean. We can't say that small
## 2 or 3 exon skipping events won't bear the SRSF2 signature, but best to
## stick with the simple case for now.
find_skipped_exon_span <- function(gid, chr, str, donor, acceptor) {
    gid_vec    <- strsplit(gid, ",", fixed = TRUE)[[1]]
    cand_exons <- ens_exon_dt[.(gid_vec, chr, str), on = .(gene_id, seqnames, strand), nomatch = NULL]
    if (nrow(cand_exons) == 0) return(list(start = NA_integer_, end = NA_integer_))
    tx_ids_g <- sort(unique(cand_exons$transcript_id))
    for (tx in tx_ids_g) {
        ex <- cand_exons[transcript_id == tx]
        if (nrow(ex) < 3) next
        if (str == "+") {
            donor_idx <- which(ex$end   == donor)
            acc_idx   <- which(ex$start == acceptor)
        } else {
            donor_idx <- which(ex$start == donor)
            acc_idx   <- which(ex$end   == acceptor)
        }
        if (length(donor_idx) > 0 && length(acc_idx) > 0) {
            d <- donor_idx[1]; a <- acc_idx[1]
            skip_idx <- if (str == "+") seq(d + 1, a - 1) else seq(a + 1, d - 1)
            if (length(skip_idx) == 1) {
                ex_row <- ex[skip_idx]
                return(list(start = ex_row$start, end = ex_row$end))
            }
            if (length(skip_idx) > 1) return(list(start = NA_integer_, end = NA_integer_))
        }
    }
    return(list(start = NA_integer_, end = NA_integer_))
}

se_excl_pool <- unique(mapped[event_type == "SE" & skip_check == "clean_skip_1_exons",
                               .(transcript_id, junction_id, gene_ID, seqnames, strand, donor_pos, acceptor_pos)],
                        by = "junction_id")
if (nrow(se_excl_pool) > 0) {
    coords <- rbindlist(mapply(find_skipped_exon_span, se_excl_pool$gene_ID, se_excl_pool$seqnames,
                                se_excl_pool$strand, se_excl_pool$donor_pos, se_excl_pool$acceptor_pos,
                                SIMPLIFY = FALSE))
    se_excl_pool[, start := coords$start]
    se_excl_pool[, end   := coords$end]
} else {
    se_excl_pool[, `:=`(start = integer(0), end = integer(0))]
}
se_excl_pool <- se_excl_pool[!is.na(start)]
se_excl_pool[, exon_len := end - start + 1L]
cat(sprintf("  Skipped-exon spans captured for %d single-exon-skip SE junctions\n", nrow(se_excl_pool)))
cat(sprintf("    size exceeding 500bp: %d (%.1f%%); exceeding 1000bp: %d (%.1f%%)\n",
            sum(se_excl_pool$exon_len > 500),  100 * mean(se_excl_pool$exon_len > 500),
            sum(se_excl_pool$exon_len > 1000), 100 * mean(se_excl_pool$exon_len > 1000)))

## now store the exons from the inclusion case: re-run the triplet scan
## from above on every novel transcript's exons, storing the coords.
included_exon_span <- exon_dt[, {
    n <- .N
    if (n >= 3) {
        list(junction_id = paste0(seqnames[1], ":", end[1:(n - 2)], "-", start[3:n], ":", strand[1]),
             incl_start  = start[2:(n - 1)],
             incl_end    = end[2:(n - 1)],
             seqnames    = seqnames[1],
             strand      = strand[1])
    } else {
        list(junction_id = character(0), incl_start = integer(0), incl_end = integer(0),
             seqnames = character(0), strand = character(0))
    }
}, by = transcript_id]
included_exon_span <- included_exon_span[se_inclusion_events[, .(transcript_id, junction_id)],
                                          on = .(transcript_id, junction_id), nomatch = NULL]
included_exon_span <- unique(included_exon_span, by = "junction_id")
included_exon_span[, incl_len := incl_end - incl_start + 1L]
cat(sprintf("  Included-exon spans captured for %d cassette-inclusion junctions\n", nrow(included_exon_span)))
cat(sprintf("    size exceeding 500bp: %d (%.1f%%); exceeding 1000bp: %d (%.1f%%)\n",
            sum(included_exon_span$incl_len > 500),  100 * mean(included_exon_span$incl_len > 500),
            sum(included_exon_span$incl_len > 1000), 100 * mean(included_exon_span$incl_len > 1000)))

## Finally, combine all these classified events into one detail table.
## site_type notes whether the A3SS/A5SS is extension or shortening
## (that's not really used for anything except sanity checks/QC, but is useful)
classified_events <- rbindlist(list(
    mapped[, .(transcript_id, event_type, junction_id, seqnames, donor_pos, acceptor_pos, skip_check, site_type)],
    if (nrow(ri_events) > 0)
        ri_events[, .(transcript_id, event_type, junction_id, seqnames, donor_pos, acceptor_pos,
                       skip_check = NA_character_, site_type = NA_character_)]
    else NULL,
    if (nrow(se_inclusion_events) > 0)
        se_inclusion_events[, .(transcript_id, event_type, junction_id, seqnames, donor_pos, acceptor_pos, skip_check,
                                 site_type = NA_character_)]
    else NULL
))

cat("\n  Final event_type counts:\n")
print(classified_events[, .N, by = event_type])

#write out the table with classification details
DETAIL_OUTFILE <- outfile("novel_junction_classification.tsv")
fwrite(classified_events, DETAIL_OUTFILE, sep = "\t")
cat("Wrote", DETAIL_OUTFILE, "\n")

## ============================================================================
## Step 3: dump out a list of transcripts and their classifications
cat("\nStep 3: building per-transcript classification table...\n")

tx_span <- exon_dt[, .(seqnames = seqnames[1], start = min(start), end = max(end)),
                    by = transcript_id]

tx_labels <- classified_events[, .(
    classifications = paste(sort(unique(event_type)), collapse = ",")
), by = transcript_id]

## create table: every novel transcript with its gene id/name and classification
novel_tx_table <- merge(tx_span[, .(transcript_id)], tx_labels, by = "transcript_id", all.x = TRUE)
novel_tx_table[is.na(classifications), classifications := ""]
novel_tx_table <- merge(novel_tx_table,
                         gene_map_all[, .(transcript_id = transcript_ID, gene_id = gene_ID, gene_name = gene_symbol)],
                         by = "transcript_id", all.x = TRUE)
setcolorder(novel_tx_table, c("transcript_id", "gene_id", "gene_name", "classifications"))

ALL_TX_OUTFILE <- outfile("novel_tx_classification.tsv")
fwrite(novel_tx_table, ALL_TX_OUTFILE, sep = "\t")
cat("Wrote", ALL_TX_OUTFILE, sprintf("(%d transcripts)\n", nrow(novel_tx_table)))

## Separate table for only transcripts that are enriched in a specific group
## of samples. This one also includes coords that are needed for plotting with
## plot_novel_transcript_events.R.
TX_OUTFILE <- outfile("enriched_tx_details.tsv")

## In TEST_MODE, output every transcript so that we can test them,
## otherwise just enriched transcripts
PLOT_SCOPE_TX_IDS <- if (TEST_MODE) unique(exon_dt$transcript_id) else enriched$transcript_ID

## a transcript can be enriched in more than one group -- collapse to one
## comma-separated groups_enriched_in field per transcript
groups_enriched_in_dt <- unique(enriched[, .(transcript_ID, group)])[, .(
    groups_enriched_in = paste(sort(unique(group)), collapse = ",")
), by = transcript_ID]

enriched_span <- tx_span[transcript_id %in% PLOT_SCOPE_TX_IDS]
setnames(enriched_span, "transcript_id", "transcript_ID")
enriched_tx_table <- merge(enriched_span, tx_labels, by.x = "transcript_ID", by.y = "transcript_id", all.x = TRUE)
enriched_tx_table[is.na(classifications), classifications := ""]
enriched_tx_table <- merge(enriched_tx_table, groups_enriched_in_dt, by = "transcript_ID", all.x = TRUE)
## add gene_ID/gene_symbol -- for plot_novel_transcript_events.R's titles and
## reference-track gene lookup.
enriched_tx_table <- merge(enriched_tx_table, gene_map_all[, .(transcript_ID, gene_ID, gene_symbol)],
                            by = "transcript_ID", all.x = TRUE)
fwrite(enriched_tx_table, TX_OUTFILE, sep = "\t")
cat("Wrote", TX_OUTFILE, sprintf("(%d transcripts)\n", nrow(enriched_tx_table)))

## ============================================================
## Step 4: summary table
## calc the % of enriched novel transcripts with >=1 event of
## each type, for [SRSF2, SF3B1, U2AF1_S34, U2AF1_Q157, Other_tumors]
cat("\nStep 4: building group summary table...\n")

## group -> set of enriched, novel transcript_IDs
group_defs <- list(
    SRSF2      = enriched[group == "SRSF2",     transcript_ID],
    SF3B1      = enriched[group == "SF3B1",     transcript_ID],
    U2AF1_S34  = enriched[group == "U2AF1_S34", transcript_ID],
    U2AF1_Q157 = enriched[group == "U2AF1_Q157",transcript_ID],
    Other_tumors = enriched[group == "Other_tumors",transcript_ID]
)

## For each group, for each category: % of that group's enriched novel
## transcripts whose classification list includes that category.
## a transcript labelled "RI,SE" counts toward both RI% and SE%
event_cols <- c("RI", "SE", "A5SS", "A3SS", "NJ")

summarize_group <- function(tx_ids_g) {
    n   <- length(tx_ids_g)
    cls <- novel_tx_table[transcript_id %in% tx_ids_g, classifications]
    pct_vals <- vapply(event_cols, function(ev) {
        if (n == 0) return(NA_real_)
        n_with <- sum(grepl(paste0("(^|,)", ev, "(,|$)"), cls))
        round(100 * n_with / n, 2)
    }, numeric(1))
    as.data.table(c(list(n_enriched_novel = n), as.list(pct_vals)))
}

group_order <- c("SRSF2", "SF3B1", "U2AF1_S34", "U2AF1_Q157", "Other_tumors")
group_summary <- rbindlist(lapply(group_order, function(g) {
    row <- summarize_group(group_defs[[g]])
    row[, group := g]
    row
}))
setcolorder(group_summary, c("group", "n_enriched_novel", event_cols))

cat(sprintf("\n  Group n check: %s\n", paste(sprintf("%s=%d", group_summary$group, group_summary$n_enriched_novel), collapse = ", ")))

print(group_summary)


## ============================================================================
## Step 5: motif-enrichment tests
## - SRSF2 CCNG/GGNG
## - SF3B1 cryptic 3'SS,
## - U2AF1 S34 CAG/TAG
## - U2AF1 Q157 +1G
cat("\nStep 5: motif enrichment tests...\n")

fa <- FaFile(FASTA_FILE)

## per-junction groups_enriched_in, built from whichever (transcript_id,
## junction_id) pairs are passed in -- same idea as Step 3's per-transcript
## version, but at junction granularity since one junction can be used by
## transcripts from more than one group
groups_enriched_in_for <- function(tx_junc_dt) {
    pairs <- unique(merge(tx_junc_dt, enriched[, .(transcript_ID, group)],
                           by.x = "transcript_id", by.y = "transcript_ID",
                           allow.cartesian = TRUE)[, .(junction_id, group)])
    pairs[, .(groups_enriched_in = paste(sort(unique(group)), collapse = ",")), by = junction_id]
}
group_has <- function(col, G) {
    vapply(strsplit(col, ",", fixed = TRUE), function(x) G %in% x, logical(1))
}

count_motif <- function(seq_vec, pattern) {
    vapply(seq_vec, function(s) {
        if (is.na(s) || nchar(s) == 0) return(0L)
        lengths(regmatches(s, gregexpr(pattern, s, perl = TRUE)))
    }, integer(1))
}


#get the seq at the 3'SS so we can check for motifs
get_ss3_seq <- function(chr, acceptor, strand) {
    if (strand == "+") { g_start <- acceptor - 3; g_end <- acceptor      }
    else               { g_start <- acceptor;      g_end <- acceptor + 3 }
    if (g_start < 1) return(NA)
    gr  <- GRanges(seqnames = chr, ranges = IRanges(start = g_start, end = g_end))
    seq <- tryCatch(as.character(scanFa(fa, gr)[[1]]), error = function(e) return(NA))
    if (is.na(seq) || nchar(seq) != 4) return(NA)
    if (strand == "-") seq <- as.character(reverseComplement(DNAString(seq)))
    return(seq)
}

## sequence extraction for the two SE directions
## using the coordinates of the exon in question, lookup the sequence
## in the fasta, revcomp when necessary
extract_exon_seq <- function(chr, str, g_start, g_end) {
    if (is.na(g_start) || is.na(g_end) || g_end < g_start || g_start < 1) return(NA)
    gr <- GRanges(seqnames = chr, ranges = IRanges(start = g_start, end = g_end))
    dna_seq <- tryCatch(as.character(scanFa(fa, gr)[[1]]), error = function(e) return(NA))
    if (is.na(dna_seq) || dna_seq == "") return(NA)
    if (str == "-") dna_seq <- as.character(reverseComplement(DNAString(dna_seq)))
    return(dna_seq)
}

## ------
## SRSF2 CCNG/GGNG test: SE (exon inclusion/exclusion) events only 
cat("  Building SRSF2 test population (SE events only)...\n")

se_excl_uniq <- copy(se_excl_pool)
se_excl_uniq[, ese_seq := mapply(extract_exon_seq, seqnames, strand, start, end)]
se_excl_grps <- groups_enriched_in_for(mapped[event_type == "SE" & skip_check == "clean_skip_1_exons",
                                               .(transcript_id, junction_id)])
se_excl_uniq <- merge(se_excl_uniq, se_excl_grps, by = "junction_id", all.x = TRUE)

se_incl_uniq <- copy(included_exon_span)
se_incl_uniq[, ese_seq := mapply(extract_exon_seq, seqnames, strand, incl_start, incl_end)]
se_incl_grps <- groups_enriched_in_for(se_inclusion_events[, .(transcript_id, junction_id)])
se_incl_uniq <- merge(se_incl_uniq, se_incl_grps, by = "junction_id", all.x = TRUE)

se_junc_uniq <- rbindlist(list(
    se_excl_uniq[, .(junction_id, event_type = "SE", direction = "exclusion", ese_seq, groups_enriched_in)],
    se_incl_uniq[, .(junction_id, event_type = "SE", direction = "inclusion", ese_seq, groups_enriched_in)]
))
#how many CCNG and GGNG motifs are in the skipped/included exon
se_junc_uniq[, n_ccng := count_motif(ese_seq, "CC[ACGT]G")]
se_junc_uniq[, n_ggng := count_motif(ese_seq, "GG[ACGT]G")]
se_junc_uniq[, ccng_ratio := fifelse(n_ccng + n_ggng > 0, n_ccng / (n_ccng + n_ggng), NA)]
se_junc_uniq[, motif_class := fcase(
    is.na(ccng_ratio), "No CCNG/GGNG",
    ccng_ratio > 0.6,  "CCNG-enriched",
    ccng_ratio < 0.4,  "GGNG-enriched",
    default            = "Mixed (0.4-0.6)"
)]

## We expect CCNG-enriched for included exons, but
## GGNG-enriched for excluded exons. Handle this here
se_junc_uniq[, matches_srsf2_pattern := fifelse(
    direction == "inclusion", motif_class == "CCNG-enriched",
                               motif_class == "GGNG-enriched"
)]
cat(sprintf("  SRSF2 test: %d SE junctions eligible (%d exclusion-direction, %d inclusion-direction), %d with a CCNG/GGNG hit\n",
            nrow(se_junc_uniq), nrow(se_excl_uniq), nrow(se_incl_uniq), sum(!is.na(se_junc_uniq$ccng_ratio))))
cat(sprintf("    inclusion-direction CCNG-enriched: %d/%d; exclusion-direction GGNG-enriched: %d/%d\n",
            sum(se_junc_uniq$direction == "inclusion" & se_junc_uniq$motif_class == "CCNG-enriched", na.rm = TRUE),
            sum(se_junc_uniq$direction == "inclusion" & !is.na(se_junc_uniq$ccng_ratio)),
            sum(se_junc_uniq$direction == "exclusion" & se_junc_uniq$motif_class == "GGNG-enriched", na.rm = TRUE),
            sum(se_junc_uniq$direction == "exclusion" & !is.na(se_junc_uniq$ccng_ratio))))

## ------
## SF3B1 / U2AF1 S34 / U2AF1 Q157 tests
## these all use A3SS events only
cat("  Building SF3B1/U2AF1 test population (A3SS events only)...\n")

a3ss      <- mapped[event_type == "A3SS"]
a3ss_grps <- groups_enriched_in_for(a3ss[, .(transcript_id, junction_id)])
a3ss_uniq <- unique(a3ss, by = "junction_id")
a3ss_uniq <- merge(a3ss_uniq, a3ss_grps, by = "junction_id", all.x = TRUE)

## do a sanity check as we extract the 3'SS sequences. If 95% of them don't match "AG"
## then we've probably screwed something up.
a3ss_uniq[, ss3_seq := mapply(get_ss3_seq, seqnames, acceptor_pos, strand)]
ss3_vals <- a3ss_uniq[!is.na(ss3_seq), ss3_seq]
pct_ag   <- if (length(ss3_vals) > 0) mean(substr(ss3_vals, 2, 3) == "AG") else 0
cat(sprintf("  A3SS 3'SS AG sanity check: %.1f%% (n=%d)\n", pct_ag * 100, length(ss3_vals)))
if (pct_ag < 0.95)
    stop(sprintf("3'SS AG sanity check failed: %.1f%%", pct_ag * 100), call. = FALSE)

a3ss_uniq[, u2af1_s34_cag   := substr(ss3_seq, 1, 1) == "C"]
a3ss_uniq[, u2af1_s34_tag   := substr(ss3_seq, 1, 1) == "T"]
a3ss_uniq[, u2af1_q157_flag := substr(ss3_seq, 4, 4) == "G"]

## SF3B1 test needs the distance from the novel acceptor to the nearest
## known acceptor of the same gene, so we can look for event within
## that 50bp window
ref_acc_dt <- unique(ref_junctions[, .(seqnames, strand, gene_id, ref_acc = acceptor_pos)])
setkey(ref_acc_dt, seqnames, strand, gene_id, ref_acc)

a3ss_uniq[, sf3b1_dist := mapply(function(chr, str, acc, gid) {
    if (is.na(gid)) return(NA)
    gid_vec <- strsplit(gid, ",", fixed = TRUE)[[1]]
    cands   <- ref_acc_dt[.(chr, str, gid_vec), ref_acc]
    cands   <- cands[!is.na(cands)]
    if (length(cands) == 0) return(NA)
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
a3ss_uniq[, sf3b1_cryptic_flag := !is.na(sf3b1_dist) & sf3b1_dist >= 10 & sf3b1_dist <= 50]

cat(sprintf("  A3SS test population: %d unique junctions\n", nrow(a3ss_uniq)))

## pull togeter into a final comparison table
## each group's own designated test vs the junctions that aren't enriched
## in any splice mutant samples as background. 
SPLICE_MUTANT_GROUPS <- c("SRSF2", "SF3B1", "U2AF1_S34", "U2AF1_Q157")

pct_or_na  <- function(num, denom) if (denom > 0) round(100 * num / denom, 2) else NA_real_
fisher_pct <- function(num_g, denom_g, num_o, denom_o) {
    if (denom_g < 2 || denom_o < 2) return(NA_real_)
    suppressWarnings(fisher.test(matrix(
        c(num_g, denom_g - num_g,
          num_o, denom_o - num_o), nrow = 2)))$p.value
}
is_control <- function(col) {
    vapply(strsplit(col, ",", fixed = TRUE),
           function(x) !any(SPLICE_MUTANT_GROUPS %in% x), logical(1))
}

## SRSF2 / CCNG-enriched fraction of eligible SE junctions
srsf2_g <- se_junc_uniq[group_has(groups_enriched_in, "SRSF2") & !is.na(ccng_ratio)]
srsf2_o <- se_junc_uniq[is_control(groups_enriched_in)         & !is.na(ccng_ratio)]
n_g <- nrow(srsf2_g); n_o <- nrow(srsf2_o)
num_g <- sum(srsf2_g$matches_srsf2_pattern); num_o <- sum(srsf2_o$matches_srsf2_pattern)
row_srsf2 <- data.table(test = "SRSF2_CCNG", group = "SRSF2",
    n_group_elig = n_g, pct_group = pct_or_na(num_g, n_g),
    n_control_elig = n_o, pct_control = pct_or_na(num_o, n_o),
    fisher_p = fisher_pct(num_g, n_g, num_o, n_o))

## SF3B1 / cryptic 3'SS @ 10-50nt fraction of A3SS junctions
sf3b1_g <- a3ss_uniq[group_has(groups_enriched_in, "SF3B1")]
sf3b1_o <- a3ss_uniq[is_control(groups_enriched_in)]
n_g <- nrow(sf3b1_g); n_o <- nrow(sf3b1_o)
num_g <- sum(sf3b1_g$sf3b1_cryptic_flag, na.rm = TRUE); num_o <- sum(sf3b1_o$sf3b1_cryptic_flag, na.rm = TRUE)
row_sf3b1 <- data.table(test = "SF3B1_cryptic", group = "SF3B1",
    n_group_elig = n_g, pct_group = pct_or_na(num_g, n_g),
    n_control_elig = n_o, pct_control = pct_or_na(num_o, n_o),
    fisher_p = fisher_pct(num_g, n_g, num_o, n_o))

## U2AF1_S34 / CAG fraction of (CAG+TAG) A3SS junctions
s34_g <- a3ss_uniq[group_has(groups_enriched_in, "U2AF1_S34")]
s34_o <- a3ss_uniq[is_control(groups_enriched_in)]
n_g   <- sum(s34_g$u2af1_s34_cag | s34_g$u2af1_s34_tag, na.rm = TRUE)
n_o   <- sum(s34_o$u2af1_s34_cag | s34_o$u2af1_s34_tag, na.rm = TRUE)
num_g <- sum(s34_g$u2af1_s34_cag, na.rm = TRUE); num_o <- sum(s34_o$u2af1_s34_cag, na.rm = TRUE)
row_s34 <- data.table(test = "U2AF1_S34_CAG", group = "U2AF1_S34",
    n_group_elig = n_g, pct_group = pct_or_na(num_g, n_g),
    n_control_elig = n_o, pct_control = pct_or_na(num_o, n_o),
    fisher_p = fisher_pct(num_g, n_g, num_o, n_o))

## U2AF1_Q157 / +1 G fraction of A3SS junctions
q157_g <- a3ss_uniq[group_has(groups_enriched_in, "U2AF1_Q157")]
q157_o <- a3ss_uniq[is_control(groups_enriched_in)]
n_g <- nrow(q157_g); n_o <- nrow(q157_o)
num_g <- sum(q157_g$u2af1_q157_flag, na.rm = TRUE); num_o <- sum(q157_o$u2af1_q157_flag, na.rm = TRUE)
row_q157 <- data.table(test = "U2AF1_Q157_G+1", group = "U2AF1_Q157",
    n_group_elig = n_g, pct_group = pct_or_na(num_g, n_g),
    n_control_elig = n_o, pct_control = pct_or_na(num_o, n_o),
    fisher_p = fisher_pct(num_g, n_g, num_o, n_o))

motif_summary <- rbindlist(list(row_srsf2, row_sf3b1, row_s34, row_q157))
motif_summary[, fisher_padj := p.adjust(fisher_p, method = "BH")]

MOTIF_OUTFILE <- outfile("rmats_motif_enrichment_by_group.tsv")
fwrite(motif_summary, MOTIF_OUTFILE, sep = "\t")
cat("Wrote", MOTIF_OUTFILE, "\n")
print(motif_summary)

## ============================================================================
## Step 6: transcript-level mechanism attribution
## take each group and start with the transcripts that are enriched
## then ask, how many have at least one novel junction with the right
## type (e.g. A3SS for U2AF1 S34F) - that's the denominator.
## then ask, how many transcripts have at least one junction with the
## right splicing motif (the numerator).
## compare to other tumors as a control population. 
cat("\nStep 6: transcript-level mechanism attribution...\n")

## one row per novel junction per mechanism: is this junction eligible,
## and does it match the pattern
## SRSF2 grabs se_junc_uniq (SE - CCNG/GGNG)
## others all use a3ss_uniq (A3SS-only)
srsf2_pop <- se_junc_uniq[, .(junction_id,
                               eligible = !is.na(ccng_ratio),
                               matching = !is.na(ccng_ratio) & matches_srsf2_pattern)]
sf3b1_pop <- a3ss_uniq[, .(junction_id, eligible = TRUE,
                            matching = !is.na(sf3b1_cryptic_flag) & sf3b1_cryptic_flag)]
s34_pop   <- a3ss_uniq[, .(junction_id, eligible = TRUE,
                            matching = !is.na(u2af1_s34_cag) & u2af1_s34_cag)]
q157_pop  <- a3ss_uniq[, .(junction_id, eligible = TRUE,
                            matching = !is.na(u2af1_q157_flag) & u2af1_q157_flag)]
mech_pop <- list(SRSF2 = srsf2_pop, SF3B1 = sf3b1_pop,
                  U2AF1_S34 = s34_pop, U2AF1_Q157 = q157_pop)

## is each transcript eligible - does it have the right type of event
## such that it could be affected by the splice alteration?
classify_transcripts <- function(tx_ids, mechanism) {
    if (length(tx_ids) == 0) {
        return(data.table(transcript_id = character(0), n_novel_junctions = integer(0),
                           n_eligible_junctions = integer(0), n_attributable_junctions = integer(0),
                           category = character(0)))
    }
    jx_sub <- classified_events[transcript_id %in% tx_ids, .(transcript_id, junction_id)]
    jx_sub <- merge(jx_sub, mech_pop[[mechanism]], by = "junction_id", all.x = TRUE)
    jx_sub[, `:=`(eligible = fifelse(is.na(eligible), FALSE, eligible),
                  matching = fifelse(is.na(matching), FALSE, matching))]

    per_tx <- jx_sub[, .(
        n_novel_junctions        = .N,
        n_eligible_junctions     = sum(eligible),
        n_attributable_junctions = sum(matching)
    ), by = transcript_id]

    ## transcripts with zero novel junctions never appear in classified_events --
    ## add them back explicitly so they're counted, not silently dropped.
    no_jx_ids <- setdiff(tx_ids, per_tx$transcript_id)
    if (length(no_jx_ids) > 0) {
        per_tx <- rbind(per_tx,
                         data.table(transcript_id = no_jx_ids, n_novel_junctions = 0L,
                                    n_eligible_junctions = 0L, n_attributable_junctions = 0L))
    }
    per_tx[, category := fcase(
        n_novel_junctions == 0,        "no_novel_junctions",
        n_eligible_junctions == 0,     "not_eligible",
        n_attributable_junctions == 0, "eligible_not_attributable",
        default                        = "attributable"
    )]
    per_tx
}

## summary: how many of tx_ids had at least 1 eligible junction, and of
## those, how many had at least 1 matching junction
summarize_mechanism <- function(tx_ids, mechanism) {
    per_tx       <- classify_transcripts(tx_ids, mechanism)
    n_elig_total <- sum(per_tx$category %in% c("attributable", "eligible_not_attributable"))
    n_attr       <- sum(per_tx$category == "attributable")
    data.table(
        tx_enriched_novel          = length(tx_ids),
        tx_with_eligible_junctions = n_elig_total,
        junc_matching_pattern      = n_attr,
        pct_matching               = pct_or_na(n_attr, n_elig_total)
    )
}

## one-sided Fisher's exact test: is the matching-pattern proportion (of
## eligible transcripts) higher in the mutant group than in the control?
fisher_greater <- function(num_g, denom_g, num_o, denom_o) {
    if (denom_g < 2 || denom_o < 2) return(NA_real_)
    suppressWarnings(fisher.test(matrix(
        c(num_g, denom_g - num_g,
          num_o, denom_o - num_o), nrow = 2), alternative = "greater"))$p.value
}

mech_order <- c("SF3B1", "SRSF2", "U2AF1_S34", "U2AF1_Q157")
ctrl_ids   <- group_defs$Other_tumors

mech_attribution <- rbindlist(lapply(mech_order, function(m) {
    case <- summarize_mechanism(group_defs[[m]], m)
    ctrl <- summarize_mechanism(ctrl_ids, m)
    setnames(ctrl, c("tx_with_eligible_junctions", "junc_matching_pattern", "pct_matching"),
                   c("ctrl_tx_with_eligible_junctions", "ctrl_junc_matching_pattern", "ctrl_pct_matching"))
    ctrl[, tx_enriched_novel := NULL]

    row <- cbind(data.table(group = m, mechanism = m), case, ctrl)
    row[, pvalue := fisher_greater(junc_matching_pattern, tx_with_eligible_junctions,
                                    ctrl_junc_matching_pattern, ctrl_tx_with_eligible_junctions)]
    row
}))
setcolorder(mech_attribution,
            c("group", "mechanism", "tx_enriched_novel", "tx_with_eligible_junctions",
              "junc_matching_pattern", "pct_matching", "ctrl_tx_with_eligible_junctions",
              "ctrl_junc_matching_pattern", "ctrl_pct_matching", "pvalue"))

MECH_OUTFILE <- outfile("transcript_mechanism_attribution.tsv")
fwrite(mech_attribution, MECH_OUTFILE, sep = "\t")
cat("Wrote", MECH_OUTFILE, "\n")
print(mech_attribution)

## ============================================================================
## Step 7: create a plot from the motif-enrichment table
cat("\nStep 7: plotting signature attribution by group...\n")

sig_bar_cols <- c(SRSF2_CCNG = "#D6604D", U2AF1_S34_CAG = "#4DAC26",
                   `U2AF1_Q157_G+1` = "#762A83", SF3B1_cryptic = "#2166AC")
panel_labels <- c(SRSF2_CCNG = "CCNG-enriched\n(SRSF2)",
                   U2AF1_S34_CAG = "U2AF1 S34\n(CAG/CAG+TAG)",
                   `U2AF1_Q157_G+1` = "U2AF1 Q157P\n(G at +1)",
                   SF3B1_cryptic = "SF3B1 cryptic\n(10-50 nt)")
panel_order <- c("SRSF2_CCNG", "U2AF1_S34_CAG", "U2AF1_Q157_G+1", "SF3B1_cryptic")

fmt_padj <- function(p) {
    if (is.na(p)) return("")
    if (p < 0.001) return("p<0.001")
    sprintf("p=%.3f", p)
}

attrib_panels <- lapply(panel_order, function(tst) {
    row <- motif_summary[test == tst]
    if (nrow(row) == 0) return(NULL)

    bg_label  <- sprintf("Background\n(n=%d)", row$n_control_elig)
    poi_label <- sprintf("%s\n(n=%d)", row$group, row$n_group_elig)

    dat <- data.table(
        bar      = factor(c(bg_label, poi_label), levels = c(bg_label, poi_label)),
        pct      = c(row$pct_control, row$pct_group),
        pval_lbl = c("", fmt_padj(row$fisher_padj))
    )

    ggplot(dat, aes(x = bar, y = pct, fill = bar)) +
        geom_col(alpha = 0.85) +
        geom_text(data = dat[pval_lbl != ""],
                  aes(label = pval_lbl), vjust = -0.4, size = 3.2, colour = "black") +
        scale_fill_manual(
            values = setNames(c("grey60", sig_bar_cols[[tst]]), c(bg_label, poi_label)),
            guide  = "none") +
        scale_y_continuous(expand = expansion(mult = c(0.02, 0.18)),
                           labels = function(x) paste0(x, "%")) +
        labs(title = panel_labels[[tst]], x = NULL,
             y = if (tst == "U2AF1_S34_CAG") "% junctions (CAG+TAG only)" else "% junctions") +
        theme_classic(base_size = 10) +
        theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
              plot.title  = element_text(size = 10, face = "bold"))
})
attrib_panels <- Filter(Negate(is.null), attrib_panels)

p_attrib <- wrap_plots(attrib_panels, ncol = 2) +
    plot_annotation(title = "Novel transcript signatures")

ATTRIB_OUTFILE <- outfile("splice_attribution_by_group.pdf")
pdf(ATTRIB_OUTFILE, width = 4, height = 5)
print(p_attrib)
invisible(dev.off())
cat("Wrote", ATTRIB_OUTFILE, "\n")


## ============================================================================
## Step 8: export exon/junction-level data needed to plot these events
## using plot_novel_transcript_events.R.
## for now, just dumping the enriched transcripts to keep things small.
## Could modify it later to dump everything, if desired.
cat("\nStep 8: exporting plotting data for enriched novel transcripts...\n")

enriched_novel_exon_coords <- exon_dt[transcript_id %in% PLOT_SCOPE_TX_IDS]
setnames(enriched_novel_exon_coords, "transcript_id", "transcript_ID")
setorder(enriched_novel_exon_coords, transcript_ID, start)
enriched_novel_exon_coords[, exon_number := seq_len(.N), by = transcript_ID]
NOVEL_EXON_OUTFILE <- outfile("enriched_novel_exon_coords.tsv")
fwrite(enriched_novel_exon_coords, NOVEL_EXON_OUTFILE, sep = "\t")
cat("Wrote", NOVEL_EXON_OUTFILE, sprintf("(%d exons, %d transcripts)\n",
    nrow(enriched_novel_exon_coords), uniqueN(enriched_novel_exon_coords$transcript_ID)))

## candidate genes for every enriched (or, in TEST_MODE, every) transcript
enriched_gene_ids <- unique(tx_gene_pairs[transcript_ID %in% PLOT_SCOPE_TX_IDS, gene_ID])

enriched_ref_exon_coords <- unique(ens_exon_dt[gene_id %in% enriched_gene_ids,
    .(gene_id, seqnames, start, end, strand)])
REF_EXON_OUTFILE <- outfile("enriched_ref_exon_coords.tsv")
fwrite(enriched_ref_exon_coords, REF_EXON_OUTFILE, sep = "\t")
cat("Wrote", REF_EXON_OUTFILE, sprintf("(%d exons, %d genes)\n",
    nrow(enriched_ref_exon_coords), uniqueN(enriched_ref_exon_coords$gene_id)))

enriched_ref_junctions <- unique(ref_junctions[gene_id %in% enriched_gene_ids,
    .(gene_id, seqnames, strand, donor_pos, acceptor_pos)])
REF_JUNC_OUTFILE <- outfile("enriched_ref_junctions.tsv")
fwrite(enriched_ref_junctions, REF_JUNC_OUTFILE, sep = "\t")
cat("Wrote", REF_JUNC_OUTFILE, sprintf("(%d junctions, %d genes)\n",
    nrow(enriched_ref_junctions), uniqueN(enriched_ref_junctions$gene_id)))

## ============================================================================
## Step 9: barplot of rMATS classification by group
## For each splicing-factor-mutant group (Other_tumors excluded -- it's a
## control population, not a mutant group), what % of its enriched novel
## transcripts carry at least one junction of each classification
## (RI/SE/A5SS/A3SS/NJ)? Reuses group_summary/event_cols from Step 4 -- these
## percentages don't sum to 100%, since a transcript can carry more than one
## junction type (e.g. both an SE and an A3SS junction).
cat("\nStep 9: plotting rMATS classification by group...\n")

plot_group_order <- setdiff(group_order, "Other_tumors")

class_plot_dt <- melt(group_summary[group %in% plot_group_order],
                       id.vars = c("group", "n_enriched_novel"),
                       measure.vars = event_cols,
                       variable.name = "classification", value.name = "pct")
class_plot_dt[, classification := factor(classification, levels = event_cols)]

## facet label carries the group's n so it reads like "SRSF2 (n=990)"
group_label_lookup <- setNames(
    sprintf("%s (n=%d)", group_summary$group, group_summary$n_enriched_novel),
    group_summary$group)
class_plot_dt[, group_label := factor(group_label_lookup[group],
                                       levels = group_label_lookup[plot_group_order])]

p_class <- ggplot(class_plot_dt, aes(x = classification, y = pct, fill = classification)) +
    geom_col() +
    geom_text(aes(label = ifelse(is.na(pct), "", sprintf("%.1f%%", pct))),
              vjust = -0.4, size = 2.6) +
    facet_wrap(~ group_label, nrow = 2, ncol = 2) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.15)),
                        labels = function(x) paste0(x, "%")) +
    labs(title = "rMATS classification of enriched novel transcripts, by group",
         subtitle = "Percentages need not sum to 100% -- a transcript can carry more than one junction type",
         x = NULL, y = "% of enriched novel transcripts") +
    theme_classic(base_size = 11) +
    theme(legend.position = "none",
          strip.text  = element_text(face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1))

CLASS_OUTFILE <- outfile("rmats_classification_by_group.pdf")
pdf(CLASS_OUTFILE, width = 7, height = 7)
print(p_class)
invisible(dev.off())
cat("Wrote", CLASS_OUTFILE, "\n")
