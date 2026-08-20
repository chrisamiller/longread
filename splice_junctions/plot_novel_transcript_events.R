suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
})

## Gene-track plots of enriched novel transcripts: reference splice graph
## (top track) vs. the novel transcript's own exon structure (bottom track),
## with every classified event (A5SS/A3SS/SE/RI/NJ) labeled at the junction
## (or, for RI, the swallowed-intron span) that produced it.
##
## Inputs are all written by rmats_assignments.R (Step 3's enriched table,
## Step 2's detail table, and Step 7's plotting-support exports) -- run that
## script first (or `Rscript rmats_assignments.R --test` for the tests/
## synthetic fixture, then this script's own --test flag). This script itself
## never touches the GTF/CPM/FASTA inputs or re-derives any classification, so
## iterating on plot code/aesthetics never requires re-running
## rmats_assignments.R -- only re-run that if the classification logic itself
## changes.
##
## Usage:
##   Rscript plot_novel_transcript_events.R                       # every enriched transcript
##   Rscript plot_novel_transcript_events.R --tx=ESPRESSO:chr10:1241:92               # one specific transcript
##   Rscript plot_novel_transcript_events.R --tx=ID1,ID2,ID3 out.pdf                  # a specific few
##   Rscript plot_novel_transcript_events.R --test                                    # every transcript in tests/ (run `Rscript rmats_assignments.R --test` first)

args <- commandArgs(trailingOnly = TRUE)
TEST_MODE <- "--test" %in% args
args <- args[args != "--test"]
tx_arg_idx <- grep("^--tx=", args)

EXPLICIT_TX_IDS <- NULL
if (length(tx_arg_idx) > 0) {
    EXPLICIT_TX_IDS <- strsplit(sub("^--tx=", "", args[tx_arg_idx]), ",", fixed = TRUE)[[1]]
    args <- args[-tx_arg_idx]
}

OUT_PDF <- if (length(args) >= 1) {
    args[1]
} else if (!is.null(EXPLICIT_TX_IDS)) {
    "example_novel_transcript_plots_tx.pdf"
} else if (TEST_MODE) {
    "tests/test_novel_transcript_plots.pdf"
} else {
    "novel_transcript_plots.pdf"
}

## TEST_MODE points at the tests/test_* fixture exports (see
## tests/generate_fixture.py and rmats_assignments.R --test) instead of the
## real enriched-transcript exports -- these cover every synthetic scenario
## transcript, not just an enriched-tagged subset (rmats_assignments.R's Step
## 3/7 widen PLOT_SCOPE_TX_IDS to "every transcript in the fixture" whenever
## TEST_MODE is on, specifically so this file has something to plot for all
## of them).
if (TEST_MODE) {
    TX_FILE         <- "tests/test_enriched_tx_details.tsv"
    DETAIL_FILE     <- "tests/test_novel_junction_classification.tsv"
    NOVEL_EXON_FILE <- "tests/test_enriched_novel_exon_coords.tsv"
    REF_EXON_FILE   <- "tests/test_enriched_ref_exon_coords.tsv"
    REF_JUNC_FILE   <- "tests/test_enriched_ref_junctions.tsv"
} else {
    TX_FILE         <- "enriched_tx_details.tsv"
    DETAIL_FILE     <- "novel_junction_classification.tsv"
    NOVEL_EXON_FILE <- "enriched_novel_exon_coords.tsv"
    REF_EXON_FILE   <- "enriched_ref_exon_coords.tsv"
    REF_JUNC_FILE   <- "enriched_ref_junctions.tsv"
}

for (f in c(TX_FILE, DETAIL_FILE, NOVEL_EXON_FILE, REF_EXON_FILE, REF_JUNC_FILE))
    if (!file.exists(f)) stop("Required file not found: ", f,
        " -- run rmats_assignments.R first", if (TEST_MODE) " (with --test)" else "", ".", call. = FALSE)

## na.strings includes "" throughout -- fwrite() writes NA as a blank field,
## and fread's default na.strings ("NA" only) would otherwise read those
## blanks back as "" rather than NA, silently breaking is.na() checks
## downstream (site_type/skip_check, and gene_ID/gene_symbol for the small
## number of ESPRESSO transcripts with no gene assignment at all).
tx_table    <- fread(TX_FILE, na.strings = c("NA", ""))
detail      <- fread(DETAIL_FILE, na.strings = c("NA", ""))
novel_exons <- fread(NOVEL_EXON_FILE)
ref_exons   <- fread(REF_EXON_FILE)
ref_juncs   <- fread(REF_JUNC_FILE)

tx_ids <- if (!is.null(EXPLICIT_TX_IDS)) EXPLICIT_TX_IDS else tx_table$transcript_ID
cat(sprintf("Plotting %d transcript(s) -> %s\n", length(tx_ids), OUT_PDF))

## categorical event-type palette (validated: fixed order, CVD-safe adjacent
## pairs -- see dataviz skill reference palette, slots 1-5)
EVENT_COLORS <- c(
    A5SS = "#2a78d6",  # blue
    A3SS = "#eb6834",  # orange
    SE   = "#1baf7a",  # aqua
    RI   = "#eda100",  # yellow
    NJ   = "#e87ba4"   # magenta
)
REF_FILL   <- "#8a8a86"  # neutral gray -- reference track exons
REF_LINE   <- "#1b3a63"  # dark blue -- tick marks for a splice site masked inside another exon's box (white read too much like a literal gap/break in the exon)
NOVEL_FILL <- "#3a3a38"  # darker neutral -- novel track exons/introns (structure, not category)

Y_REF        <- 2
Y_NOVEL      <- 1
BOX_H        <- 0.32
LABEL_TOP    <- Y_NOVEL - BOX_H - 0.16   # y of the first (shallowest) label row
STAGGER_STEP <- 0.34                     # vertical spacing between staggered label rows

MIN_EXON_FRAC <- 0.006  # minimum exon box width, as a fraction of the plot's x-range

## Real exons (often <200bp) are frequently a tiny fraction of a gene's full
## span (often >100kb) -- rendered at true scale they collapse to sub-pixel
## hairlines, indistinguishable from the connecting lines around them.
## Widen any exon below min_width up to min_width, symmetrically, but never
## past the midpoint of the gap to its nearest already-placed neighbor, so
## two genuinely distinct (if both tiny) exons never grow into visually
## merging with each other. Processes each group (start, end) independently
## in genomic order; `min_width` is in the same units as start/end.
widen_to_min_width <- function(starts, ends, min_width) {
    n <- length(starts)
    if (n == 0) return(list(start = starts, end = ends))
    ord <- order(starts)
    s <- starts[ord]; e <- ends[ord]
    for (i in seq_len(n)) {
        w <- e[i] - s[i]
        if (w >= min_width) next
        grow_each  <- (min_width - w) / 2
        left_room  <- if (i > 1) max(0, (s[i] - e[i - 1]) / 2) else grow_each
        right_room <- if (i < n) max(0, (s[i + 1] - e[i]) / 2) else grow_each
        s[i] <- s[i] - min(grow_each, left_room)
        e[i] <- e[i] + min(grow_each, right_room)
    }
    out_start <- starts; out_end <- ends
    out_start[ord] <- s; out_end[ord] <- e
    list(start = out_start, end = out_end)
}

## Greedily assign each label a vertical "row" (0, 1, 2, ...) so that labels
## whose x-positions are within `min_gap` of each other end up on different
## rows instead of overlapping. Labels are processed in x order; each gets the
## shallowest row not already "occupied" near that x by an earlier label.
assign_stagger_rows <- function(x, min_gap, max_rows = 8L) {
    ord      <- order(x)
    rows     <- integer(length(x))
    last_x   <- rep(-Inf, max_rows)
    for (i in ord) {
        candidates <- which(x[i] - last_x >= min_gap)
        r <- if (length(candidates) > 0) candidates[1] else which.min(last_x)
        rows[i] <- r
        last_x[r] <- x[i]
    }
    rows - 1L
}

## ------------------------------------------------------------------
## build one ggplot for a single novel transcript
plot_one_transcript <- function(tx_id) {
    tx_row <- tx_table[transcript_ID == tx_id]
    if (nrow(tx_row) == 0) return(NULL)

    nov_ex <- novel_exons[transcript_ID == tx_id][order(start)]
    if (nrow(nov_ex) == 0) return(NULL)

    ## a small number of ESPRESSO transcripts have no gene assignment at all
    ## (gene_ID is genuinely NA upstream, not a lookup failure here) -- make
    ## that explicit rather than rendering a blank title and an
    ## unexplained-empty reference track
    gene_ids  <- if (is.na(tx_row$gene_ID[1])) character(0) else strsplit(tx_row$gene_ID[1], ",", fixed = TRUE)[[1]]
    gene_name <- tx_row$gene_symbol[1]
    if (is.na(gene_name) && length(gene_ids) > 0) gene_name <- paste(gene_ids, collapse = ",")
    if (is.na(gene_name)) gene_name <- "(no gene assigned)"

    ref_ex <- unique(ref_exons[gene_id %in% gene_ids, .(seqnames, start, end)])
    ref_jn <- unique(ref_juncs[gene_id %in% gene_ids, .(donor_pos, acceptor_pos)])

    ev <- detail[transcript_id == tx_id]

    x_min <- min(c(nov_ex$start, ref_ex$start, tx_row$start))
    x_max <- max(c(nov_ex$end,   ref_ex$end,   tx_row$end))
    pad   <- max(1L, round(0.03 * (x_max - x_min)))
    min_exon_width <- MIN_EXON_FRAC * (x_max - x_min + 2 * pad)

    ## widen sub-pixel exons for visibility -- purely a rendering adjustment;
    ## `ref_ex`'s original start/end (not this widened copy) still drives the
    ## site-coverage check below where exact genomic coordinates matter
    ref_ex_wide <- if (nrow(ref_ex) > 0) {
        w <- widen_to_min_width(ref_ex$start, ref_ex$end, min_exon_width)
        data.table(start = w$start, end = w$end)
    } else data.table(start = numeric(0), end = numeric(0))

    ## ---- reference track: exon boxes + one line per known junction ----
    ref_rects <- if (nrow(ref_ex_wide) > 0)
        data.table(xmin = ref_ex_wide$start, xmax = ref_ex_wide$end, ymin = Y_REF - BOX_H, ymax = Y_REF + BOX_H)
    else data.table(xmin = numeric(0), xmax = numeric(0), ymin = numeric(0), ymax = numeric(0))

    ref_lines <- if (nrow(ref_jn) > 0)
        data.table(x = pmin(ref_jn$donor_pos, ref_jn$acceptor_pos),
                   xend = pmax(ref_jn$donor_pos, ref_jn$acceptor_pos),
                   y = Y_REF, yend = Y_REF)
    else data.table(x = numeric(0), xend = numeric(0), y = numeric(0), yend = numeric(0))

    ## pooling exons across every annotated transcript of the gene means an
    ## alternative/overlapping exon from one isoform can sit directly on top
    ## of another isoform's connecting line, hiding exactly where that
    ## splice site is. Only a donor/acceptor coordinate that falls *strictly
    ## inside* some exon's TRUE (un-widened) span -- not at its own edge,
    ## which is already visible as the box boundary and needs no extra mark
    ## -- gets a thin tick drawn on top of the exon fill.
    ## deliberately checked against the raw ref_ex coordinates, not the
    ## min-width-widened ref_ex_wide used for rendering: widening a short
    ## exon for visibility can make its rendered box reach well past its
    ## true boundary in a densely-packed region, which would flag sites as
    ## "masked" that are really just sitting in open space next to a tiny
    ## exon -- the tick is meant to mark genuine biological masking (one
    ## isoform's exon truly overlapping another's splice site), not an
    ## artifact of the rendering trick.
    ref_site_positions <- if (nrow(ref_jn) > 0) unique(c(ref_jn$donor_pos, ref_jn$acceptor_pos)) else numeric(0)
    covered <- if (length(ref_site_positions) > 0 && nrow(ref_ex) > 0)
        vapply(ref_site_positions, function(p) any(p > ref_ex$start & p < ref_ex$end), logical(1))
    else logical(0)
    ref_site_ticks <- data.table(x = ref_site_positions[covered])

    ## ---- novel track: this transcript's own exons + connecting lines ----
    nov_ex_wide <- {
        w <- widen_to_min_width(nov_ex$start, nov_ex$end, min_exon_width)
        data.table(start = w$start, end = w$end)
    }
    nov_rects <- data.table(xmin = nov_ex_wide$start, xmax = nov_ex_wide$end,
                             ymin = Y_NOVEL - BOX_H, ymax = Y_NOVEL + BOX_H)
    nov_lines <- if (nrow(nov_ex) >= 2)
        data.table(x = nov_ex$end[-nrow(nov_ex)], xend = nov_ex$start[-1],
                   y = Y_NOVEL, yend = Y_NOVEL)
    else data.table(x = numeric(0), xend = numeric(0), y = numeric(0), yend = numeric(0))

    ## ---- event labels ----
    ## junction-type events (A5SS/A3SS/SE/NJ) share their exact donor/acceptor
    ## coordinates with one of the gaps in nov_lines above (they're derived
    ## from the same consecutive-exon pairs) -- so the *same* lo/hi span is
    ## used to (a) highlight that specific intron segment in the event's
    ## color, directly showing which two exons it connects, and (b) anchor a
    ## leader line down to the (possibly staggered) text label, so it's
    ## unambiguous which line a label belongs to even when several
    ## junctions sit close together on the genomic scale.
    junc_ev <- ev[event_type %in% c("A5SS", "A3SS", "SE", "NJ")]
    min_gap <- 0.055 * (x_max - x_min + 2 * pad)

    junc_highlights <- data.table(x = numeric(0), xend = numeric(0), event_type = character(0))
    leaders          <- data.table(x = numeric(0), y = numeric(0), yend = numeric(0), event_type = character(0))
    junc_labels      <- data.table(x = numeric(0), y = numeric(0), label = character(0), event_type = character(0))

    if (nrow(junc_ev) > 0) {
        junc_ev[, `:=`(lo = pmin(donor_pos, acceptor_pos), hi = pmax(donor_pos, acceptor_pos))]
        junc_ev[, xmid := (lo + hi) / 2]
        junc_ev[, row  := assign_stagger_rows(xmid, min_gap)]
        junc_ev[, label_y := LABEL_TOP - row * STAGGER_STEP]

        ## only show the (extension/shortening) sub-label for genuine A3SS/A5SS
        ## calls -- reclassified-to-NJ junctions also carry a site_type (e.g.
        ## "none", the reason they failed validation), which is useful in the
        ## detail table for QC but would just read as clutter on the plot
        show_subtype <- junc_ev$site_type %in% c("extension", "shortening")
        junc_ev[, lbl := fifelse(show_subtype,
                                  sprintf("%s (%s)", event_type, site_type),
                                  event_type)]

        junc_highlights <- junc_ev[, .(x = lo, xend = hi, event_type)]
        leaders          <- junc_ev[, .(x = xmid, y = Y_NOVEL - BOX_H, yend = label_y + 0.06, event_type)]
        junc_labels      <- junc_ev[, .(x = xmid, y = label_y, label = lbl, event_type)]
    }

    ri_ev <- ev[event_type == "RI"]
    ri_rects <- if (nrow(ri_ev) > 0) {
        lo <- pmin(ri_ev$donor_pos, ri_ev$acceptor_pos)
        hi <- pmax(ri_ev$donor_pos, ri_ev$acceptor_pos)
        w  <- widen_to_min_width(lo, hi, min_exon_width * 0.6)
        data.table(xmin = w$start, xmax = w$end, ymin = Y_NOVEL - BOX_H, ymax = Y_NOVEL + BOX_H)
    } else data.table(xmin = numeric(0), xmax = numeric(0), ymin = numeric(0), ymax = numeric(0))
    ri_labels <- if (nrow(ri_ev) > 0) {
        data.table(x = (pmin(ri_ev$donor_pos, ri_ev$acceptor_pos) + pmax(ri_ev$donor_pos, ri_ev$acceptor_pos)) / 2,
                   y = Y_NOVEL, label = "RI")
    } else data.table(x = numeric(0), y = numeric(0), label = character(0))

    n_rows   <- if (nrow(junc_labels) > 0) max(junc_ev$row) else 0L
    y_bottom <- LABEL_TOP - n_rows * STAGGER_STEP - 0.22

    title_str <- sprintf("%s  -  %s", gene_name, tx_id)
    subtitle_str <- sprintf("%s:%s-%s (%s)   classifications: %s   enriched in: %s",
                             tx_row$seqnames[1], format(tx_row$start[1], big.mark = ","),
                             format(tx_row$end[1], big.mark = ","),
                             nov_ex$strand[1],
                             fifelse(tx_row$classifications[1] == "", "(none)", tx_row$classifications[1]),
                             tx_row$groups_enriched_in[1])

    ggplot() +
        geom_segment(data = ref_lines, aes(x = x, xend = xend, y = y, yend = yend),
                     color = REF_FILL, linewidth = 0.5) +
        geom_rect(data = ref_rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                  fill = REF_FILL, color = NA) +
        { if (nrow(ref_site_ticks) > 0)
            geom_segment(data = ref_site_ticks,
                         aes(x = x, xend = x, y = Y_REF - BOX_H, yend = Y_REF + BOX_H),
                         color = REF_LINE, linewidth = 0.45) } +
        geom_segment(data = nov_lines, aes(x = x, xend = xend, y = y, yend = yend),
                     color = NOVEL_FILL, linewidth = 0.5) +
        { if (nrow(junc_highlights) > 0)
            geom_segment(data = junc_highlights, aes(x = x, xend = xend, y = Y_NOVEL, yend = Y_NOVEL, color = event_type),
                         linewidth = 1.4) } +
        { if (nrow(leaders) > 0)
            geom_segment(data = leaders, aes(x = x, xend = x, y = y, yend = yend, color = event_type),
                         linewidth = 0.4, linetype = "22") } +
        geom_rect(data = nov_rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                  fill = NOVEL_FILL, color = NA) +
        { if (nrow(ri_rects) > 0)
            geom_rect(data = ri_rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                      fill = EVENT_COLORS["RI"], color = NA, alpha = 0.85) } +
        { if (nrow(ri_labels) > 0)
            geom_text(data = ri_labels, aes(x = x, y = y, label = label),
                      color = "white", fontface = "bold", size = 3) } +
        { if (nrow(junc_labels) > 0)
            geom_label(data = junc_labels, aes(x = x, y = y, label = label, color = event_type),
                       size = 2.6, linewidth = 0, label.padding = unit(0.1, "lines"),
                       fill = "white") } +
        scale_color_manual(values = EVENT_COLORS, guide = "none") +
        scale_x_continuous(labels = scales::comma, limits = c(x_min - pad, x_max + pad)) +
        scale_y_continuous(limits = c(y_bottom, Y_REF + BOX_H + 0.3),
                            breaks = c(Y_NOVEL, Y_REF), labels = c("Novel", "Reference")) +
        labs(title = title_str, subtitle = subtitle_str, x = NULL, y = NULL) +
        theme_minimal(base_size = 11) +
        theme(panel.grid.minor = element_blank(),
              panel.grid.major.y = element_blank(),
              axis.text.y = element_text(face = "bold"),
              plot.title = element_text(face = "bold"),
              plot.subtitle = element_text(size = 8, color = "grey30"))
}

pdf(OUT_PDF, width = 11, height = 5.5)
n_plotted <- 0
for (tx_id in tx_ids) {
    p <- tryCatch(plot_one_transcript(tx_id), error = function(e) {
        cat(sprintf("  skipped %s: %s\n", tx_id, conditionMessage(e)))
        NULL
    })
    if (!is.null(p)) {
        print(p)
        n_plotted <- n_plotted + 1
    }
}
dev.off()
cat(sprintf("Wrote %s (%d transcripts plotted)\n", OUT_PDF, n_plotted))
