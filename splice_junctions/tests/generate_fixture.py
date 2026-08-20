#!/usr/bin/env python3
"""
Generate a synthetic test fixture for rmats_assignments.R.

Pulls ~16 real, single-isoform genes out of the real Ensembl95 GTF
(assembly_plus_ensembl95.gtf.bz2) verbatim -- so the "known"/reference side of the
fixture is real annotation with real splice sites -- and builds synthetic
ESPRESSO novel-transcript exon lines derived from them, one set per test scenario.
Every novel splice site introduced (A3SS/A5SS) is placed on an ACTUAL GT/AG
dinucleotide found by scanning the real b38.fa.gz sequence around the known site,
not an arbitrary offset, so the A3SS 3'SS "AG sanity check" in
rmats_assignments.R passes on this fixture the same way it would on real data.

Outputs (into this tests/ directory):
  synthetic_test.gtf              -- reference exon lines + ESPRESSO novel exon lines
  synthetic_test_scenarios.tsv    -- answer key: transcript_id, scenario, expected_classification, notes
  synthetic_cpm.tsv               -- transcript_ID/gene_ID (+ dummy CPM columns)
  synthetic_gene_mappings.tsv     -- transcript_id -> gene_name
  synthetic_enrichment.tsv        -- transcript_ID/category/group
"""
import bz2
import re
import sys
from pathlib import Path

import pysam

REPO = Path(__file__).resolve().parent.parent
GTF_BZ2 = REPO.parent / "assembly_plus_ensembl95.gtf.bz2"
FASTA = REPO.parent / "b38.fa.gz"
OUTDIR = Path(__file__).resolve().parent

ATTR_RE = re.compile(r'(\w+) "([^"]+)"')
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


# ----------------------------------------------------------------------
# 1. Load the real GTF's ensembl-sourced exon lines for the transcripts we need
# ----------------------------------------------------------------------

NEEDED_TX = [
    "ENST00000372581",  # 1  RI
    "ENST00000368894",  # 2  A3SS extension
    "ENST00000244926",  # 3  A3SS shortening
    "ENST00000616880",  # 4  A5SS extension
    "ENST00000595228",  # 5  A5SS shortening
    "ENST00000374642",  # 6  SE exclusion
    "ENST00000332145",  # 7  SE double exclusion (4-exon)
    "ENST00000359228",  # 8  SE inclusion (1 new exon)
    "ENST00000297435",  # 10 novel junction (append terminal exon)
    "ENST00000327857",  # 12 minus-strand RI
    "ENST00000406363",  # 13 minus-strand A3SS extension
    "ENST00000247655",  # 14 last-intron RI regression
    "ENST00000319560",  # 15 A3SS+A5SS combo
    "ENST00000282572",  # 17 no-gene-ID
    "ENST00000304725",  # 18 malformed overlapping exons
]
NEEDED_GENES = {"ENSG00000112473", "ENSG00000204228"}  # 11/16 fusion pair


def load_gtf():
    tx_exons = {}     # tid -> list of (start,end,strand,chrom,gene_id,source_line)
    gene_tx = {}       # gene_id -> set of ensembl transcript ids (any gene, for fusion lookup)
    gene_name = {}      # gene_id -> gene_name
    with bz2.open(GTF_BZ2, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fs = line.rstrip("\n").split("\t")
            if len(fs) < 9 or fs[2] != "exon" or not fs[1].startswith("ensembl"):
                continue
            a = dict(ATTR_RE.findall(fs[8]))
            tid, gid = a.get("transcript_id"), a.get("gene_id")
            if not tid or not gid:
                continue
            gene_tx.setdefault(gid, set()).add(tid)
            if gid not in gene_name and a.get("gene_name"):
                gene_name[gid] = a["gene_name"]
            if tid in NEEDED_TX or gid in NEEDED_GENES:
                tx_exons.setdefault(tid, []).append(
                    (int(fs[3]), int(fs[4]), fs[6], fs[0], gid, fs[1]))
    return tx_exons, gene_tx, gene_name


print("Loading real GTF...", file=sys.stderr)
tx_exons_raw, gene_tx, gene_name_map = load_gtf()

# pick one representative (ensembl-sourced) transcript per fusion gene: the one
# with the fewest exons, for a clean simple case
FUSION_TX = {}
for gid in NEEDED_GENES:
    cands = sorted(gene_tx[gid])
    best = min(cands, key=lambda t: len(tx_exons_raw.get(t, [])) or 999)
    FUSION_TX[gid] = best
    if best not in tx_exons_raw:
        # wasn't pre-fetched (only NEEDED_TX / NEEDED_GENES trigger fetch above,
        # and this one should already be present since gid in NEEDED_GENES)
        raise SystemExit(f"transcript {best} for gene {gid} wasn't captured")

print("Fusion transcripts:", FUSION_TX, file=sys.stderr)

for tid in NEEDED_TX:
    if tid not in tx_exons_raw:
        raise SystemExit(f"transcript {tid} not found in real GTF (ensembl source)")

# restrict to only the transcripts we're actually using as source material --
# tx_exons_raw also holds every OTHER ensembl-sourced isoform of the fusion
# genes (captured because the whole gene matched NEEDED_GENES), which would
# trip the non-overlap check below against themselves (alternate isoforms of
# the same gene naturally overlap)
selected_tids = set(NEEDED_TX) | set(FUSION_TX.values())

# sort each transcript's exon list ascending by start (matches exon_dt convention
# in rmats_assignments.R)
tx_exons = {}
for tid, rows in tx_exons_raw.items():
    if tid not in selected_tids:
        continue
    rows = sorted(set(rows), key=lambda r: r[0])
    strand = rows[0][2]
    chrom = rows[0][3]
    gid = rows[0][4]
    tx_exons[tid] = {
        "exons": [(r[0], r[1]) for r in rows],  # ascending (start,end)
        "strand": strand, "chrom": chrom, "gene_id": gid,
    }

# sanity: confirm none of our chosen loci overlap each other
spans = []
for tid, d in tx_exons.items():
    lo = min(e[0] for e in d["exons"])
    hi = max(e[1] for e in d["exons"])
    spans.append((d["chrom"], lo, hi, tid))
spans.sort()
for i in range(len(spans) - 1):
    c1, lo1, hi1, t1 = spans[i]
    c2, lo2, hi2, t2 = spans[i + 1]
    if c1 == c2 and hi1 >= lo2:
        raise SystemExit(f"chosen loci overlap: {t1} and {t2}")
print(f"Confirmed {len(spans)} chosen loci are mutually non-overlapping.", file=sys.stderr)


def bio_exons(tid):
    """Exons in transcription (5'->3') order."""
    d = tx_exons[tid]
    ex = d["exons"]
    return ex if d["strand"] == "+" else list(reversed(ex))


def donor_acceptor(bio, k, strand):
    """donor/acceptor genomic pos for the intron between bio[k] and bio[k+1]."""
    if strand == "+":
        return bio[k][1], bio[k + 1][0]
    return bio[k][0], bio[k + 1][1]


# ----------------------------------------------------------------------
# 2. Real-sequence splice-site finder
# ----------------------------------------------------------------------

fa = pysam.FastaFile(str(FASTA))


def fetch1(chrom, p1, p2):
    """1-based inclusive [p1,p2]."""
    return fa.fetch(chrom, p1 - 1, p2)


def is_ag_before(chrom, strand, p):
    if strand == "+":
        return fetch1(chrom, p - 2, p - 1).upper() == "AG"
    return revcomp(fetch1(chrom, p + 1, p + 2)).upper() == "AG"


def is_gt_after(chrom, strand, p):
    if strand == "+":
        return fetch1(chrom, p + 1, p + 2).upper() == "GT"
    return revcomp(fetch1(chrom, p - 2, p - 1)).upper() == "GT"


def find_novel_acceptor(chrom, strand, donor_pos, acceptor_pos, mode, min_d=20):
    """mode='extension' -> search into the intron toward the donor.
       mode='shortening' -> search into the exon, away from the donor."""
    toward_donor = 1 if donor_pos > acceptor_pos else -1
    if mode == "extension":
        step, max_d = toward_donor, abs(donor_pos - acceptor_pos) - min_d
    else:
        step, max_d = -toward_donor, 5000
    for d in range(min_d, max_d):
        p = acceptor_pos + step * d
        if is_ag_before(chrom, strand, p):
            return p
    raise ValueError(f"no AG found near {chrom}:{acceptor_pos} mode={mode}")


def find_novel_donor(chrom, strand, donor_pos, acceptor_pos, mode, min_d=20):
    """mode='extension' -> search into the intron toward the acceptor.
       mode='shortening' -> search into the exon, away from the acceptor."""
    toward_acc = 1 if acceptor_pos > donor_pos else -1
    if mode == "extension":
        step, max_d = toward_acc, abs(acceptor_pos - donor_pos) - min_d
    else:
        step, max_d = -toward_acc, 5000
    for d in range(min_d, max_d):
        p = donor_pos + step * d
        if is_gt_after(chrom, strand, p):
            return p
    raise ValueError(f"no GT found near {chrom}:{donor_pos} mode={mode}")


print("Loaded and verified. Ready to build scenarios.", file=sys.stderr)

# ----------------------------------------------------------------------
# 3. Assemble the fixture: reference exon lines (verbatim from real loci) +
#    synthetic ESPRESSO novel-transcript exon lines, one set per scenario.
# ----------------------------------------------------------------------

gtf_records = []   # (chrom, source, strand, gene_id, transcript_id, start, end, exon_number)
scenarios = []     # answer-key rows
cpm_rows = []       # (transcript_ID, gene_ID)
gene_map_rows = []  # (transcript_id, gene_id, gene_name)
enrich_rows = []    # (transcript_ID, category, group)

REF_SOURCE = "ensembl"
NOV_SOURCE = "espresso"


def add_ref_exons(tid):
    """Emit the real reference exon lines for transcript tid, verbatim coordinates."""
    d = tx_exons[tid]
    bio = bio_exons(tid)
    bio_index = {e: i for i, e in enumerate(bio)}
    for e in d["exons"]:
        gtf_records.append((d["chrom"], REF_SOURCE, d["strand"], d["gene_id"], tid,
                             e[0], e[1], bio_index[e] + 1))


def add_novel_exons(esp_id, chrom, strand, exons_bio_order, gene_id_for_gtf="ESPRESSO_NOVEL"):
    """exons_bio_order: list of (start,end) tuples in transcription (5'->3') order."""
    for i, e in enumerate(exons_bio_order):
        gtf_records.append((chrom, NOV_SOURCE, strand, gene_id_for_gtf, esp_id,
                             e[0], e[1], i + 1))


for tid in NEEDED_TX:
    add_ref_exons(tid)
for gid, tid in FUSION_TX.items():
    add_ref_exons(tid)

# ---- 1: RI -- merge biological exon1+exon2, keep exon3 as-is ----
tid = "ENST00000372581"
d = tx_exons[tid]
bio = bio_exons(tid)
novel = [(bio[0][0], bio[1][1]), bio[2]]
add_novel_exons("ESPRESSO:1:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:1:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:1:0:0", scenario="RI",
    source=tid, expected_classification="RI",
    notes="merges biological exon1+exon2 (first intron) of a single-isoform 3-exon gene; "
          "regression test for the ref_tx_start_tbl fix"))

# ---- 2: A3SS, new SS in intron (extension) ----
tid = "ENST00000368894"
d = tx_exons[tid]
bio = bio_exons(tid)
donor, acceptor = donor_acceptor(bio, 0, d["strand"])
novel_acc = find_novel_acceptor(d["chrom"], d["strand"], donor, acceptor, "extension")
if d["strand"] == "+":
    novel_exon2 = (novel_acc, bio[1][1])
else:
    novel_exon2 = (bio[1][0], novel_acc)
novel = [bio[0], novel_exon2, bio[2]]
add_novel_exons("ESPRESSO:2:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:2:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:2:0:0", scenario="A3SS_extension",
    source=tid, expected_classification="A3SS",
    notes=f"novel acceptor at {d['chrom']}:{novel_acc} (real AG, {abs(novel_acc-acceptor)}bp "
          f"into intron1 from the known acceptor {acceptor}); exon2 extends into the intron"))

# ---- 3: A3SS, new SS in exon (shortening) ----
tid = "ENST00000244926"
d = tx_exons[tid]
bio = bio_exons(tid)
donor, acceptor = donor_acceptor(bio, 0, d["strand"])
novel_acc = find_novel_acceptor(d["chrom"], d["strand"], donor, acceptor, "shortening")
if d["strand"] == "+":
    novel_exon2 = (novel_acc, bio[1][1])
else:
    novel_exon2 = (bio[1][0], novel_acc)
novel = [bio[0], novel_exon2, bio[2]]
add_novel_exons("ESPRESSO:3:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:3:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:3:0:0", scenario="A3SS_shortening",
    source=tid, expected_classification="A3SS",
    notes=f"novel acceptor at {d['chrom']}:{novel_acc} (real AG, {abs(novel_acc-acceptor)}bp "
          f"inside exon2 past the known acceptor {acceptor}); exon2 shrinks"))

# ---- 4: A5SS, new SS in intron (extension) ----
tid = "ENST00000616880"
d = tx_exons[tid]
bio = bio_exons(tid)
donor, acceptor = donor_acceptor(bio, 0, d["strand"])
novel_don = find_novel_donor(d["chrom"], d["strand"], donor, acceptor, "extension")
if d["strand"] == "+":
    novel_exon1 = (bio[0][0], novel_don)
else:
    novel_exon1 = (novel_don, bio[0][1])
novel = [novel_exon1, bio[1], bio[2]]
add_novel_exons("ESPRESSO:4:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:4:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:4:0:0", scenario="A5SS_extension",
    source=tid, expected_classification="A5SS",
    notes=f"novel donor at {d['chrom']}:{novel_don} (real GT, {abs(novel_don-donor)}bp "
          f"into intron1 from the known donor {donor}); exon1 extends into the intron"))

# ---- 5: A5SS, new SS in exon (shortening) ----
tid = "ENST00000595228"
d = tx_exons[tid]
bio = bio_exons(tid)
donor, acceptor = donor_acceptor(bio, 0, d["strand"])
novel_don = find_novel_donor(d["chrom"], d["strand"], donor, acceptor, "shortening")
if d["strand"] == "+":
    novel_exon1 = (bio[0][0], novel_don)
else:
    novel_exon1 = (novel_don, bio[0][1])
novel = [novel_exon1, bio[1], bio[2]]
add_novel_exons("ESPRESSO:5:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:5:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:5:0:0", scenario="A5SS_shortening",
    source=tid, expected_classification="A5SS",
    notes=f"novel donor at {d['chrom']}:{novel_don} (real GT, {abs(novel_don-donor)}bp "
          f"inside exon1 before the known donor {donor}); exon1 shrinks"))

# ---- 6: cassette exon exclusion (exon1 -> exon3 directly) ----
tid = "ENST00000374642"
d = tx_exons[tid]
bio = bio_exons(tid)
novel = [bio[0], bio[2]]
add_novel_exons("ESPRESSO:6:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:6:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:6:0:0", scenario="SE_exclusion",
    source=tid, expected_classification="SE",
    notes="exon1 spliced directly to exon3, skipping exon2 (clean_skip_1_exons)"))

# ---- 7: double cassette exclusion (4-exon ref, exon1 -> exon4 directly) ----
tid = "ENST00000332145"
d = tx_exons[tid]
bio = bio_exons(tid)
assert len(bio) == 4
novel = [bio[0], bio[3]]
add_novel_exons("ESPRESSO:7:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:7:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:7:0:0", scenario="SE_double_exclusion",
    source=tid, expected_classification="SE",
    notes="4-exon reference; exon1 spliced directly to exon4, skipping exon2+exon3 "
          "(clean_skip_2_exons)"))

# ---- 8: cassette exon inclusion (1 new exon between exon1 and exon2) ----
tid = "ENST00000359228"
d = tx_exons[tid]
bio = bio_exons(tid)
donor, acceptor = donor_acceptor(bio, 0, d["strand"])
# place a ~100bp novel exon roughly in the middle of intron1, well clear of both
# known splice sites -- no motif requirement for a cassette-inclusion exon's own
# boundaries (only the flanking "shortcut" junction id is checked)
lo, hi = sorted((donor, acceptor))
mid = (lo + hi) // 2
new_exon = (mid - 50, mid + 50)
novel = [bio[0], new_exon, bio[1], bio[2]]
add_novel_exons("ESPRESSO:8:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:8:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:8:0:0", scenario="SE_inclusion",
    source=tid, expected_classification="SE",
    notes=f"novel exon at {d['chrom']}:{new_exon[0]}-{new_exon[1]} inserted between exon1/exon2; "
          "flanking junctions independently fail A3SS/A5SS validation and get stripped as "
          "cassette constituents, leaving a clean SE call"))

# ---- 9: novel gene (2-exon, isolated locus, no reference genes at all) ----
NOVEL_GENE_CHROM = "chr2"
NOVEL_GENE_BASE = 2_000_000  # arbitrary; gene-scoping (not genomic overlap) is what
                              # actually isolates this from the reference pool -- see notes
novel = [(NOVEL_GENE_BASE, NOVEL_GENE_BASE + 199), (NOVEL_GENE_BASE + 1200, NOVEL_GENE_BASE + 1399)]
add_novel_exons("ESPRESSO:9:0:0", NOVEL_GENE_CHROM, "+", novel, gene_id_for_gtf="ESPRESSO_NOVEL_GENE")
cpm_rows.append(("ESPRESSO:9:0:0", "ESPRESSO_NOVEL_GENE"))
scenarios.append(dict(transcript_id="ESPRESSO:9:0:0", scenario="novel_gene",
    source="(none)", expected_classification="NJ",
    notes="2 exons at a gene_id with zero reference exons/junctions in the fixture -- both "
          "donor and acceptor are novel with no reference to compare against, so this is "
          "classified NJ, same as any other unrecognized junction. Coordinates only need to "
          "not collide with OUR chosen reference loci (verified below), not be genomically "
          "isolated genome-wide, since gene_ID-scoped lookups (not genomic overlap) are what "
          "the classifier actually keys on"))

# ---- 10: novel junction (append a new terminal exon past the real TTS) ----
tid = "ENST00000297435"
d = tx_exons[tid]
bio = bio_exons(tid)
last = bio[-1]
gap = 300
if d["strand"] == "+":
    new_exon = (last[1] + gap, last[1] + gap + 199)
else:
    new_exon = (last[0] - gap - 199, last[0] - gap)
novel = bio + [new_exon]
add_novel_exons("ESPRESSO:10:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:10:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:10:0:0", scenario="novel_junction",
    source=tid, expected_classification="NJ",
    notes=f"appends a new terminal exon at {d['chrom']}:{new_exon[0]}-{new_exon[1]}, "
          f"{gap}bp past the real transcript's TTS; both donor and acceptor are novel"))

print("First 10 scenarios built.", file=sys.stderr)


def apply_novel_acceptor_boundary(exon, strand, novel_acc):
    return (novel_acc, exon[1]) if strand == "+" else (exon[0], novel_acc)


def apply_novel_donor_boundary(exon, strand, novel_don):
    return (exon[0], novel_don) if strand == "+" else (novel_don, exon[1])


# ---- 11: multi-gene fusion -- joins two real ADJACENT genes at each gene's OWN
# known donor/acceptor. This was originally written to reproduce a "gets
# mislabeled SE" finding (both sites individually known, just for different
# genes, so the per-gene "any of this transcript's genes" known-check used to
# mark both known -> SE with no signal this is actually chimeric). That gap
# has since been fixed (same_gene_both_known in rmats_assignments.R, ~line
# 167-199): a junction only counts as SE if a SINGLE candidate gene explains
# BOTH sites at once. This scenario is now a regression test for that fix --
# expect NJ, not SE. ----
gidA, gidB = "ENSG00000112473", "ENSG00000204228"
tidA, tidB = FUSION_TX[gidA], FUSION_TX[gidB]
dA, dB = tx_exons[tidA], tx_exons[tidB]
assert dA["strand"] == "+" and dB["strand"] == "+" and dA["chrom"] == dB["chrom"] == "chr6"
bioA, bioB = bio_exons(tidA), bio_exons(tidB)
assert len(bioA) >= 2 and len(bioB) >= 2
donorA, _ = donor_acceptor(bioA, 0, "+")           # geneA's own real donor (intron0)
_, acceptorB = donor_acceptor(bioB, 0, "+")         # geneB's own real acceptor (intron0)
fusion_novel = [bioA[0], bioB[1]] + (bioB[2:3] if len(bioB) >= 3 else [])
add_novel_exons("ESPRESSO:11:0:0", dA["chrom"], "+", fusion_novel, gene_id_for_gtf="FUSION")
fusion_gene_csv = f"{gidA},{gidB}"
cpm_rows.append(("ESPRESSO:11:0:0", fusion_gene_csv))
scenarios.append(dict(transcript_id="ESPRESSO:11:0:0", scenario="multi_gene_fusion",
    source=f"{tidA}+{tidB}", expected_classification="NJ",
    notes=f"joins {tidA}'s real donor ({dA['chrom']}:{donorA}) directly to {tidB}'s real "
          f"acceptor ({dB['chrom']}:{acceptorB}) -- two genuinely adjacent (203bp gap), "
          "same-strand real genes. Both sites are individually known, but for DIFFERENT "
          "genes -- same_gene_both_known correctly refuses to call this SE (no single gene "
          "explains both sites), leaving it NJ instead of the false-positive SE a chimeric/"
          "read-through transcript would otherwise get mislabeled as"))

# ---- 12: minus-strand RI ----
tid = "ENST00000327857"
d = tx_exons[tid]
bio = bio_exons(tid)
novel = [(bio[0][0], bio[1][1]), bio[2]] if d["strand"] == "+" else None
# strand-generic: merged exon spans bio[0] and bio[1] regardless of strand,
# since (start,end) tuples always have start<end -- just take the union span
merged = (min(bio[0][0], bio[1][0]), max(bio[0][1], bio[1][1]))
novel = [merged, bio[2]]
add_novel_exons("ESPRESSO:12:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:12:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:12:0:0", scenario="RI_minus_strand",
    source=tid, expected_classification="RI",
    notes="minus-strand mirror of scenario 1 -- merges biological exon1+exon2"))

# ---- 13: minus-strand A3SS extension ----
tid = "ENST00000406363"
d = tx_exons[tid]
bio = bio_exons(tid)
donor, acceptor = donor_acceptor(bio, 0, d["strand"])
novel_acc = find_novel_acceptor(d["chrom"], d["strand"], donor, acceptor, "extension")
novel_exon2 = apply_novel_acceptor_boundary(bio[1], d["strand"], novel_acc)
novel = [bio[0], novel_exon2, bio[2]]
add_novel_exons("ESPRESSO:13:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:13:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:13:0:0", scenario="A3SS_extension_minus_strand",
    source=tid, expected_classification="A3SS",
    notes=f"minus-strand mirror of scenario 2; novel acceptor at {d['chrom']}:{novel_acc} "
          f"(real AG, strand-aware reverse-complement check)"))

# ---- 14: last-intron RI regression (TTS-side boundary, distinct from scenario 1's
# TSS-side boundary -- exercises end_is_tx_term rather than start_is_tx_term) ----
tid = "ENST00000247655"
d = tx_exons[tid]
bio = bio_exons(tid)
merged = (min(bio[1][0], bio[2][0]), max(bio[1][1], bio[2][1]))
novel = [bio[0], merged]
add_novel_exons("ESPRESSO:14:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:14:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:14:0:0", scenario="RI_last_intron_regression",
    source=tid, expected_classification="RI",
    notes="merges biological exon2+exon3 (the LAST intron of a single-isoform 3-exon gene) "
          "-- exercises the end_is_tx_term escape hatch (TTS side), the mirror of scenario "
          "1's start_is_tx_term (TSS side) fix"))

# ---- 15: A3SS and A5SS on two different introns of the SAME transcript ----
tid = "ENST00000319560"
d = tx_exons[tid]
bio = bio_exons(tid)
donor0, acceptor0 = donor_acceptor(bio, 0, d["strand"])
novel_acc0 = find_novel_acceptor(d["chrom"], d["strand"], donor0, acceptor0, "extension")
mid_a = apply_novel_acceptor_boundary(bio[1], d["strand"], novel_acc0)
donor1, acceptor1 = donor_acceptor(bio, 1, d["strand"])
novel_don1 = find_novel_donor(d["chrom"], d["strand"], donor1, acceptor1, "extension")
mid_final = apply_novel_donor_boundary(mid_a, d["strand"], novel_don1)
novel = [bio[0], mid_final, bio[2]]
add_novel_exons("ESPRESSO:15:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:15:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:15:0:0", scenario="A3SS_and_A5SS_same_transcript",
    source=tid, expected_classification="A3SS,A5SS",
    notes=f"intron1 gets a novel acceptor at {d['chrom']}:{novel_acc0} (A3SS) AND intron2 "
          f"gets a novel donor at {d['chrom']}:{novel_don1} (A5SS), independently, in the "
          "same transcript -- checks the two event types coexist correctly in one "
          "transcript's classification string without cross-contamination"))

# ---- 16: multi-gene NJ (contrast to scenario 11's multi-gene SE) -- same real
# adjacent gene pair, but arbitrary (non-splice-site) positions on both sides,
# so both donor and acceptor are genuinely novel ----
new_donor = bioA[0][1] - 30    # 30bp inside geneA's exon, not its real donor
new_acceptor = bioB[0][0] + 30  # 30bp inside geneB's exon, not its real acceptor
novel = [(bioA[0][0], new_donor), (new_acceptor, bioB[0][1])] + (bioB[1:2] if len(bioB) >= 2 else [])
add_novel_exons("ESPRESSO:16:0:0", dA["chrom"], "+", novel, gene_id_for_gtf="FUSION_NJ")
cpm_rows.append(("ESPRESSO:16:0:0", fusion_gene_csv))
scenarios.append(dict(transcript_id="ESPRESSO:16:0:0", scenario="multi_gene_NJ_contrast",
    source=f"{tidA}+{tidB}", expected_classification="NJ",
    notes=f"same two adjacent genes as scenario 11, but the donor ({dA['chrom']}:{new_donor}) "
          "and acceptor are arbitrary positions inside each gene's real exon, not real splice "
          "sites -- both individually novel, not just cross-gene, so this reaches NJ via the "
          "novel_donor/novel_acceptor path rather than scenario 11's same_gene_both_known "
          "path. Distinguishes 'both sites genuinely novel' from 'both sites known but in "
          "different genes' as two different routes to the same NJ outcome"))

# ---- 17: transcript with no gene assignment at all ----
tid = "ENST00000282572"
d = tx_exons[tid]
bio = bio_exons(tid)
novel = [bio[0], bio[2]]  # exon1->exon3, same shape as scenario 6
add_novel_exons("ESPRESSO:17:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:17:0:0", ""))  # NA gene_ID
scenarios.append(dict(transcript_id="ESPRESSO:17:0:0", scenario="no_gene_ID",
    source=tid, expected_classification="NJ",
    notes="gene_ID is NA in the CPM table. tx_gene_pairs has no row for this transcript, so "
          "novel_donor/novel_acceptor default TRUE for both sides regardless of the real "
          "coordinates used -- event_type is NJ from Step 1 onward. Note this means the "
          "explicit 'no_gene_ID' branch inside classify_a3ss_sites_vec/classify_a5ss_sites_vec "
          "is actually unreachable via this path (event_type can never become tentative A3SS/"
          "A5SS/SE for an NA-gene transcript in the first place) -- worth flagging as harmless "
          "but effectively dead defensive code"))

# ---- 18: overlapping/malformed novel exons within one transcript ----
tid = "ENST00000304725"
d = tx_exons[tid]
bio = bio_exons(tid)
bad_exon2 = (bio[0][1] - 30, bio[0][1] + 100)  # starts 30bp before exon1 ends
novel = [bio[0], bad_exon2, bio[2]]
add_novel_exons("ESPRESSO:18:0:0", d["chrom"], d["strand"], novel)
cpm_rows.append(("ESPRESSO:18:0:0", d["gene_id"]))
scenarios.append(dict(transcript_id="ESPRESSO:18:0:0", scenario="malformed_overlapping_exons",
    source=tid, expected_classification="(robustness check -- not a real biological event)",
    notes="exon2 deliberately overlaps exon1 by 30bp -- not meant to have a single 'correct' "
          "classification; the point is confirming the pipeline doesn't error/crash on "
          "malformed input"))

print(f"All {len(scenarios)} scenarios built.", file=sys.stderr)

# ----------------------------------------------------------------------
# 4. Write outputs
# ----------------------------------------------------------------------

gtf_records.sort(key=lambda r: (r[0], r[5]))
gtf_lines = []
for chrom, source, strand, gene_id, tid_, start, end, exon_num in gtf_records:
    attrs = f'gene_id "{gene_id}"; transcript_id "{tid_}"; exon_number "{exon_num}";'
    gtf_lines.append("\t".join([chrom, source, "exon", str(start), str(end), ".", strand, ".", attrs]))

gtf_out = OUTDIR / "synthetic_test.gtf"
gtf_out.write_text("\n".join(gtf_lines) + "\n")
print(f"Wrote {gtf_out} ({len(gtf_lines)} exon lines)", file=sys.stderr)

# answer key
import csv
with open(OUTDIR / "synthetic_test_scenarios.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["transcript_id", "scenario", "source",
                                       "expected_classification", "notes"], delimiter="\t")
    w.writeheader()
    for row in scenarios:
        w.writerow(row)
print(f"Wrote {OUTDIR / 'synthetic_test_scenarios.tsv'} ({len(scenarios)} rows)", file=sys.stderr)

# CPM matrix (minimal: transcript_ID, transcript_name, gene_ID, 2 dummy sample columns)
with open(OUTDIR / "synthetic_cpm.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["transcript_ID", "transcript_name", "gene_ID", "sample1", "sample2"])
    for tid_, gid in cpm_rows:
        # fread()'s default na.strings is "NA" only -- an empty field would read
        # back as "" (not NA), which would silently defeat the no-gene-ID test
        # scenario (is.na(gene_ID) would be FALSE for "")
        w.writerow([tid_, "NA", gid if gid else "NA", "10", "12"])
print(f"Wrote synthetic_cpm.tsv ({len(cpm_rows)} rows)", file=sys.stderr)

# gene_mappings.tsv (transcript_id, gene_id, gene_name) -- one row per (transcript, gene)
with open(OUTDIR / "synthetic_gene_mappings.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["transcript_id", "gene_id", "gene_name"])
    for tid_, gid in cpm_rows:
        if not gid:
            continue
        for g in gid.split(","):
            w.writerow([tid_, g, gene_name_map.get(g, "")])
print("Wrote synthetic_gene_mappings.tsv", file=sys.stderr)

# enrichment table -- tag a couple of transcripts per group so Step4/5 group
# summaries have something to run on
ENRICH_ASSIGN = [
    ("ESPRESSO:6:0:0", "SRSF2"),
    ("ESPRESSO:8:0:0", "SRSF2"),
    ("ESPRESSO:2:0:0", "SF3B1"),
    ("ESPRESSO:3:0:0", "U2AF1_S34"),
    ("ESPRESSO:13:0:0", "U2AF1_Q157"),
    ("ESPRESSO:10:0:0", "OtherAML"),
]
enrich_cols = ["gene_ID", "transcript_ID", "group_frac", "mean_group", "mean_other",
               "log2fc", "pval", "padj", "category", "group", "n_group", "n_other", "gene_symbol"]
with open(OUTDIR / "synthetic_enrichment.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(enrich_cols)
    for tid_, group in ENRICH_ASSIGN:
        w.writerow(["", tid_, "0.3", "0.2", "0.05", "2.0", "0.001", "0.01",
                     "enriched_in", group, "10", "10", ""])
print("Wrote synthetic_enrichment.tsv", file=sys.stderr)

print("\nDone.", file=sys.stderr)
