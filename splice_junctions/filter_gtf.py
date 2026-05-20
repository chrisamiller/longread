#!/usr/bin/env python3
"""
filter_gtf.py  --  Single-pass GTF filter
Produces two output files from one scan of a large GTF:
  1. enriched_transcripts.gtf  -- lines whose transcript_id is in the supplied ID list
  2. ensembl_exons.gtf          -- Ensembl exon lines (source starts with "ensembl",
                                   feature == "exon")

Usage:
  python3 filter_gtf.py <gtf_file> <tx_ids_file> <out_enriched> <out_ens_exons>

Arguments:
  gtf_file      Path to the full GTF (may be compressed: .gz or .bz2)
  tx_ids_file   One transcript ID per line (plain text)
  out_enriched  Output path for enriched-transcript GTF lines
  out_ens_exons Output path for Ensembl exon GTF lines
"""

import sys
import re
import gzip
import bz2
import time

def open_maybe_gz(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    if path.endswith(".bz2"):
        return bz2.open(path, "rt")
    return open(path, "r")

def extract_tx_id(attrs):
    """Return the transcript_id value from a GTF attribute string, or None."""
    m = re.search(r'transcript_id "([^"]+)"', attrs)
    return m.group(1) if m else None

def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)

    gtf_file, tx_ids_file, out_enriched, out_ens_exons = sys.argv[1:]

    # Load transcript IDs into a hash set
    with open(tx_ids_file) as f:
        tx_set = set(line.strip() for line in f if line.strip())
    print(f"Loaded {len(tx_set)} transcript IDs", flush=True)

    n_total = n_enriched = n_ens_exon = 0
    t0 = time.time()

    with open_maybe_gz(gtf_file) as gtf, \
         open(out_enriched, "w") as fe, \
         open(out_ens_exons, "w") as fens:

        for line in gtf:
            if line.startswith("#"):
                continue

            n_total += 1
            if n_total % 1_000_000 == 0:
                elapsed = time.time() - t0
                print(f"  {n_total:,} lines processed ({elapsed:.0f}s) ...", flush=True)

            fields = line.split("\t", 8)
            if len(fields) < 9:
                continue

            source  = fields[1]
            feature = fields[2]
            attrs   = fields[8]

            # Filter 1: enriched transcript lines
            tx_id = extract_tx_id(attrs)
            if tx_id and tx_id in tx_set:
                fe.write(line)
                n_enriched += 1

            # Filter 2: Ensembl exon lines (source starts with "ensembl")
            if source.startswith("ensembl") and feature == "exon":
                fens.write(line)
                n_ens_exon += 1

    elapsed = time.time() - t0
    print(f"Done in {elapsed:.0f}s", flush=True)
    print(f"  Total lines scanned : {n_total:,}")
    print(f"  Enriched GTF lines  : {n_enriched:,}  -> {out_enriched}")
    print(f"  Ensembl exon lines  : {n_ens_exon:,}  -> {out_ens_exons}")

if __name__ == "__main__":
    main()
