Code to recreate key analyses from **Miller, et al. Long read sequencing uncovers novel isoforms and spliceosome-mutant-enriched transcripts in AML and MDS (2026).**

1) clone this repository

```
git clone git@github.com:chrisamiller/longread.git
```

2) download the reference fasta and index to the top-level directory

```
cd longread
wget https://storage.googleapis.com/leylab_public/b38.fa.gz
wget https://storage.googleapis.com/leylab_public/b38.fa.gz.fai
```

3) Run the R scripts in each directory. tx_enrichment has to be run before splice_junctions


| Folder/File |  Description |
| -------- | ------- |
| assembly\_plus\_ensembl95.gtf | expanded transcriptome GTF|
| sqanti_filtered.tsv | SQANTI3 annotation of assembled transcripts |
| expression\_matrix\_cpm.tsv | transcript expression in CPM |
| expression\_matrix\_tpm.tsv | transcript expression in TPM |
| groups.txt | mapping between population/tumor subsets and sample ids |
| b38.fa | reference fasta |
| b38.fa.fai | reference fasta index |
| assembly/ | Pipeline used for transcript assembly|
| nmd | nonsense-mediated-decay analyses |
| peptide_search | parameters for running FragPipe to search for novel peptides|
| splice_junctions | characterizing the splice junctions of novel transcripts identified in tx_enrichment |
| tx_enrichment | identifying transcripts enriched in populations/tumor subsets |

