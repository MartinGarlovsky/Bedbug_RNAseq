#!/bin/bash

set -e

echo "Step 1: Extract longest isoforms for each species"
python extract_longest_isoforms.py cl_cds_clean_headers.fasta cl_longest_isoforms.fasta
python extract_longest_isoforms.py ch_cds.fasta ch_longest_isoforms.fasta

echo "Step 2: Create BLAST databases"
makeblastdb -in cl_longest_isoforms.fasta -dbtype nucl -out cl_db
makeblastdb -in ch_longest_isoforms.fasta -dbtype nucl -out ch_db

echo "Step 3: Run reciprocal BLAST"
blastn -query cl_longest_isoforms.fasta -db ch_db -out cl_vs_ch.blast -outfmt 6 -evalue 1e-5 -num_threads 4
blastn -query ch_longest_isoforms.fasta -db cl_db -out ch_vs_cl.blast -outfmt 6 -evalue 1e-5 -num_threads 4

echo "Step 4: Find reciprocal best hits"
python find_rbh.py cl_vs_ch.blast ch_vs_cl.blast rbh_pairs.txt

echo "Step 5: Run dN/dS pipeline (multi-model with LRTs and plots)"
python run_dn_ds_pipeline.py

echo "Done! Results saved to dnds_results.csv and dnds_histogram.png"
