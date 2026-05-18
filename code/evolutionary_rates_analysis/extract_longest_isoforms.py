#!/usr/bin/env python3

import sys
from Bio import SeqIO
from collections import defaultdict

def get_gene_id(header):
    # Attempt to extract gene ID from various formats
    if "gene=" in header:
        for part in header.split():
            if part.startswith("gene="):
                return part.split("gene=")[-1].strip("[]")
    elif "|" in header:
        return header.split("|")[-1]
    else:
        return header.split()[0]

def extract_longest_isoforms(input_fasta, output_fasta):
    gene_to_seqs = defaultdict(list)
    for record in SeqIO.parse(input_fasta, "fasta"):
        gene_id = get_gene_id(record.description)
        gene_to_seqs[gene_id].append(record)

    longest_records = []
    for gene_id, records in gene_to_seqs.items():
        longest = max(records, key=lambda r: len(r.seq))
        longest_records.append(longest)

    SeqIO.write(longest_records, output_fasta, "fasta")
    print(f"Wrote {len(longest_records)} longest isoforms to {output_fasta}")

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python extract_longest_isoforms.py input.fasta output.fasta")
        sys.exit(1)

    input_fasta = sys.argv[1]
    output_fasta = sys.argv[2]
    extract_longest_isoforms(input_fasta, output_fasta)
