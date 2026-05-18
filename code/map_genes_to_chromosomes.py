import subprocess
import sys
from pathlib import Path

# --- Paths to your files ---
gtf_file = "genomic_fixed.gtf"
scaffold_fasta = "/Users/martingarlovsky/Dropbox/TUDAZ/Cimex/ncbi_cimex_lectularius_genomic/GCF_000648675.2/GCF_000648675.2_Clec_2.1_genomic.fna"
chromosome_fasta = "/Users/martingarlovsky/Dropbox/TUDAZ/Cimex/Miles_etal_2025_C_lectularius_longread/ncbi_dataset/data/GCA_049903775.1/GCA_049903775.1_ASM4990377v1_genomic.fna"

# Output files
genes_fasta = "genes.fa"
blast_db_name = "chrom_db"
blast_out = "blast_results.tsv"
top_hits_out = "top_hits.tsv"  # New output file for top hits


def run_command(cmd, desc):
    print(f"[Running] {desc}...")
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as e:
        print(f"[Error] {desc} failed:\n  {e}")
        sys.exit(1)
    print(f"[Done] {desc}\n")


def extract_genes(gtf, scaffold_fa, out_fa):
    cmd = ["gffread", gtf, "-g", scaffold_fa, "-w", out_fa]
    run_command(cmd, "Extract gene sequences with gffread")


def make_blast_db(fasta, dbname):
    cmd = ["makeblastdb", "-in", fasta, "-dbtype", "nucl", "-out", dbname]
    run_command(cmd, "Make BLAST database from chromosome fasta")


def run_blast(query_fa, dbname, out_tsv):
    cmd = [
        "blastn",
        "-query", query_fa,
        "-db", dbname,
        "-out", out_tsv,
        "-outfmt", "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore"
    ]
    run_command(cmd, "Run BLAST of genes against chromosome database")


def parse_blast_results(blast_tsv, out_file):
    print("[Parsing] BLAST results to find best hits per gene...\n")
    best_hits = {}

    with open(blast_tsv) as f:
        for line in f:
            qseqid, sseqid, pident, length, qstart, qend, sstart, send, evalue, bitscore = line.strip().split("\t")
            bitscore = float(bitscore)
            sstart, send = int(sstart), int(send)

            if qseqid not in best_hits or bitscore > best_hits[qseqid][4]:
                best_hits[qseqid] = (sseqid, sstart, send, evalue, bitscore)

    with open(out_file, "w") as out:
        out.write("GeneID\tChromosome\tStart\tEnd\tEvalue\tBitscore\n")
        for gene, (chrom, start, end, evalue, score) in best_hits.items():
            out.write(f"{gene}\t{chrom}\t{start}\t{end}\t{evalue}\t{score:.1f}\n")

    print(f"[✓] Top hits saved to: {out_file}")


def main():
    for path in [gtf_file, scaffold_fasta, chromosome_fasta]:
        if not Path(path).is_file():
            print(f"[Error] File not found: {path}")
            sys.exit(1)

    extract_genes(gtf_file, scaffold_fasta, genes_fasta)
    make_blast_db(chromosome_fasta, blast_db_name)
    run_blast(genes_fasta, blast_db_name, blast_out)
    parse_blast_results(blast_out, top_hits_out)


if __name__ == "__main__":
    main()
