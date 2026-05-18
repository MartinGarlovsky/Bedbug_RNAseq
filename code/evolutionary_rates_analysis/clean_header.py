from Bio import SeqIO

input_file = "cds_from_genomic.fna"
output_file = "cl_cds_clean_headers.fasta"

def extract_gene_id(header):
    if "[gene=" in header:
        start = header.find("[gene=") + len("[gene=")
        end = header.find("]", start)
        return header[start:end]
    return header.split()[0]  # fallback

with open(output_file, "w") as out_f:
    for record in SeqIO.parse(input_file, "fasta"):
        gene_id = extract_gene_id(record.description)
        record.id = gene_id
        record.description = ""
        SeqIO.write(record, out_f, "fasta")
