import os
import subprocess
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import csv
import math
import matplotlib.pyplot as plt

def translate_record(record):
    return SeqRecord(record.seq.translate(to_stop=True), id=record.id, description="")

def align_protein(prot_seqs, out_file):
    temp_file = out_file.replace(".fa", "_prot.fa")
    SeqIO.write(prot_seqs, temp_file, "fasta")
    subprocess.run(f"mafft --auto {temp_file} > {out_file}", shell=True)

def run_pal2nal(prot_aln, cds_seqs, out_paml):
    cds_file = prot_aln.replace("_prot_aln.fa", "_cds.fa")
    SeqIO.write(cds_seqs, cds_file, "fasta")
    cmd = f"pal2nal.pl {prot_aln} {cds_file} -output paml > {out_paml}"
    subprocess.run(cmd, shell=True)

def run_codeml(paml_file, output_file, model=0, nssites=0):
    ctl_content = f"""
      seqfile = {paml_file}
      outfile = {output_file}
      noisy = 0
      verbose = 0
      runmode = -2
      seqtype = 1
      CodonFreq = 2
      model = 0
      NSsites = 0
      fix_omega = 0
      omega = 1
      cleandata = 1
    """
    with open("codeml.ctl", "w") as f:
        f.write(ctl_content)
    subprocess.run("codeml", shell=True)

def extract_omega(file_path):
    with open(file_path) as f:
        for line in f:
            if "omega (dN/dS)" in line or "dN/dS" in line:
                parts = line.strip().split()
                for part in parts:
                    try:
                        val = float(part)
                        return val
                    except ValueError:
                        continue
    return None

def extract_lnl(file_path):
    with open(file_path) as f:
        for line in f:
            if "lnL" in line and "np:" in line:
                try:
                    return float(line.split(":")[1].split()[0])
                except:
                    continue
    return None

def likelihood_ratio_test(lnl1, lnl2, df=1):
    if lnl1 is None or lnl2 is None:
        return None
    stat = 2 * (lnl2 - lnl1)
    try:
        from scipy.stats import chi2
        return chi2.sf(stat, df)
    except:
        return math.exp(-0.5 * stat)  # fallback

cl_records = SeqIO.to_dict(SeqIO.parse("cl_longest_isoforms.fasta", "fasta"))
ch_records = SeqIO.to_dict(SeqIO.parse("ch_longest_isoforms.fasta", "fasta"))

os.makedirs("orthologs", exist_ok=True)

results = []
with open("rbh_pairs.txt") as f:
    for line in f:
        cl_id, ch_id = line.strip().split()
        if cl_id not in cl_records or ch_id not in ch_records:
            continue
        cl_rec = cl_records[cl_id]
        ch_rec = ch_records[ch_id]
        gene_name = cl_id.replace(">", "").replace("|", "_")
        prot_aln_file = f"orthologs/{gene_name}_prot_aln.fa"
        paml_file = f"orthologs/{gene_name}.paml"

        align_protein([translate_record(cl_rec), translate_record(ch_rec)], prot_aln_file)
        run_pal2nal(prot_aln_file, [cl_rec, ch_rec], paml_file)

        omega_vals = {}
        lnl_vals = {}

        for model, nssites in [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2)]:
            tag = f"model{model}_nssites{nssites}"
            codeml_out = f"orthologs/{gene_name}.{tag}.out"
            run_codeml(paml_file, codeml_out, model=model, nssites=nssites)
            omega = extract_omega(codeml_out)
            lnl = extract_lnl(codeml_out)
            omega_vals[tag] = omega
            lnl_vals[tag] = lnl
            results.append((gene_name, tag, omega))

        # LRT comparisons
        pval = likelihood_ratio_test(lnl_vals.get("model1_nssites0"), lnl_vals.get("model2_nssites0"))
        results.append((gene_name, "LRT_M1_vs_M2", pval))

# Save CSV summary
with open("dnds_results.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["Gene", "Model_Tag", "Value"])
    writer.writerows(results)

# Optional plotting
omegas = [v[2] for v in results if isinstance(v[2], float) and v[1].startswith("model")]
plt.hist(omegas, bins=50, color='steelblue')
plt.title("Distribution of dN/dS values")
plt.xlabel("dN/dS (omega)")
plt.ylabel("Number of genes")
plt.tight_layout()
plt.savefig("dnds_histogram.png")
