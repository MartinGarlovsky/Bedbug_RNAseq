import os
import re
import csv

def parse_full_codeml_outputs(input_dir, output_csv):
    """
    Parses model0 codeml output files to extract:
    GeneID, t, S, N, dN/dS, dN, dS
    """
    # Pattern to match the line with the relevant stats
    pattern = re.compile(
        r"t=\s*([\d.]+)\s+S=\s*([\d.]+)\s+N=\s*([\d.]+)\s+dN/dS=\s*([\d.]+)\s+dN\s*=\s*([\d.]+)\s+dS\s*=\s*([\d.]+)"
    )

    results = []

    for filename in os.listdir(input_dir):
        if filename.endswith(".model0_nssites0.out"):
            gene_id = filename.split(".")[0]
            file_path = os.path.join(input_dir, filename)
            with open(file_path, "r") as f:
                content = f.read()
                match = pattern.search(content)
                if match:
                    t, S, N, omega, dN, dS = match.groups()
                    results.append([gene_id, t, S, N, dN, dS, omega])
                else:
                    print(f"[Warning] No match found in {filename}")

    # Write to CSV
    with open(output_csv, "w", newline="") as out_csv:
        writer = csv.writer(out_csv)
        writer.writerow(["GeneID", "t", "S", "N", "dN", "dS", "omega"])
        writer.writerows(results)

    print(f"✅ Parsed {len(results)} genes. Results written to {output_csv}")

# Example usage
if __name__ == "__main__":
    parse_full_codeml_outputs(input_dir="orthologs", output_csv="codeml_model0_full_results.csv")
