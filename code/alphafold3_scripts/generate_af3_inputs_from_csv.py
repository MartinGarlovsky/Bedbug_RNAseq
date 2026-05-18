import os
import sys
import json
import random
import csv
from Bio import SeqIO

def load_id_list_from_csv(csv_file):
    """Load a list of sequence IDs from a CSV file (assumes first column contains IDs)."""
    id_list = []
    with open(csv_file, 'r') as f:
        reader = csv.reader(f)
        # Skip header if present (you can modify this if needed)
        header = next(reader, None)
        # Check if header looks like actual data (not a header row)
        if header and not header[0].lower() in ['id', 'sequence_id', 'name', 'protein_id']:
            id_list.append(header[0].strip())
        
        for row in reader:
            if row:  # Skip empty rows
                id_list.append(row[0].strip())
    
    return id_list

def load_sequences_from_fasta(fasta_file, id_list):
    """Load specific sequences from a FASTA file based on a list of IDs."""
    sequences = {}
    for record in SeqIO.parse(fasta_file, "fasta"):
        if record.id in id_list:
            sequences[record.id] = str(record.seq)
    
    # Report any IDs that weren't found
    missing_ids = set(id_list) - set(sequences.keys())
    if missing_ids:
        print(f"⚠️  Warning: {len(missing_ids)} IDs from list not found in FASTA file")
        print(f"   Missing IDs: {', '.join(list(missing_ids)[:5])}{'...' if len(missing_ids) > 5 else ''}")
    
    return sequences

def generate_json_pairs(group1_seqs, group2_seqs, output_dir):
    """Generate JSON files for all protein pairs and write a key file with model seeds."""
    os.makedirs(output_dir, exist_ok=True)
    key_file_path = os.path.join(output_dir, "key_file.tsv")

    count = 1
    with open(key_file_path, "w") as key_file:
        key_file.write("filename\tgroup1_id\tgroup2_id\tseed1\tseed2\n")

        for id1, seq1 in group1_seqs.items():
            for id2, seq2 in group2_seqs.items():
                seed1 = random.randint(0, 2**32 - 1)
                seed2 = random.randint(0, 2**32 - 1)
                model_seeds = [seed1, seed2]

                json_filename = f"af_array_{count}.json"
                json_filepath = os.path.join(output_dir, json_filename)

                output_data = {
                    "name": f"af_array_{count}",
                    "modelSeeds": model_seeds,
                    "sequences": [
                        {
                            "protein": {
                                "id": ["A"],
                                "sequence": seq1
                            }
                        },
                        {
                            "protein": {
                                "id": ["B"],
                                "sequence": seq2
                            }
                        }
                    ],
                    "dialect": "alphafold3",
                    "version": 1
                }

                with open(json_filepath, "w") as json_file:
                    json.dump(output_data, json_file, indent=2)

                key_file.write(f"{json_filename}\t{id1}\t{id2}\t{seed1}\t{seed2}\n")

                if count % 1000 == 0:
                    print(f"{count} JSON files written...")
                count += 1

    print(f"\n✅ Done. Total files: {count - 1}")
    print(f"🗝️  Key file saved to: {key_file_path}")

if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: python generate_af3_inputs.py all_sequences.fasta list1.csv list2.csv")
        sys.exit(1)

    fasta_file = sys.argv[1]
    list1_csv = sys.argv[2]
    list2_csv = sys.argv[3]
    output_directory = "/Users/martingarlovsky/Dropbox/TUDAZ/Cimex/Bedbug_proteomics/output/male_rt/sperm_wolbachia/sperm_nosig_wolbachia_nosig_jsons"

    print(f"🔍 Loading sequence lists from:\n  List1: {list1_csv}\n  List2: {list2_csv}")
    group1_ids = load_id_list_from_csv(list1_csv)
    group2_ids = load_id_list_from_csv(list2_csv)
    
    print(f"📊 Found {len(group1_ids)} IDs in List1 and {len(group2_ids)} IDs in List2")
    print(f"📖 Loading sequences from: {fasta_file}")
    
    group1_seqs = load_sequences_from_fasta(fasta_file, group1_ids)
    group2_seqs = load_sequences_from_fasta(fasta_file, group2_ids)
    
    print(f"✓ Loaded {len(group1_seqs)} sequences for Group1 and {len(group2_seqs)} sequences for Group2")
    print(f"📝 Will generate {len(group1_seqs) * len(group2_seqs)} JSON files\n")

    generate_json_pairs(group1_seqs, group2_seqs, output_directory)
