import os
import json
import csv
import argparse

def extract_metadata_from_path(path):
    """
    Example:
    /data/horse/ws/.../task_1/af_array_1_20251127_175106/af_array_1_summary_confidences.json
    """
    parts = path.split(os.sep)

    task = next((p.replace("task_", "") for p in parts if p.startswith("task_")), None)
    array_dir = next((p for p in parts if p.startswith("af_array_")), None)

    array_num = None
    timestamp = None
    if array_dir:
        parts2 = array_dir.split("_")
        if len(parts2) >= 3:
            array_num = parts2[2]  # e.g. 1
            timestamp = "_".join(parts2[3:]) if len(parts2) > 3 else None

    return task, array_num, timestamp


def extract_from_json(json_path):
    with open(json_path, 'r') as f:
        data = json.load(f)

    task, array_num, timestamp = extract_metadata_from_path(json_path)

    # Flatten list-type fields as JSON strings
    return {
        "file_path": json_path,
        "task": task,
        "array_num": array_num,
        "timestamp": timestamp,
        "iptm": data.get("iptm"),
        "ptm": data.get("ptm"),
        "ranking_score": data.get("ranking_score"),
        "fraction_disordered": data.get("fraction_disordered"),
        "has_clash": data.get("has_clash"),
        "chain_iptm": json.dumps(data.get("chain_iptm")),
        "chain_ptm": json.dumps(data.get("chain_ptm")),
        "chain_pair_iptm": json.dumps(data.get("chain_pair_iptm")),
        "chain_pair_pae_min": json.dumps(data.get("chain_pair_pae_min")),
    }


def find_json_files(root):
    for dirpath, _, files in os.walk(root):
        for f in files:
            if f.endswith("_summary_confidences.json"):
                yield os.path.join(dirpath, f)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, help="Top directory to search")
    parser.add_argument("--out", required=True, help="Output CSV file")
    args = parser.parse_args()

    rows = []
    for json_path in find_json_files(args.root):
        try:
            rows.append(extract_from_json(json_path))
        except Exception as e:
            print(f"Error reading {json_path}: {e}")

    # Write CSV
    if rows:
        with open(args.out, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

    print(f"Wrote {len(rows)} rows to {args.out}")


if __name__ == "__main__":
    main()
