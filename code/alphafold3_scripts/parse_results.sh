#!/bin/bash
#SBATCH --job-name=parse_af
#SBATCH --output=/data/horse/ws/maga112d-af_sperm_wolbac/parse_af.out
#SBATCH --error=/data/horse/ws/maga112d-af_sperm_wolbac/parse_af.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --mem=32G


module load release/23.10 GCCcore/11.3.0 Python/3.10.4

# Activate virtual environment
source /data/horse/ws/maga112d-python_virtual_env/venv/bin/activate

# Run the parser
#/data/horse/ws/maga112d-af_data/sperm_wolb/parse_af_complex_results.py
python /data/horse/ws/maga112d-af_data/step2test/extract_af_confidences.py --root /data/horse/ws/maga112d-af_sperm_wolbac/output --out af_sperm_wolbac_results.csv

# Deactivate
deactivate
