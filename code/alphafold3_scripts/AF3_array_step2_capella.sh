#!/bin/bash

#SBATCH --partition=capella
#SBATCH --job-name=AF3_inference_array
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=2:00:00
#SBATCH --mem=50G
#SBATCH --gres=gpu:1

# Change to the working directory from step1
if [ -n "$WORK_DIR" ]; then
    cd "$WORK_DIR"
fi

# CRITICAL: Set TMPDIR to avoid filling up /tmp
# Use the output directory which should have space
export TMPDIR="${OUTPUT_DIR}/tmp_inference"
mkdir -p "$TMPDIR"

# Log start time
echo "Job started at: $(date)"
echo "SLURM_JOB_ID: $SLURM_JOB_ID"
echo "Task ID: $TASK_ID"
echo "Running on node: $(hostname)"
echo "GPU devices: $CUDA_VISIBLE_DEVICES"
echo "Using TMPDIR: $TMPDIR"

echo "Output directory: $OUTPUT_DIR"
echo "Processed JSON file: $PROCESSED_JSON"

# Load modules
module load container/all
module load Alphafold3/3.0.1

# Run inference step using the processed data JSON
run_alphafold \
--db_dir=/data/cat/shared/AlphaFold3/databases \
--model_dir=/home/maga112d \
--output_dir=$OUTPUT_DIR \
--json_path=$PROCESSED_JSON \
--norun_data_pipeline

# Check if inference completed successfully
if [ $? -eq 0 ]; then
    echo "Inference completed successfully at: $(date)"
    echo "SUCCESS" > ${OUTPUT_DIR}/inference_status.txt
    rm -rf "$TMPDIR"  # Clean up temp directory
else
    echo "ERROR: Inference failed at: $(date)"
    echo "FAILED" > ${OUTPUT_DIR}/inference_status.txt
    rm -rf "$TMPDIR"  # Clean up temp directory
    exit 1
fi

echo "Job ended at: $(date)"