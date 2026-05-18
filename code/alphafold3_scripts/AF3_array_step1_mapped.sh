#!/bin/bash

#SBATCH --partition=barnard
#SBATCH --job-name=AF3_MSA_array
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --time=24:00:00
#SBATCH --mem=50G
# Note: --array, --output, and --error are set by the submission script

# Create logs directory if it doesn't exist
mkdir -p logs

# Map array index to actual task ID using the mapping file
if [ -z "$MAPPING_FILE" ] || [ ! -f "$MAPPING_FILE" ]; then
    echo "ERROR: MAPPING_FILE not set or file not found: $MAPPING_FILE"
    exit 1
fi

# Get the actual task ID from the mapping file
# SLURM_ARRAY_TASK_ID is the array index (1-5000)
# We need to map it to the actual task ID
ACTUAL_TASK_ID=$(grep "^${SLURM_ARRAY_TASK_ID}," "$MAPPING_FILE" | cut -d',' -f2)

if [ -z "$ACTUAL_TASK_ID" ]; then
    echo "ERROR: Could not find mapping for array index $SLURM_ARRAY_TASK_ID in $MAPPING_FILE"
    exit 1
fi

echo "Array index: $SLURM_ARRAY_TASK_ID"
echo "Actual task ID: $ACTUAL_TASK_ID"

# Use ACTUAL_TASK_ID for all file operations
JSON_FILE="/data/horse/ws/maga112d-af_lrt_sfp/lrt_sfp_jsons/af_array_${ACTUAL_TASK_ID}.json"
OUTPUT_DIR="/data/horse/ws/maga112d-af_lrt_sfp/output/task_${ACTUAL_TASK_ID}"

# CRITICAL: Set TMPDIR to a location with enough space BEFORE running AlphaFold
export TMPDIR="${OUTPUT_DIR}/tmp_msa"
mkdir -p "$TMPDIR"

echo "Using TMPDIR: $TMPDIR"

# Log start time
echo "Job started at: $(date)"
echo "SLURM_ARRAY_JOB_ID: $SLURM_ARRAY_JOB_ID"
echo "SLURM_ARRAY_TASK_ID (index): $SLURM_ARRAY_TASK_ID"
echo "Actual Task ID: $ACTUAL_TASK_ID"
echo "Running on node: $(hostname)"

echo "Using TMPDIR: $TMPDIR"
echo "Processing: $JSON_FILE"
echo "Output directory: $OUTPUT_DIR"

# Load modules
module load container/all
module load Alphafold3/3.0.1

# Run MSA step
run_alphafold \
--db_dir=/data/horse/shared/AlphaFold3/databases/ \
--model_dir=/home/maga112d \
--output_dir=$OUTPUT_DIR \
--json_path=$JSON_FILE \
--jackhmmer_n_cpu=3 \
--norun_inference

# Check if MSA step completed successfully
if [ $? -eq 0 ]; then
    echo "MSA step completed successfully at: $(date)"
    
    # Find the processed data JSON file (created by AlphaFold3 during MSA step)
    JSON_NAME=$(basename $JSON_FILE .json)
    PROCESSED_JSON="${OUTPUT_DIR}/${JSON_NAME}/${JSON_NAME}_data.json"
    
    # Verify the processed JSON exists
    if [ ! -f "$PROCESSED_JSON" ]; then
        echo "ERROR: Processed data JSON not found at: $PROCESSED_JSON"
        exit 1
    fi
    
    echo "Found processed data JSON: $PROCESSED_JSON"
    
    # Get the current working directory to pass to step2
    WORK_DIR=$(pwd)
    
    # Submit corresponding GPU job for inference
    GPU_JOB_ID=$(ssh -q -o StrictHostKeyChecking=no capella \
        sbatch --output=${WORK_DIR}/logs/step2_inference_${SLURM_ARRAY_JOB_ID}_${ACTUAL_TASK_ID}_%j.out \
               --error=${WORK_DIR}/logs/step2_inference_${SLURM_ARRAY_JOB_ID}_${ACTUAL_TASK_ID}_%j.err \
               --export=TASK_ID=${ACTUAL_TASK_ID},OUTPUT_DIR=$OUTPUT_DIR,PROCESSED_JSON=$PROCESSED_JSON,WORK_DIR=$WORK_DIR \
               /data/horse/ws/maga112d-af_lrt_sfp/AF3_array_step2_capella.sh | awk '{print $4}')
    
    echo "Submitted GPU job: $GPU_JOB_ID for task $ACTUAL_TASK_ID"
    echo "$ACTUAL_TASK_ID,$GPU_JOB_ID" >> logs/job_mapping_${SLURM_ARRAY_JOB_ID}.txt
    
    # Clean up temporary directory after successful MSA
    rm -rf "$TMPDIR"
else
    echo "ERROR: MSA step failed at: $(date)"
    # Clean up temporary directory on failure too
    rm -rf "$TMPDIR"
    exit 1
fi

echo "Job ended at: $(date)"