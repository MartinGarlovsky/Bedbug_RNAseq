#!/bin/bash

# Script to submit array jobs sequentially with task mapping to avoid array index limits
# Usage: ./submit_sequential_arrays.sh <start_task> <end_task> <tasks_per_array> <max_simultaneous>

if [ -z "$1" ] || [ -z "$2" ]; then
    echo "Usage: $0 <start_task> <end_task> [tasks_per_array] [max_simultaneous]"
    echo "Example: $0 1 44571 5000 100"
    exit 1
fi

START_TASK=$1
END_TASK=$2
TASKS_PER_ARRAY=${3:-5000}
MAX_SIMULTANEOUS=${4:-100}

TOTAL_TASKS=$((END_TASK - START_TASK + 1))

# Create logs directory
mkdir -p logs
mkdir -p logs/task_mappings

# Calculate number of array jobs needed
NUM_ARRAYS=$(( (TOTAL_TASKS + TASKS_PER_ARRAY - 1) / TASKS_PER_ARRAY ))

echo "=========================================="
echo "AlphaFold3 Sequential Array Submission"
echo "=========================================="
echo "Task range: $START_TASK to $END_TASK"
echo "Total tasks: $TOTAL_TASKS"
echo "Tasks per array: $TASKS_PER_ARRAY"
echo "Max simultaneous: $MAX_SIMULTANEOUS"
echo "Number of array jobs: $NUM_ARRAYS"
echo "Strategy: Submit one at a time with task ID mapping"
echo "=========================================="
echo ""

# Create tracking file
TIMESTAMP=$(date +%Y%m%d_%H%M%S)
TRACKING_FILE="logs/sequential_submission_${TIMESTAMP}.txt"
echo "# AlphaFold3 Sequential Submission Tracking" > $TRACKING_FILE
echo "# Submitted: $(date)" >> $TRACKING_FILE
echo "# Total tasks: $TOTAL_TASKS" >> $TRACKING_FILE
echo "# Array_Num,Task_Range,Array_Range,Job_ID,Mapping_File,Dependency" >> $TRACKING_FILE

PREV_JOB_ID=""

for ((i=0; i<NUM_ARRAYS; i++)); do
    BATCH_START_TASK=$((START_TASK + i * TASKS_PER_ARRAY))
    BATCH_END_TASK=$((BATCH_START_TASK + TASKS_PER_ARRAY - 1))
    
    # Don't exceed end task
    if [ $BATCH_END_TASK -gt $END_TASK ]; then
        BATCH_END_TASK=$END_TASK
    fi
    
    BATCH_SIZE=$((BATCH_END_TASK - BATCH_START_TASK + 1))
    
    # Create mapping file for this batch
    # Maps array index (1-BATCH_SIZE) to actual task IDs
    MAPPING_FILE="logs/task_mappings/batch_$((i+1))_${TIMESTAMP}.txt"
    echo "# Array_Index,Task_ID" > $MAPPING_FILE
    
    for ((task_id=BATCH_START_TASK; task_id<=BATCH_END_TASK; task_id++)); do
        array_idx=$((task_id - BATCH_START_TASK + 1))
        echo "$array_idx,$task_id" >> $MAPPING_FILE
    done
    
    # Array indices are always 1 to BATCH_SIZE (never exceed 5000)
    ARRAY_RANGE="1-${BATCH_SIZE}%${MAX_SIMULTANEOUS}"
    
    echo "Submitting array job $((i+1))/$NUM_ARRAYS:"
    echo "  Task IDs: $BATCH_START_TASK-$BATCH_END_TASK ($BATCH_SIZE tasks)"
    echo "  Array indices: 1-$BATCH_SIZE"
    echo "  Mapping file: $MAPPING_FILE"
    
    # Submit with dependency on previous job (if exists)
    if [ -z "$PREV_JOB_ID" ]; then
        # First job - no dependency
        JOB_ID=$(sbatch --parsable \
                        --array=$ARRAY_RANGE \
                        --output=logs/step1_msa_%A_%a.out \
                        --error=logs/step1_msa_%A_%a.err \
                        --export=MAPPING_FILE=$MAPPING_FILE \
                        AF3_array_step1_mapped.sh)
        DEPENDENCY="NONE"
    else
        # Subsequent jobs - depend on previous job completing
        JOB_ID=$(sbatch --parsable \
                        --dependency=afterany:$PREV_JOB_ID \
                        --array=$ARRAY_RANGE \
                        --output=logs/step1_msa_%A_%a.out \
                        --error=logs/step1_msa_%A_%a.err \
                        --export=MAPPING_FILE=$MAPPING_FILE \
                        AF3_array_step1_mapped.sh)
        DEPENDENCY="afterany:$PREV_JOB_ID"
    fi
    
    if [ $? -eq 0 ]; then
        echo "  ✓ Submitted: Job ID $JOB_ID (dependency: $DEPENDENCY)"
        echo "$((i+1)),$BATCH_START_TASK-$BATCH_END_TASK,1-$BATCH_SIZE,$JOB_ID,$MAPPING_FILE,$DEPENDENCY" >> $TRACKING_FILE
        PREV_JOB_ID=$JOB_ID
    else
        echo "  ✗ FAILED to submit array $((i+1))"
        echo "$((i+1)),$BATCH_START_TASK-$BATCH_END_TASK,1-$BATCH_SIZE,FAILED,$MAPPING_FILE,$DEPENDENCY" >> $TRACKING_FILE
        exit 1
    fi
done

echo ""
echo "=========================================="
echo "Submission complete!"
echo "Tracking file: $TRACKING_FILE"
echo "Mapping files: logs/task_mappings/"
echo ""
echo "Jobs will run sequentially:"
echo "  - Job 1 starts immediately"
echo "  - Job 2 starts when Job 1 finishes"
echo "  - And so on..."
echo ""
echo "Note: Array indices (1-5000) are mapped to actual task IDs"
echo "To monitor: squeue -u \$USER"
echo "=========================================="