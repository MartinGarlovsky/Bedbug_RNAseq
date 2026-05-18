#!/bin/bash

# Script to check which tasks actually have results
# Usage: ./check_results.sh <output_dir> <start_task> <end_task>

if [ -z "$1" ] || [ -z "$2" ] || [ -z "$3" ]; then
    echo "Usage: $0 <output_dir> <start_task> <end_task>"
    echo "Example: $0 /data/horse/ws/maga112d-af_data/step2test/test_output 1 11"
    exit 1
fi

OUTPUT_DIR=$1
START_TASK=$2
END_TASK=$3

echo "=========================================="
echo "Checking AlphaFold3 Results"
echo "=========================================="
echo "Output directory: $OUTPUT_DIR"
echo "Task range: $START_TASK to $END_TASK"
echo ""

COMPLETED=0
FAILED=0
MISSING=0

echo "Task_ID,Status,Has_JSON,Has_PDB,Directory" > results_check.csv

for ((task_id=START_TASK; task_id<=END_TASK; task_id++)); do
    TASK_DIR="${OUTPUT_DIR}/task_${task_id}"
    
    if [ ! -d "$TASK_DIR" ]; then
        echo "$task_id,MISSING,NO,NO,NOT_FOUND" >> results_check.csv
        ((MISSING++))
        echo "Task $task_id: MISSING (no output directory)"
        continue
    fi
    
    # Check for summary_confidences.json
    JSON_FILE=$(find "$TASK_DIR" -name "*_summary_confidences.json" 2>/dev/null | head -1)
    HAS_JSON="NO"
    if [ -f "$JSON_FILE" ]; then
        HAS_JSON="YES"
    fi
    
    # Check for PDB files
    PDB_COUNT=$(find "$TASK_DIR" -name "*.pdb" -o -name "*.cif" 2>/dev/null | wc -l)
    HAS_PDB="NO"
    if [ $PDB_COUNT -gt 0 ]; then
        HAS_PDB="YES($PDB_COUNT)"
    fi
    
    # Determine status
    if [ "$HAS_JSON" == "YES" ] && [ $PDB_COUNT -gt 0 ]; then
        STATUS="COMPLETE"
        ((COMPLETED++))
        echo "Task $task_id: COMPLETE (JSON + $PDB_COUNT structure files)"
    elif [ "$HAS_JSON" == "YES" ]; then
        STATUS="PARTIAL"
        ((COMPLETED++))
        echo "Task $task_id: PARTIAL (has JSON, no structures)"
    else
        STATUS="FAILED"
        ((FAILED++))
        echo "Task $task_id: FAILED (no results)"
    fi
    
    echo "$task_id,$STATUS,$HAS_JSON,$HAS_PDB,$TASK_DIR" >> results_check.csv
done

echo ""
echo "=========================================="
echo "Summary"
echo "=========================================="
echo "Completed: $COMPLETED"
echo "Failed: $FAILED"
echo "Missing: $MISSING"
echo "Total: $((END_TASK - START_TASK + 1))"
echo ""
echo "Results saved to: results_check.csv"
echo "=========================================="