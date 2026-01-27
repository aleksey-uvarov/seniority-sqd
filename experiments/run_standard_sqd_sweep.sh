#!/bin/bash
# =============================================================================
# Auto-generated script for Standard SQD Parameter Sweep
# With 5 replicates per experiment
# =============================================================================

set -e  # Exit on error

echo "=========================================================="
echo "Starting Standard SQD Parameter Sweep with Replicates"
echo "=========================================================="
echo "Hamiltonian dir: /workspace/hamiltonians/N2_at_different_stretch_distances/12O/"
echo "CCSD T1 file:    None"
echo "CCSD T2 file:    None"
echo "Results dir:     /workspace/experiments/standard_sqd_results/12O/"
echo "N_JOBS:          8"
echo "N_REPLICATES:    5"
echo "Sample only:     False"
echo "=========================================================="

cd /workspace/experiments

# Run the parameter sweep N_REPLICATES times
for replicate in $(seq 1 5); do
    echo ""
    echo "=========================================================="
    echo "Running replicate $replicate of 5"
    echo "=========================================================="
    
    # Create a replicate-specific output directory
    REPLICATE_DIR="/workspace/experiments/standard_sqd_results/12O/replicate_$replicate"
    mkdir -p "$REPLICATE_DIR"
    
    python3 /workspace/experiments/parameter_sweep_standard_sqd.py \
        "/workspace/hamiltonians/N2_at_different_stretch_distances/12O/" \
        "None" \
        "None" \
        "$REPLICATE_DIR" \
        --shots "1000,10000,100000,1000000" \
        --reps "1,2,3" \
        --split-spins "true,false" \
        --n-jobs 8 \
        
    
    echo "✅ Replicate $replicate complete!"
done

echo ""
echo "=========================================================="
echo "✅ All 5 replicates complete!"
echo "=========================================================="
echo "Results saved in: /workspace/experiments/standard_sqd_results/12O/replicate_{1..5}/"
