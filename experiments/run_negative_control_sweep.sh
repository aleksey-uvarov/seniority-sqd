#!/bin/bash
# NOT RUNNABLE since 2026-03-05: the sweep driver's --negative-control option was removed in a38ceed4.
# Kept as the record of how the negative-control results were produced.
# =============================================================================
# Script for Negative Control Parameter Sweep
# Runs random bitstring generation as negative control
# With 3 replicates per experiment
# =============================================================================

set -e  # Exit on error

echo "=========================================================="
echo "Starting Negative Control Parameter Sweep"
echo "=========================================================="
echo "Hamiltonian dir: /workspace/hamiltonians/N2_at_different_stretch_distances/12O/"
echo "Results dir:     /workspace/experiments/bond_breaking_results/12O/negative_control_results/"
echo "N_JOBS:          8"
echo "N_REPLICATES:    3"
echo "Mode:            Negative Control (Random Sampling)"
echo "=========================================================="

cd /workspace/experiments

# Run the parameter sweep N_REPLICATES times
for replicate in $(seq 1 3); do
    echo ""
    echo "=========================================================="
    echo "Running replicate $replicate of 3"
    echo "=========================================================="
    
    # Create a replicate-specific output directory
    REPLICATE_DIR="/workspace/experiments/bond_breaking_results/12O/negative_control_results/replicate_$replicate"
    mkdir -p "$REPLICATE_DIR"
    
    # Note: We use parameter_sweep_naive_grid_search.py which supports --negative-control
    python3 /workspace/experiments/parameter_sweep_naive_grid_search.py \
        --molecule-input "/workspace/hamiltonians/N2_at_different_stretch_distances/12O/" \
        --output-dir "$REPLICATE_DIR" \
        --sample-only \
        --negative-control \
        --shots "1000,10000,100000,1000000" \
        --n-jobs 8 \
        --per-distance-folders
    
    echo "✅ Replicate $replicate complete!"
done

echo ""
echo "=========================================================="
echo "✅ All 3 replicates complete!"
echo "=========================================================="
echo "Results saved in: /workspace/experiments/bond_breaking_results/12O/negative_control_results/replicate_{1..3}/"
