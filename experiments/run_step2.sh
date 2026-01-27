#!/bin/bash
# =============================================================================
# Auto-generated script for Step 2: Sample Slater Determinants
# With 5 replicates per experiment
# =============================================================================

set -e  # Exit on error

echo "=================================================="
echo "Starting Parameter Sweep with Replicates"
echo "=================================================="
echo "Hamiltonian dir: /workspace/hamiltonians/N2_at_different_stretch_distances/12O/"
echo "Results dir:     /workspace/experiments/bond_breaking_results/12O/"
echo "N_JOBS:          4"
echo "N_REPLICATES:    5"
echo "=================================================="

cd /workspace/experiments

# Run the parameter sweep N_REPLICATES times
for replicate in $(seq 1 5); do
    echo ""
    echo "=================================================="
    echo "Running replicate $replicate of 5"
    echo "=================================================="
    
    # Create a replicate-specific output directory
    REPLICATE_DIR="/workspace/experiments/bond_breaking_results/12O/replicate_$replicate"
    mkdir -p "$REPLICATE_DIR"
    
    python3 /workspace/experiments/parameter_sweep_naive_grid_search.py \
        --molecule-input /workspace/hamiltonians/N2_at_different_stretch_distances/12O/ \
        --sample-only \
        --output-dir "$REPLICATE_DIR" \
        --n-jobs 4 \
        --lowest-mo-csf "2" \
        --highest-mo-csf "8" \
        --lowest-mo-ucsf "0" \
        --highest-mo-ucsf "11" \
        --max-seniority "0,2,4,6" \
        --shots "1000,10000,100000,1000000,10000000" \
        --enrich-samples "true"
    
    echo "✅ Replicate $replicate complete!"
done

echo ""
echo "=================================================="
echo "✅ All 5 replicates complete!"
echo "=================================================="
