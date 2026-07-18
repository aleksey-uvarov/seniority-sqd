#!/usr/bin/env bash
# monitor_and_trigger_step3.sh
# Polls every 10 minutes for the active parameter sweep to finish.
# When all 5 replicates × 3 distances = 15 sample-only 2026031122 JSONL files
# each have exactly 16 lines (and the sweep process is gone), triggers step 3.
# Only diagonalises product_space_en entries (--scorer-filter is baked into
# run_step3_postprocess.py).

set -euo pipefail

RESULTS_BASE="/workspace/experiments/claivoyance_and_its_approximations/adaptive_sampling_more_targeted_exps"
POSTPROCESS="/workspace/experiments/run_step3_postprocess.py"
STAMP="2026031122"
EXPECTED_FILES=15   # 5 replicates × 3 distances
EXPECTED_LINES=16   # entries per file

check_progress() {
    local total_files=0
    local complete_files=0
    local total_lines=0
    local failed=0

    for rep in 1 2 3 4 5; do
        for dist in "1.10A" "1.50A" "2.50A"; do
            local dir="$RESULTS_BASE/replicate_${rep}/Results_${dist}_stretch"
            local pattern="${dir}/param_sweep_results_*${STAMP}*.jsonl"
            local files=( $pattern ) 2>/dev/null || true
            if [[ -f "${files[0]}" ]]; then
                total_files=$((total_files + 1))
                local lines
                lines=$(wc -l < "${files[0]}" 2>/dev/null || echo 0)
                total_lines=$((total_lines + lines))
                if [[ "$lines" -ge "$EXPECTED_LINES" ]]; then
                    complete_files=$((complete_files + 1))
                fi
                # Check for failed entries
                local n_fail
                n_fail=$(python3 -c "
import json, sys
try:
    with open('${files[0]}') as f:
        print(sum(1 for l in f if l.strip() and json.loads(l).get('status') != 'success'))
except: print(0)
" 2>/dev/null || echo 0)
                if [[ "$n_fail" -gt 0 ]]; then
                    echo "  ⚠️  FAILURES in rep${rep}/${dist}: $n_fail failed entries"
                    failed=$((failed + n_fail))
                fi
            fi
        done
    done

    echo "  Files with stamp ${STAMP}: ${total_files}/${EXPECTED_FILES} found, ${complete_files} complete (${EXPECTED_LINES} lines each)"
    echo "  Total entries written so far: ${total_lines} / $((EXPECTED_FILES * EXPECTED_LINES))"
    if [[ "$failed" -gt 0 ]]; then
        echo "  ⚠️  Total failed entries: $failed"
    fi

    # Return 0 (true) if all files complete
    [[ "$complete_files" -ge "$EXPECTED_FILES" ]]
}

sweep_still_running() {
    pgrep -f "parameter_sweep_naive_grid_search.py" > /dev/null 2>&1
}

echo "================================================================"
echo "  Monitoring parameter sweep (stamp: ${STAMP})"
echo "  Checking every 10 minutes until all ${EXPECTED_FILES} files have ${EXPECTED_LINES} lines"
echo "  Step 3 will then run with --scorer-filter product_space_en"
echo "================================================================"

iteration=0
while true; do
    iteration=$((iteration + 1))
    NOW=$(date '+%Y-%m-%d %H:%M:%S')
    echo ""
    echo "--- Check #${iteration} at ${NOW} ---"

    if check_progress; then
        echo ""
        echo "✅  All ${EXPECTED_FILES} files complete!"

        # Double-check the sweep process itself is done
        if sweep_still_running; then
            echo "  (Sweep process still running — waiting one more cycle to be safe)"
        else
            echo "  Sweep process finished. Launching step 3 (diagonalisation)..."
            echo ""
            echo "================================================================"
            echo "  Running run_step3_postprocess.py"
            echo "================================================================"
            python3 "$POSTPROCESS"
            EXIT_CODE=$?
            echo ""
            if [[ $EXIT_CODE -eq 0 ]]; then
                echo "✅  Step 3 complete!"
            else
                echo "❌  Step 3 exited with code $EXIT_CODE"
                echo "DONE_WITH_ERRORS" > "$RESULTS_BASE/.monitor_status"
                break
            fi

            # ──────────────────────────────────────────────────────────────────
            # FLATTEN: collect all new product_space_en full JSONL files into a
            # single directory so the notebook can load them without mixing in
            # older diagonal / en / spin_aware_en runs.
            # ──────────────────────────────────────────────────────────────────
            # Flat dir holds ALL scorers so the notebook can compare them.
            FLAT_DIR="$RESULTS_BASE/all_scorers_full_results_flat"
            echo ""
            echo "================================================================"
            echo "  Flattening ALL scorer results → $FLAT_DIR"
            echo "================================================================"
            mkdir -p "$FLAT_DIR"

            COPIED=0
            for rep in 1 2 3 4 5; do
                for dist in "1.10A" "1.50A" "2.50A"; do
                    SRC_DIR="$RESULTS_BASE/replicate_${rep}/Results_${dist}_stretch"
                    # Copy every *full*.jsonl (all scorers: diagonal, en,
                    # spin_aware_en, product_space_en)
                    for f in "$SRC_DIR"/param_sweep_results_*full*.jsonl; do
                        [[ -f "$f" ]] || continue
                        BASENAME=$(basename "$f")
                        DEST="$FLAT_DIR/rep${rep}_${BASENAME}"
                        cp "$f" "$DEST"
                        echo "  Copied: rep${rep} → $(basename $DEST)"
                        COPIED=$((COPIED + 1))
                    done
                done
            done
            echo "  Total files copied to flat dir: $COPIED"

            # Signal completion so the watcher can trigger the notebook
            echo "DONE_OK" > "$RESULTS_BASE/.monitor_status"
            echo ""
            echo "================================================================"
            echo "✅  All done! Flat results at:"
            echo "    $FLAT_DIR"
            echo "================================================================"
            break
        fi
    else
        echo "  Sweep still in progress. Sleeping 10 minutes..."
    fi

    sleep 600
done
