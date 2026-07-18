#!/bin/bash
# Sweep monitor — checks every 10 minutes and logs progress + errors
# Logs to: /workspace/experiments/sweep_monitor.log
# Run with: bash experiments/monitor_sweep.sh &

JSONL_GLOB="/workspace/experiments/claivoyance_and_its_approximations/adaptive_sampling_more_targeted_exps/replicate_*/Results_*/param_sweep_results_*.jsonl"
LOG_FILE="/workspace/experiments/sweep_monitor.log"
INTERVAL=600  # 10 minutes

log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" >> "$LOG_FILE"
}

log "=== Sweep monitor started (PID $$) ==="
log "Checking every ${INTERVAL}s"

while true; do
    log "--- CHECK ---"

    # Count running main.py workers
    N_WORKERS=$(ps aux | grep "main.py" | grep -v grep | wc -l)
    log "Active main.py workers: $N_WORKERS"

    # Count the sweep orchestrator
    N_SWEEP=$(ps aux | grep "parameter_sweep_naive_grid_search.py" | grep -v grep | wc -l)
    log "Sweep script running: $N_SWEEP"

    # Process each JSONL file found
    TOTAL_ENTRIES=0
    TOTAL_ERRORS=0
    for f in $JSONL_GLOB; do
        [ -f "$f" ] || continue
        ENTRIES=$(wc -l < "$f")
        ERRORS=$(python3 -c "
import json
count=0
with open('$f') as fh:
    for line in fh:
        if line.strip():
            try:
                r=json.loads(line)
                if r.get('status') in ('error','failed'): count+=1
            except: pass
print(count)
" 2>/dev/null)
        ERRORS=${ERRORS:-0}
        TOTAL_ENTRIES=$((TOTAL_ENTRIES + ENTRIES))
        TOTAL_ERRORS=$((TOTAL_ERRORS + ERRORS))
        RELPATH="${f#/workspace/}"
        log "  $RELPATH → $ENTRIES entries, $ERRORS failures"
    done
    log "TOTAL entries: $TOTAL_ENTRIES | TOTAL failures: $TOTAL_ERRORS"

    # Dump any error details
    if [ "$TOTAL_ERRORS" -gt 0 ]; then
        log ">>> ERROR DETAILS:"
        for f in $JSONL_GLOB; do
            [ -f "$f" ] || continue
            python3 -c "
import json, sys
with open('$f') as fh:
    for i, line in enumerate(fh, 1):
        if not line.strip(): continue
        try:
            r = json.loads(line)
            if r.get('status') in ('error', 'failed'):
                cfg = r.get('config', {})
                print(f'Line {i} | status={r[\"status\"]} | shots={cfg.get(\"shots\")} | scorer={cfg.get(\"adaptive_sampling_scorer\")} | adapt={cfg.get(\"adaptation\")} | rounds={cfg.get(\"adaptive_n_rounds\")} | seed={cfg.get(\"seed\")}')
                if r.get('stderr'):
                    print('  STDERR:', r[\"stderr\"][-300:].replace(chr(10), ' | '))
                if r.get('error'):
                    print('  ERROR:', r['error'])
        except Exception as e:
            print(f'  Parse error line {i}: {e}')
" 2>&1 | while IFS= read -r errline; do log "    $errline"; done
        done
    fi

    # If sweep script is gone but there are still outstanding configs → warn
    if [ "$N_SWEEP" -eq 0 ] && [ "$N_WORKERS" -eq 0 ]; then
        log "!!! Sweep script and all workers have exited — sweep may be complete or crashed."
        # Show last few JSONL entries
        for f in $JSONL_GLOB; do
            [ -f "$f" ] || continue
            log "Last 3 entries of $f:"
            tail -3 "$f" | python3 -c "
import sys, json
for l in sys.stdin:
    if l.strip():
        try:
            r = json.loads(l)
            print(f'  status={r.get(\"status\")} shots={r.get(\"config\",{}).get(\"shots\")} scorer={r.get(\"config\",{}).get(\"adaptive_sampling_scorer\")}')
        except:
            print(' ', l[:80])
" 2>&1 | while IFS= read -r ll; do log "    $ll"; done
        done
    fi

    sleep $INTERVAL
done
