"""Read-only watcher of the 14o replicate-1 run: every 30 min appends a block to monitor_log.md; stops when run.log says 'replicates 2-3 done' or after 12 h."""
import glob, json, os, re, subprocess, time
from datetime import datetime
HERE = os.path.dirname(os.path.abspath(__file__))
LOG, RUN = os.path.join(HERE, 'monitor_log.md'), os.path.join(HERE, 'run.log')
START = time.time()

def sh(cmd: str) -> str:
    return subprocess.run(cmd, shell=True, capture_output=True, text=True).stdout.strip()

def block() -> str:
    now = datetime.now().strftime('%F %T')
    out = [f'\n## Watcher check: {now} (elapsed {(time.time() - START) / 3600:.1f} h since the watcher started)']
    ps = sh("ps -axo pid=,state=,pcpu=,time=,command= | grep '/main.py ' | grep -v grep | grep -v seniority-sqd-pt")
    rows = [l.split(None, 4) for l in ps.splitlines()]
    out.append(f'- Our main.py processes alive: {len(rows)} of 12; ' + '; '.join(f'pid {r[0]} {r[1]} {r[2]}% cpu-time {r[3]}' for r in rows))
    stopped = [r[0] for r in rows if r[1].startswith('T')]
    if stopped: out.append(f'- ALERT: stopped (SIGSTOP by the guard): {stopped}')
    swap = sh('sysctl -n vm.swapusage'); out.append(f'- Swap: {swap}')
    free_swap = re.search(r'free = ([\d.]+)M', swap)
    if free_swap and float(free_swap[1]) < 1024: out.append('- ALERT: free swap under 1 GB')
    out.append(f'- Free RAM: {sh("memory_pressure -Q | tail -1")}')
    guard = os.path.join(HERE, 'memory_guard.log')
    if os.path.exists(guard): out.append('- Guard log tail: ' + ' | '.join(open(guard).read().splitlines()[-3:]))
    done = 0
    for p in sorted(glob.glob(os.path.join(HERE, 'sweep_root', '**', '*sampleonly*.jsonl'), recursive=True)):
        parts = p.split(os.sep); where = '/'.join(parts[parts.index('sweep_root') + 2:][:3]) if 'sweep_root' in parts else p
        for k, line in enumerate(open(p)):
            d = json.loads(line); ri = d.get('rounds_info', {}); done += 1
            out.append(f'- finished {where} setting {k + 1}: {d["execution_time"] / 60:.1f} min, {d.get("Total SDs (pre-split-spins)")} SDs, {ri.get("rounds")} rounds, {ri.get("shots")} shots')
    out.append(f'- Settings finished: {done} of 48 (4 per process)')
    err = sh(f"grep -l Traceback {HERE}/sweep_exact_pt.log {HERE}/sweep_residual.log 2>/dev/null; grep -rl Traceback {HERE}/sweep_root --include='*.log' 2>/dev/null | head -3")
    if err: out.append(f'- ALERT: Traceback in: {err.replace(chr(10), ", ")}')
    out.append('- run.log: ' + ' | '.join(open(RUN).read().splitlines()[-3:]))
    return '\n'.join(out) + '\n'

while True:
    with open(LOG, 'a') as f: f.write(block())
    if 'replicates 2-3 done' in open(RUN).read() or time.time() - START > 12 * 3600: break
    time.sleep(1800)
with open(LOG, 'a') as f: f.write('\n## Watcher stopped: ' + datetime.now().strftime('%F %T') + '\n')
