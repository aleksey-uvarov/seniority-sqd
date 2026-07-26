"""Sample CPU/memory/thread usage of the parameter sweep while it runs.

Watches the process tree rooted at the parameter_sweep_naive_grid_search.py
process (plus all its main.py descendants, which is where the actual CSF/UCSF
generation and diagonalization work happens) and appends one row per sampled
process per interval to a CSV, until the sweep process exits.

Usage: python3 monitor_resources.py [--interval SECONDS] [--out PATH]
"""
import argparse
import csv
import time
from datetime import datetime, timezone

import psutil


def find_sweep_root():
    for p in psutil.process_iter(["pid", "cmdline"]):
        cmdline = p.info["cmdline"] or []
        if any("parameter_sweep_naive_grid_search.py" in part for part in cmdline):
            return p
    return None


def process_label(p):
    cmdline = " ".join(p.cmdline())
    if "main.py" in cmdline:
        # Keep it short: script name + the molecule/active-space args that
        # identify which config this worker is running.
        parts = cmdline.split()
        try:
            idx = parts.index("main.py")
            return "main.py " + " ".join(parts[idx + 1:idx + 6])
        except ValueError:
            return "main.py"
    if "parameter_sweep_naive_grid_search.py" in cmdline:
        return "parameter_sweep_naive_grid_search.py"
    return p.name()


def sample(root, tracked, writer, f):
    """tracked: dict[pid -> psutil.Process], reused across calls so
    cpu_percent(interval=None) has a baseline from the previous sample
    instead of always reading 0.0 (a fresh Process object has no baseline)."""
    now = datetime.now(timezone.utc).isoformat()

    current_pids = {root.pid}
    try:
        current_pids |= {c.pid for c in root.children(recursive=True)}
    except psutil.NoSuchProcess:
        pass

    # Drop processes that have exited since the last sample.
    for pid in list(tracked):
        if pid not in current_pids:
            del tracked[pid]

    # Add newly-spawned processes (e.g. the next main.py in the sweep).
    for pid in current_pids:
        if pid not in tracked:
            try:
                p = psutil.Process(pid)
                p.cpu_percent(interval=None)  # prime the baseline
                tracked[pid] = p
            except (psutil.NoSuchProcess, psutil.ZombieProcess, psutil.AccessDenied):
                continue

    total_rss_mb = 0.0
    total_cpu = 0.0
    n_alive = 0
    for pid, p in list(tracked.items()):
        try:
            with p.oneshot():
                cpu = p.cpu_percent(interval=None)
                mem = p.memory_info().rss / (1024 ** 2)
                nthreads = p.num_threads()
                label = process_label(p)
            writer.writerow([now, pid, label, f"{cpu:.1f}", f"{mem:.1f}", nthreads])
            total_rss_mb += mem
            total_cpu += cpu
            n_alive += 1
        except (psutil.NoSuchProcess, psutil.ZombieProcess, psutil.AccessDenied):
            del tracked[pid]
            continue
    writer.writerow([now, "TOTAL", f"{n_alive} processes", f"{total_cpu:.1f}", f"{total_rss_mb:.1f}", ""])
    f.flush()
    print(f"[monitor] {now}  n_procs={n_alive}  total_cpu%={total_cpu:.1f}  total_rss_mb={total_rss_mb:.1f}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--interval", type=float, default=15.0)
    parser.add_argument("--out", type=str, default="resource_usage.csv")
    args = parser.parse_args()

    print("[monitor] waiting for parameter_sweep_naive_grid_search.py to start...")
    root = None
    while root is None:
        root = find_sweep_root()
        if root is None:
            time.sleep(2.0)
    print(f"[monitor] found sweep root pid={root.pid}, watching + writing to {args.out}")

    tracked = {}
    with open(args.out, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["timestamp_utc", "pid", "process", "cpu_percent", "rss_mb", "num_threads"])

        while root.is_running() and root.status() != psutil.STATUS_ZOMBIE:
            time.sleep(args.interval)
            try:
                sample(root, tracked, writer, f)
            except psutil.NoSuchProcess:
                break

    print("[monitor] sweep process exited, stopping.")


if __name__ == "__main__":
    main()
