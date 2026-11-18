"""Warm-ups and end-to-end runs of the UCSF pair-excitation orders (docs/handoff_2026-11-15_cheap_pair_excitation_orders.md;
design: experiments/cheap_pair_excitation_orders_2026-11-15/DECLARED_DESIGN.md, main folder).

Every call is built from a stored R0 headline record (the sweep manifests of the studies' headline experiments: psi_0-referenced
EN-CSF angles, D_res > 1e-6 admission, exact PT without amplitude access, spin targeting, per-state seeding), so a rule's runs pair
with the stored R0 runs by seed. Only these change: --ucsf-pair-excitation-order (and its seed), the budgets (one list per pool
family), R = 3, the output and cache directories (the data directory's clones of the stored caches) and, for the unscreened 14o
pool, the CSF-span screen (dropped) and the donor source (round_admitted_candidates, owner 2026-11-15).

Stages per (family, cap, rule[, seed], geometry): one warm-up (uniform, smallest budget, sample-only: builds and caches the UCSFs;
wall time and peak memory from /usr/bin/time -l), then per replicate one sampling call and one post-processing call (orbital
rotation), as sqdlab runs them. A call whose log ends with exit 0 is not rerun. Jobs start when their predecessor has finished,
at most --max-parallel at once, and only while the free memory (vm_stat: free + inactive + speculative + purgeable pages) exceeds
the job's estimate plus --memory-reserve-gb.

Usage: .venv/bin/python experiments/run_cheap_pair_excitation_orders.py --families n2_10o fe2s2_10o --caps quarter_pi fifth_pi
       --rules global_energy_lowering_from_secular_equation ... [--random-seeds 1 2 3 4 5] [--stages warmup sample pp]
       [--replicates 1 2 3] [--max-parallel 12] [--dry-run]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from sqdlab.sweep import seed_for  # noqa: E402
DATA = ROOT / "experiments" / "cheap_pair_excitation_orders_2026-11-15"
MAIN_FOLDER_EXPERIMENTS = DATA.resolve().parent
PYTHON = str(ROOT / ".venv" / "bin" / "python")
DRIVER = str(ROOT / "experiments" / "parameter_sweep_naive_grid_search.py")
HEADLINE = "spin_admission_support_residual_norm_1e-6_angleref_previous_round_psi0_donors_round_candidates"

# The stored R0 headline experiments: (sweep root, experiment directory) per family and cap.
STORED = {
    ("n2_10o", "quarter_pi"): ("N2_sweep_end_to_end_no_seniority_cap_2026-10-31",
                               f"n2_10o_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEADLINE}"),
    ("n2_10o", "fifth_pi"): ("N2_sweep_angle_cap_magnitudes_2026-11-11",
                             f"n2_10o_angle_cap_magnitudes_HF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEADLINE}"),
    ("fe2s2_10o", "quarter_pi"): ("Fe2S2_sweep_end_to_end_2026-10-21",
                                  f"fe2s2_10o_end_to_end_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEADLINE}"),
    ("fe2s2_10o", "fifth_pi"): ("Fe2S2_sweep_angle_cap_magnitudes_2026-11-11",
                                f"fe2s2_10o_angle_cap_magnitudes_CASSCF_sen0-2-4-6-8-10_angles-en-csf_pprot-analytical_max20_{HEADLINE}"),
    ("n2_14o_screened", "quarter_pi"): ("N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31",
                                        "n2_14o_window0-13_end_to_end_HF_sen0-2-4-6-8-10_angles-en-csf_window1_enrichrounds_enrich_"
                                        f"nosplitspins_pprot-analytical_max20_{HEADLINE}"),
}
FAMILIES = {
    # seed_salt: the studies' sqdlab seed_salt, for replicates beyond the stored ones (sqdlab.sweep.seed_for(salt, group, r))
    "n2_10o": dict(groups=["1.10", "1.50", "2.50"], shots=[10000, 100000, 1000000, 10000000], cache="ucsf_cache_n2_10o",
                   memory_gb=1.5, seed_salt="n2"),
    "fe2s2_10o": dict(groups=["fe2s2"], shots=[1000, 10000, 100000, 1000000, 10000000], cache="ucsf_cache_fe2s2_10o",
                      memory_gb=1.5, seed_salt="fe2s2"),
    "n2_14o_screened": dict(groups=["1.10", "1.50", "2.50"], shots=[100000, 1000000, 10000000, 100000000],
                            cache="ucsf_cache_n2_14o", memory_gb=4.5, memory_gb_1e8=11.0, memory_gb_pp=2.0),
    "n2_14o_unscreened": dict(groups=["1.10", "1.50", "2.50"], shots=[100000, 1000000, 10000000, 100000000],
                              cache="ucsf_cache_n2_14o", memory_gb=6.0, memory_gb_1e8=12.0, memory_gb_pp=2.0,
                              template="n2_14o_screened",
                              drop_flags=["--csf-span-weight-threshold"],
                              set_flags={"--en-csf-angle-donor-source": "round_admitted_candidates"}),
}
DEFAULT_ORDER = "global_energy_lowering"
RAMP_S = 600        # a job's memory estimate stays reserved this long after its launch (or until it holds that much)
ORPHAN_S = 7200     # a log written to more recently than this, without an exit line or complete outputs, belongs to a running job
CAP_FLAG = "--en-csf-angle-cap-magnitude"
# flags a warm-up copies from the sampling template (sqdlab.sweep.plan's warm-up call)
WARMUP_FLAGS = ["--molecule-input", "--csf-active-spaces", "--lowest-mo-ucsf", "--highest-mo-ucsf", "--max-seniority",
                "--pair-amplitude-source", "--theta-ref-seniority", "--supplement-en-by-mp2", "--orbene-source",
                "--mp2-ampld-thrsh", "--avo", "--csf-span-weight-threshold", CAP_FLAG, "--enrich-samples", "--split-spins"]


def arm_name(family: str, cap: str, rule: str, seed: Optional[int]) -> str:
    return f"{family}__{cap}__{rule}" + (f"__seed{seed}" if seed is not None else "")


def read_manifest(family: str, cap: str) -> List[dict]:
    template_family = FAMILIES[family].get("template", family)
    root, experiment = STORED[(template_family, "quarter_pi" if template_family.startswith("n2_14o") else cap)]
    path = MAIN_FOLDER_EXPERIMENTS / root / experiment / "sweep_manifest.jsonl"
    return [json.loads(line) for line in path.open()]


def flag_value(argv: List[str], flag: str) -> Optional[str]:
    return argv[argv.index(flag) + 1] if flag in argv else None


def set_flag(argv: List[str], flag: str, value: Optional[str]) -> List[str]:
    """argv with ``flag``'s value replaced (appended if absent; removed with its value if ``value`` is None)."""
    argv = list(argv)
    if flag in argv:
        k = argv.index(flag)
        if value is None:
            del argv[k:k + 2]
        else:
            argv[k + 1] = value
    elif value is not None:
        argv += [flag, value]
    return argv


def portable(argv: List[str]) -> List[str]:
    """A stored argv run from this checkout: this venv and driver, molecule paths relative to this repository."""
    argv = [PYTHON, DRIVER] + list(argv[2:])
    molecule = flag_value(argv, "--molecule-input")
    k = molecule.index("hamiltonians/")
    return set_flag(argv, "--molecule-input", str(ROOT / molecule[k:]))


# flags whose stored values the runner replaces (paths, budgets, rounds, seeds, cache, parallelism, exports)
OVERWRITTEN_FLAGS = {"--molecule-input", "--output-dir", "--cache-dir", "--jsonl-dir", "--sds-dir", "--shots",
                     "--adaptive-n-rounds", "--seed", "--n-jobs", "--nparal",
                     # side outputs: they change no result (the runner always exports the round states)
                     "--export-subspace-ground-states", "--export-round-history", "--export-allocation"}


# flags newer records spell out at the driver's default and older ones omit: the same run
DEFAULT_SPELLED_OUT = {("--flat-sampling-within-each-state", "false")}


def kept_flags(argv: List[str]) -> tuple:
    """The (flag, value) pairs of a stored argv that the runner keeps as they are."""
    pairs, k = [], 2
    while k < len(argv):
        flag = argv[k]
        value = argv[k + 1] if k + 1 < len(argv) and not argv[k + 1].startswith("--") else None
        if flag not in OVERWRITTEN_FLAGS and (flag, value) not in DEFAULT_SPELLED_OUT:
            pairs.append((flag, value))
        k += 2 if value is not None else 1
    return tuple(sorted(set(pairs)))


def templates(family: str, cap: str) -> Dict[str, dict]:
    """Per geometry group: the stored R0 sampling and post-processing argv (one replicate's) and every replicate's seed."""
    rows = read_manifest(family, cap)
    template_family = FAMILIES[family].get("template", family)
    wanted_cap = cap if not template_family.startswith("n2_14o") else "quarter_pi"
    out = {}
    for row in rows:
        if row["method"] != "en" or row["stage"] not in ("sample", "pp"):
            continue
        # the cap: the group's suffix (the cap study's groups; its post-processing argv carries no cap flag), else the flag
        row_cap = (row["group"].split("_anglecap-")[1] if "_anglecap-" in row["group"]
                   else flag_value(row["argv"], CAP_FLAG) or "quarter_pi")
        if row_cap != wanted_cap:
            continue
        group = row["group"].split("_anglecap-")[0]
        entry = out.setdefault(group, {"seeds": {}})
        entry["seeds"][row["replicate"]] = row["seed"]
        entry.setdefault(row["stage"], row["argv"])
        kept = kept_flags(row["argv"])
        if entry.setdefault(f"kept_{row['stage']}", kept) != kept:
            raise RuntimeError(f"{family} {cap} {group}: stored {row['stage']} records disagree on flags the runner keeps: "
                               f"{sorted(set(kept) ^ set(entry['kept_' + row['stage']]))}")
    salt = FAMILIES[family].get("seed_salt")
    if salt is not None:
        for group, entry in out.items():
            for replicate, seed in entry["seeds"].items():
                if seed_for(salt, group, replicate) != seed:
                    raise RuntimeError(f"{family} {group} replicate {replicate}: stored seed {seed} is not "
                                       f"seed_for({salt!r}, {group!r}, {replicate})")
    return out


def replicate_seed(family: str, template: dict, group: str, replicate: int) -> int:
    """The stored seed, else sqdlab's seed for that replicate (templates() checks the salt against every stored seed)."""
    if replicate in template["seeds"]:
        return template["seeds"][replicate]
    salt = FAMILIES[family].get("seed_salt")
    if salt is None:
        raise RuntimeError(f"{family} {group}: no stored seed for replicate {replicate} and no seed_salt to derive one")
    return seed_for(salt, group, replicate)


@dataclass
class Job:
    name: str
    argv: List[str]
    log: Path
    memory_gb: float
    after: List[str] = field(default_factory=list)
    done_marker: Optional[Path] = None


FERMI_IN_ANY_FRAME = False    # main(): --fermi-level-distance-in-any-frame


def order_flags(rule: str, seed: Optional[int]) -> List[str]:
    if rule == DEFAULT_ORDER:
        return []
    flags = ["--ucsf-pair-excitation-order", rule]
    if seed is not None:
        flags += ["--ucsf-pair-excitation-order-seed", str(seed)]
    if rule == "fermi_level_distance" and FERMI_IN_ANY_FRAME:
        flags += ["--fermi-level-distance-in-any-frame"]
    return flags


def jobs_for_arm(family: str, cap: str, rule: str, seed: Optional[int], replicates: List[int], stages: List[str],
                 warmup_parallel: int, shots_override: Optional[List[int]] = None) -> List[Job]:
    """``shots_override``: a budget list other than the family's (its jobs and logs get a shots tag, so a later call with the
    full list is a new job; the sweep driver resumes per cell, so it runs only the budgets not yet done)."""
    spec = FAMILIES[family]
    tag = "" if shots_override is None else "__shots" + "-".join(f"{s:.0e}".replace("+0", "") for s in shots_override)
    arm = arm_name(family, cap, rule, seed)
    cache_dir = str(DATA / spec["cache"])
    out = []
    for group, template in templates(family, cap).items():
        if group not in spec["groups"]:
            continue
        sample = portable(template["sample"])
        for flag in spec.get("drop_flags", []):
            sample = set_flag(sample, flag, None)
        for flag, value in spec.get("set_flags", {}).items():
            sample = set_flag(sample, flag, value)
        sample = set_flag(sample, CAP_FLAG, None if cap == "quarter_pi" else cap)
        sample = set_flag(sample, "--cache-dir", cache_dir)
        warm_name = f"warmup::{arm}::{group}"
        if "warmup" in stages:
            warm = [PYTHON, DRIVER]
            for flag in WARMUP_FLAGS:
                if flag_value(sample, flag) is not None:
                    warm += [flag, flag_value(sample, flag)]
            warm += ["--adaptive-sampling", "false", "--shots", str(min(spec["shots"])), "--enforce-spin-symmetry", "false",
                     "--per-state-seeding", "false", "--rotate-orbitals", "false", "--sample-only", "--cache-dir", cache_dir,
                     "--output-dir", str(DATA / "warmups" / arm / group), "--seed", "42", "--match-seed", "--n-jobs", "1",
                     "--nparal", str(warmup_parallel)] + order_flags(rule, seed)
            out.append(Job(warm_name, ["/usr/bin/time", "-l"] + warm, DATA / "logs" / "warmups" / f"{arm}__{group}.log",
                           spec["memory_gb"]))
        for replicate in replicates:
            run_dir = DATA / "end_to_end" / arm / group / f"replicate_{replicate}" / "en"
            seed_of_run = str(replicate_seed(family, template, group, replicate))
            shots = spec["shots"] if shots_override is None else shots_override
            argv = set_flag(sample, "--shots", ",".join(str(s) for s in shots))
            argv = set_flag(argv, "--adaptive-n-rounds", "3")
            argv = set_flag(argv, "--output-dir", str(run_dir))
            argv = set_flag(argv, "--seed", seed_of_run) + order_flags(rule, seed)
            if "--export-subspace-ground-states" not in argv:
                argv.append("--export-subspace-ground-states")
            memory = spec.get("memory_gb_1e8", spec["memory_gb"]) if max(shots) >= 100000000 else spec["memory_gb"]
            sample_name = f"sample::{arm}::{group}::{replicate}{tag}"
            if "sample" in stages:
                out.append(Job(sample_name, ["/usr/bin/time", "-l"] + argv,
                               DATA / "logs" / "end_to_end" / f"{arm}__{group}__replicate_{replicate}{tag}__sample.log", memory,
                               after=[warm_name] if "warmup" in stages else []))
            if "pp" in stages:
                pp = portable(template["pp"])
                results = flag_value(pp, "--jsonl-dir").split("/")[-1]       # Results_<geometry>A_stretch / Results_unknown_stretch
                for flag in ("--jsonl-dir", "--sds-dir", "--output-dir"):
                    pp = set_flag(pp, flag, str(run_dir / results))
                pp = set_flag(pp, "--shots", ",".join(str(s) for s in shots))
                pp = set_flag(pp, "--seed", seed_of_run)
                if "--export-subspace-ground-states" not in pp:
                    pp.append("--export-subspace-ground-states")
                pp_memory = spec.get("memory_gb_pp", memory) if max(shots) < 100000000 else memory
                out.append(Job(f"pp::{arm}::{group}::{replicate}{tag}", ["/usr/bin/time", "-l"] + pp,
                               DATA / "logs" / "end_to_end" / f"{arm}__{group}__replicate_{replicate}{tag}__pp.log", pp_memory,
                               after=[sample_name] if "sample" in stages else []))
    return out


def available_memory_gb() -> float:
    text = subprocess.run(["vm_stat"], capture_output=True, text=True).stdout
    page = int(re.search(r"page size of (\d+) bytes", text).group(1))
    pages = sum(int(re.search(rf"{name}:\s+(\d+)", text).group(1))
                for name in ("Pages free", "Pages inactive", "Pages speculative", "Pages purgeable"))
    return pages * page / 2 ** 30


UNIT = {"B": 1, "K": 2 ** 10, "M": 2 ** 20, "G": 2 ** 30}


def process_memory_bytes() -> Dict[int, tuple]:
    """{pid: (ppid, memory bytes)} of every process, from top's MEM column (the footprint the owner reads, not ps RSS)."""
    text = subprocess.run(["top", "-l", "1", "-n", "10000", "-stats", "pid,ppid,mem"], capture_output=True, text=True).stdout
    out = {}
    for line in text.splitlines():
        m = re.match(r"\s*(\d+)\s+(\d+)\s+([\d.]+)([BKMG])\+?-?\s*$", line)
        if m:
            out[int(m.group(1))] = (int(m.group(2)), float(m.group(3)) * UNIT[m.group(4)])
    return out


def tree_memory_bytes(root: int, table: Dict[int, tuple]) -> float:
    children: Dict[int, List[int]] = {}
    for pid, (ppid, _) in table.items():
        children.setdefault(ppid, []).append(pid)
    total, stack = 0.0, [root]
    while stack:
        pid = stack.pop()
        total += table.get(pid, (0, 0.0))[1]
        stack.extend(children.get(pid, []))
    return total


def running_elsewhere(job: Job) -> bool:
    """A log without an exit line that was written to in the last ORPHAN_S: a job a killed runner left running."""
    return job.log.is_file() and not finished(job) and time.time() - job.log.stat().st_mtime < ORPHAN_S


def outputs_complete(job: Job) -> bool:
    """Every budget of a sampling or post-processing call recorded as a success in its results file (a job a killed runner left
    running has no exit line in its log, but its outputs say it finished)."""
    argv = job.argv
    if "--output-dir" not in argv or "--shots" not in argv or job.name.startswith("warmup::"):
        return False
    out = Path(argv[argv.index("--output-dir") + 1])
    shots = {int(s) for s in argv[argv.index("--shots") + 1].split(",")}
    read_only = job.name.startswith("pp::")
    files = list(out.glob("param_sweep_results*.jsonl")) + list(out.glob("Results_*/param_sweep_results*.jsonl"))
    done = set()
    for path in files:
        for line in path.read_text(errors="replace").splitlines():
            try:
                record = json.loads(line)
            except json.JSONDecodeError:
                continue
            config = record.get("config", {})
            if record.get("status") == "success" and bool(config.get("read_only")) == read_only:
                done.add(int(config.get("shots")))
    return shots <= done


def finished(job: Job) -> bool:
    if job.log.is_file() and "\n[runner] exit 0 " in job.log.read_text(errors="replace")[-4000:]:
        return True
    return outputs_complete(job)


def run_jobs(jobs: List[Job], max_parallel: int, reserve_gb: float, ledger: Path) -> int:
    by_name = {job.name: job for job in jobs}
    state = {job.name: ("done" if finished(job) else "elsewhere" if running_elsewhere(job) else "pending") for job in jobs}
    for job in jobs:
        if state[job.name] == "elsewhere":
            print(f"[runner] {job.name}: its log is being written by another process (no exit line, modified within "
                  f"{ORPHAN_S} s); not started here", flush=True)
    lock = threading.Lock()
    running: Dict[str, subprocess.Popen] = {}
    peak_tree_memory: Dict[str, float] = {}
    launched_at: Dict[str, float] = {}
    failures = 0

    def sample_memory():
        while True:
            time.sleep(30)
            with lock:
                roots = {name: process.pid for name, process in running.items()}
            if not roots:
                continue
            table = process_memory_bytes()
            for name, pid in roots.items():
                peak_tree_memory[name] = max(peak_tree_memory.get(name, 0.0), tree_memory_bytes(pid, table))
    threading.Thread(target=sample_memory, daemon=True).start()

    def record(entry):
        with lock, ledger.open("a") as handle:
            handle.write(json.dumps(entry) + "\n")

    def launch(job: Job):
        job.log.parent.mkdir(parents=True, exist_ok=True)
        handle = job.log.open("w")
        handle.write("[runner] " + " ".join(job.argv) + "\n"); handle.flush()
        start = time.time()
        process = subprocess.Popen(job.argv, cwd=ROOT, stdout=handle, stderr=subprocess.STDOUT)
        running[job.name] = process
        launched_at[job.name] = start

        def wait():
            nonlocal failures
            code = process.wait()
            seconds = time.time() - start
            handle.write(f"\n[runner] exit {code} after {seconds:.0f} s\n"); handle.close()
            text = job.log.read_text(errors="replace")
            peak = re.findall(r"(\d+)\s+peak memory footprint", text)
            record(dict(job=job.name, exit=code, wall_s=round(seconds, 1), peak_memory_footprint_bytes=int(peak[-1]) if peak else None,
                        # the whole process tree (driver and main.py), top's MEM sampled every 30 s
                        peak_tree_memory_GB=round(peak_tree_memory.get(job.name, 0.0) / 2 ** 30, 2),
                        end=time.strftime("%Y-%m-%dT%H:%M:%S")))
            with lock:
                state[job.name] = "done" if code == 0 else "failed"
                failures += code != 0
                running.pop(job.name, None)
        threading.Thread(target=wait, daemon=True).start()

    while True:
        with lock:
            pending = [j for j in jobs if state[j.name] == "pending"]
            n_running = len(running)
        with lock:
            for name in [n for n, st in state.items() if st == "elsewhere"]:
                if finished(by_name[name]):
                    state[name] = "done"
                elif not running_elsewhere(by_name[name]):
                    state[name] = "failed"
            n_elsewhere = sum(st == "elsewhere" for st in state.values())
        if not pending and n_running == 0 and n_elsewhere == 0:
            break
        launched = False
        for job in pending:
            with lock:
                blocked = any(state.get(dep) in ("pending", "running", "elsewhere") for dep in job.after if dep in by_name)
                failed_dep = any(state.get(dep) == "failed" for dep in job.after if dep in by_name)
                if failed_dep:
                    state[job.name] = "failed"; continue
                n_elsewhere_now = sum(st == "elsewhere" for st in state.values())      # orphans of a killed runner count too
                if blocked or len(running) + n_elsewhere_now >= max_parallel:
                    continue
            # jobs launched in the last RAMP_S have not grown yet: their estimates (less what they already hold) are reserved
            with lock:
                ramping = sum(max(0.0, by_name[name].memory_gb - peak_tree_memory.get(name, 0.0) / 2 ** 30)
                              for name, started in launched_at.items() if name in running and time.time() - started < RAMP_S)
            if available_memory_gb() - ramping < job.memory_gb + reserve_gb and (running or n_elsewhere_now):
                continue
            if finished(job) or running_elsewhere(job):      # another runner got to it since this one started
                with lock:
                    state[job.name] = "done" if finished(job) else "elsewhere"
                continue
            with lock:
                state[job.name] = "running"
            launch(job)
            launched = True
            time.sleep(2)
        time.sleep(1 if launched else 10)
    return failures


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--families", nargs="+", required=True, choices=list(FAMILIES))
    parser.add_argument("--caps", nargs="+", required=True, choices=["quarter_pi", "fifth_pi"])
    parser.add_argument("--rules", nargs="+", required=True)
    parser.add_argument("--random-seeds", nargs="*", type=int, default=[1, 2, 3, 4, 5])
    parser.add_argument("--stages", nargs="+", default=["warmup", "sample", "pp"], choices=["warmup", "sample", "pp"])
    parser.add_argument("--replicates", nargs="+", type=int, default=[1, 2, 3])
    parser.add_argument("--groups", nargs="*", default=None)
    parser.add_argument("--shots", nargs="*", type=int, default=None,
                        help="budgets instead of the family's (e.g. 14o at 1e5-1e7 first, 1e8 later)")
    parser.add_argument("--max-parallel", type=int, default=12)
    parser.add_argument("--warmup-parallel", type=int, default=1, help="--nparal of each warm-up")
    parser.add_argument("--memory-reserve-gb", type=float, default=3.0)
    parser.add_argument("--fermi-level-distance-in-any-frame", action="store_true",
                        help="run fermi_level_distance on Fe2S2 too, as an orbital-index distance (its CASSCF frame is not "
                             "energy-ordered; owner's test, 2026-11-16). Off by default: Fe2S2 is skipped for that order")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    global FERMI_IN_ANY_FRAME
    FERMI_IN_ANY_FRAME = args.fermi_level_distance_in_any_frame
    jobs = []
    for family in args.families:
        for cap in args.caps:
            if family.startswith("n2_14o") is False and (family, cap) not in STORED:
                raise SystemExit(f"no stored R0 headline record for {family} at {cap}")
            for rule in args.rules:
                if rule == "fermi_level_distance" and family.startswith("fe2s2") and not FERMI_IN_ANY_FRAME:
                    continue          # HF frame only (owner, handoff Sec. 4), unless --fermi-level-distance-in-any-frame
                for seed in (args.random_seeds if rule == "uniform_random" else [None]):
                    jobs += jobs_for_arm(family, cap, rule, seed, args.replicates, args.stages, args.warmup_parallel,
                                         args.shots)
    if args.groups:
        jobs = [j for j in jobs if j.name.split("::")[2] in args.groups]
    print(f"{len(jobs)} jobs ({sum(finished(j) for j in jobs)} already done)", flush=True)
    if args.dry_run:
        for job in jobs:
            print(job.name, "after", job.after, "|", " ".join(job.argv[2:])[:600])
        return
    ledger = DATA / "logs" / "jobs.jsonl"
    ledger.parent.mkdir(parents=True, exist_ok=True)
    failures = run_jobs(jobs, args.max_parallel, args.memory_reserve_gb, ledger)
    print(f"done; {failures} failed", flush=True)
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
