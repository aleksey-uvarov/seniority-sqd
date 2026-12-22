"""Keep cores and memory busy with a queue of sweep units: one unit is ``python -m sqdlab.sweep <study> <experiment>
--replicates <r> [--only <group>]``, and the units of one experiment run one at a time (the sweep lock).

    python -m sqdlab.scheduler queue <folder> <study> --priority P --gb-per-process G [--split-groups] [--experiments S ...]
                                     [--regenerate-extended-cut]
    python -m sqdlab.scheduler run <folder> --reserved-gb R --attempts A

A unit starts when its processes fit the free cores and its expected peak fits both the memory budget (the machine's memory
less ``--reserved-gb`` less the expected peaks of the running units) and the memory available now (less what the running units
have still to grow); nothing starts while swap grows or a main.py is paused. A unit's expected peak is its queued one, or the
largest seen in a unit of the same experiment and group. A unit is done only when its sweep exits 0. A
failed or interrupted unit starts again, up to ``--attempts`` in all: a rerun runs only the cells without a success row
(ledger O-73). Touch <folder>/STOP to start nothing new; the scheduler exits once its units have ended.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from typing import Any, Protocol

from .layout import REPO_ROOT

CYCLE_S = 60                  # also the gap between two starts: a started unit's memory needs time to show
LOG_EVERY_S = 300
SWAP_GROWTH_GB = 1.0          # swap grown by more over the last 10 min: start nothing
AVAILABLE_MEMORY_HEADROOM_GB = 2.0      # kept free beyond a starting unit's expected peak
# the exit code lands in a file, so a scheduler restarted while the unit runs still learns it
EXIT_CODE_WRAPPER = 'exit_file=$1; shift; "$@"; code=$?; echo $code > "$exit_file"; exit $code'


@dataclass(frozen=True)
class Process:
    pid: int
    group: int
    state: str
    command: str


class Machine(Protocol):
    """What the scheduler measures; one implementation per platform (a cluster node is another)."""
    def total_gb(self) -> float: ...
    def available_gb(self) -> float: ...
    def swap_used_gb(self) -> float: ...
    def processes(self) -> list[Process]: ...
    def footprints_gb(self, pids: set[int]) -> dict[int, float]: ...
    def keep_awake(self) -> None: ...


class MacOS:
    """macOS gauges: vm_stat, sysctl's swap, top's MEM (compressed pages included; ps RSS and memory_pressure's free share mislead)."""
    def total_gb(self) -> float:
        return int(_output("sysctl", "-n", "hw.memsize")) / 2**30

    def available_gb(self) -> float:
        """Activity Monitor's total less app memory, wired and compressed memory: file cache counts as available."""
        text = _output("vm_stat")
        pages = {k: int(v) for k, v in re.findall(r'^"?([^:"]+)"?:\s+(\d+)\.', text, re.M)}
        used = pages["Anonymous pages"] - pages["Pages purgeable"] + pages["Pages wired down"] + pages["Pages occupied by compressor"]
        return self.total_gb() - used * int(re.search(r"page size of (\d+) bytes", text)[1]) / 2**30

    def swap_used_gb(self) -> float:
        return float(re.search(r"used = ([\d.]+)M", _output("sysctl", "-n", "vm.swapusage"))[1]) / 1024

    def processes(self) -> list[Process]:
        found = []
        for line in _output("ps", "-axo", "pid=,pgid=,state=,command=").splitlines():
            fields = line.split(None, 3)
            if len(fields) == 4:
                found.append(Process(int(fields[0]), int(fields[1]), fields[2], fields[3]))
        return found

    def footprints_gb(self, pids: set[int]) -> dict[int, float]:
        if not pids:
            return {}
        units = {"K": 2**-20, "M": 2**-10, "G": 1.0}
        found = {}
        for line in _output("top", "-l", "1", "-stats", "pid,mem").splitlines():
            match = re.fullmatch(r"\s*(\d+)\s+([\d.]+)([KMG])\+?-?\s*", line)
            if match and int(match[1]) in pids:
                found[int(match[1])] = float(match[2]) * units[match[3]]
        return found

    def keep_awake(self) -> None:
        subprocess.Popen(["caffeinate", "-is", "-w", str(os.getpid())])


def _output(*argv: str) -> str:
    return subprocess.run(argv, capture_output=True, text=True, check=True).stdout


def machine_of_this_platform() -> Machine:
    if sys.platform == "darwin":
        return MacOS()
    raise SystemExit(f"no Machine for {sys.platform} yet: add one to sqdlab/scheduler.py")


def unit_file(folder: Path, uid: str, suffix: str) -> Path:
    """A unit's file under units/; long ids are cut and hashed (macOS allows 255 bytes per name)."""
    name = uid.replace("|", "__").replace("/", "_")
    if len(name) > 200:
        name = f"{name[:120]}__{hashlib.sha1(uid.encode()).hexdigest()[:12]}__{name[-60:]}"
    return folder / "units" / f"{name}{suffix}"


def read_json(path: Path, default: Any) -> Any:
    return json.loads(path.read_text()) if path.exists() else default


def write_json_atomically(path: Path, value: Any) -> None:
    partial = path.with_name(path.name + ".writing")
    partial.write_text(json.dumps(value, indent=1))
    os.replace(partial, path)


def queued_units(folder: Path) -> list[dict[str, Any]]:
    return [json.loads(line) for line in (folder / "queue.jsonl").open()]


# ── queue ────────────────────────────────────────────────────────────────────

def jobs_of(argv: tuple[str, ...]) -> int:
    """The --n-jobs of a driver call: the main.py processes it runs at once."""
    return int(argv[argv.index("--n-jobs") + 1]) if "--n-jobs" in argv else 1


def units_of_study(study_path: str, priority: int, gb_per_process: float, experiment_substrings: list[str],
                   split_groups: bool, regenerate_extended_cut: bool) -> list[dict[str, Any]]:
    """One unit per (experiment, replicate[, group]); refused unless the units' calls make each experiment's whole plan.
    Experiments with extended_cut = true are queued only when regenerate_extended_cut."""
    from .config import load_study
    from .sweep import plan
    study = load_study(study_path)
    units = []
    for name, exp in study.experiments.items():
        if not exp.generate or (experiment_substrings and not any(s in name for s in experiment_substrings)):
            continue
        if exp.extended_cut and not regenerate_extended_cut:
            print(f"skipping {name} (extended_cut = true)", file=sys.stderr)
            continue
        whole = {c.argv for c in plan(study, exp) if c.stage in ("sample", "pp")}
        pieces = set()
        for replicate in exp.replicates:
            for group in [g.name for g in exp.groups] if split_groups else [None]:
                calls = plan(study, exp, replicates=[replicate], only=[group] if group else None)
                pieces |= {c.argv for c in calls if c.stage in ("sample", "pp")}
                processes = max(sum(jobs_of(c.argv) for c in calls if c.stage == stage) for stage in ("sample", "pp"))
                units.append({"id": f"{study.name}|{name}|{replicate}" + (f"|{group}" if group else ""), "study": study_path,
                              "experiment": name, "lock": exp.path, "replicate": replicate, "only": group,
                              "priority": priority, "processes": processes, "peak_gb": round(processes * gb_per_process, 2)})
        if pieces != whole:
            raise SystemExit(f"units of {name} do not make its whole plan ({len(pieces)} vs {len(whole)} calls)")
    return units


def append_to_queue(folder: Path, units: list[dict[str, Any]]) -> int:
    folder.mkdir(parents=True, exist_ok=True)
    queued = {u["id"] for u in queued_units(folder)} if (folder / "queue.jsonl").exists() else set()
    new = [u for u in units if u["id"] not in queued]
    with (folder / "queue.jsonl").open("a") as fh:
        for unit in new:
            fh.write(json.dumps(unit) + "\n")
    return len(new)


# ── run ──────────────────────────────────────────────────────────────────────

class Scheduler:
    """The queue, the state of every started unit (state.json) and the rules that start the next one."""
    def __init__(self, folder: Path, machine: Machine, reserved_gb: float, attempts: int) -> None:
        self.folder, self.machine, self.reserved_gb, self.attempts = folder, machine, reserved_gb, attempts
        self.state: dict[str, dict[str, Any]] = read_json(folder / "state.json", {})
        self.children: dict[str, subprocess.Popen] = {}
        self.swap_history: list[tuple[float, float]] = []
        self.last_start = self.last_log = 0.0
        (folder / "units").mkdir(exist_ok=True)

    def log(self, message: str) -> None:
        with (self.folder / "scheduler.log").open("a") as fh:
            fh.write(f"{datetime.now():%F %T} {message}\n")

    def running(self) -> list[str]:
        return [uid for uid, s in self.state.items() if s["status"] == "running"]

    def processes_of_units(self, processes: list[Process]) -> dict[str, list[Process]]:
        """Each running unit's live processes: its sweep's group, and the groups of the drivers writing its folder (they
        outlive a killed sweep)."""
        alive = [p for p in processes if "Z" not in p.state]
        found = {}
        for uid in self.running():
            leader, folder = self.state[uid]["pid"], f"{REPO_ROOT / self.state[uid]['lock']}/"
            driver_groups = {p.group for p in alive if folder in p.command}
            found[uid] = [p for p in alive if p.group in driver_groups or (p.group == leader and "sqdlab" in p.command)]
        return found

    def expected_peak_gb(self, unit: dict[str, Any]) -> float:
        """The queued peak, or more if an earlier unit of the same experiment and group was seen above it."""
        seen = [s.get("peak_seen_gb", 0.0) for uid, s in self.state.items()
                if s.get("experiment") == unit["experiment"] and s.get("only") == unit.get("only")]
        return max([unit["peak_gb"], *seen])

    def end_unit(self, uid: str) -> None:
        """Record how a unit's attempt ended; done only on a recorded exit code 0, else started again while attempts remain."""
        s = self.state[uid]
        exit_file = Path(s["exit_file"]) if s.get("exit_file") else None
        code = exit_file.read_text().strip() if exit_file is not None and exit_file.exists() else None
        s["end"] = f"{datetime.now():%F %T}"
        s["exit"] = code if code is not None else "none: interrupted"
        if code == "0":
            s["status"] = "done"
        else:
            s["status"] = "waiting" if s.get("attempts", 1) < self.attempts else "failed"
        self.log(f"{s['status']} (exit {s['exit']}, attempt {s.get('attempts', 1)} of {self.attempts}): {uid}")

    def start(self, unit: dict[str, Any]) -> None:
        uid = unit["id"]
        attempt = self.state.get(uid, {}).get("attempts", 0) + 1
        exit_file = unit_file(self.folder, uid, f".attempt{attempt}.exit")
        exit_file.unlink(missing_ok=True)
        only = ["--only", unit["only"]] if unit.get("only") else []
        argv = ["/bin/sh", "-c", EXIT_CODE_WRAPPER, "sqdlab-unit", str(exit_file), sys.executable, "-m", "sqdlab.sweep",
                unit["study"], unit["experiment"], "--replicates", str(unit["replicate"]), *only]
        with unit_file(self.folder, uid, f".attempt{attempt}.log").open("w") as out:
            proc = subprocess.Popen(argv, cwd=REPO_ROOT, stdout=out, stderr=subprocess.STDOUT, start_new_session=True)
        self.children[uid] = proc
        self.state[uid] = {**self.state.get(uid, {}), "status": "running", "pid": proc.pid, "lock": unit["lock"],
                           "experiment": unit["experiment"], "only": unit.get("only"), "attempts": attempt,
                           "exit_file": str(exit_file), "start": f"{datetime.now():%F %T}"}
        self.last_start = time.time()

    def cycle(self) -> bool:
        """One pass: end the units whose processes are gone, measure, start what fits. False once nothing is left to do."""
        now = time.time()
        for proc in self.children.values():
            proc.poll()                                      # reaps an exited child, which ps would list as a zombie
        processes = self.machine.processes()
        of_unit = self.processes_of_units(processes)
        for uid, procs in of_unit.items():
            if not procs:
                self.children.pop(uid, None)
                self.end_unit(uid)
        footprints = self.machine.footprints_gb({p.pid for procs in of_unit.values() for p in procs})
        now_gb = {uid: sum(footprints.get(p.pid, 0.0) for p in procs) for uid, procs in of_unit.items() if procs}
        queue = {u["id"]: u for u in queued_units(self.folder)}
        for uid, gb in now_gb.items():
            self.state[uid]["peak_seen_gb"] = round(max(self.state[uid].get("peak_seen_gb", 0.0), gb), 2)
        running = self.running()
        expected = {uid: max(self.expected_peak_gb(queue[uid]) if uid in queue else 0.0, self.state[uid].get("peak_seen_gb", 0.0))
                    for uid in running}
        budget_left = self.machine.total_gb() - self.reserved_gb - sum(expected.values())
        available = self.machine.available_gb()
        available_left = (available - AVAILABLE_MEMORY_HEADROOM_GB
                          - sum(max(0.0, expected[uid] - now_gb.get(uid, 0.0)) for uid in running))
        cores_left = (os.cpu_count() or 8) - 1 - sum(queue[uid]["processes"] if uid in queue else 1 for uid in running)
        swap = self.machine.swap_used_gb()
        self.swap_history = [(t, g) for t, g in self.swap_history if now - t <= 600] + [(now, swap)]
        swap_growth = swap - min(g for _, g in self.swap_history)
        paused = sum("T" in p.state for p in processes if f"{REPO_ROOT}/main.py " in p.command)
        waiting = sorted((u for u in queue.values() if self.state.get(u["id"], {}).get("status", "waiting") == "waiting"),
                         key=lambda u: -u["priority"])
        commands = [p.command for p in processes]          # a sweep started by hand holds its folder too
        busy_locks = ({self.state[uid]["lock"] for uid in running}
                      | {u["lock"] for u in waiting if any(f"{REPO_ROOT / u['lock']}/" in c for c in commands)})
        if now - self.last_log >= LOG_EVERY_S:
            self.log(f"available {available:.1f} GB, swap {swap:.1f} GB (+{swap_growth:.1f} in 10 min), {paused} paused; "
                     f"{len(running)} running, expected {sum(expected.values()):.1f} GB, now {sum(now_gb.values()):.1f} GB; "
                     f"budget left {budget_left:.1f} GB, available left {available_left:.1f} GB, {cores_left} cores left; "
                     f"{len(waiting)} waiting")
            self.last_log = now
        stop = (self.folder / "STOP").exists()
        if not running and (stop or not waiting):
            self.log("STOP file and nothing running: exit" if stop else "nothing waiting and nothing running: exit")
            return False
        pressure = swap_growth > SWAP_GROWTH_GB or paused > 0
        if not stop and now - self.last_start >= CYCLE_S:
            held_gb = 0.0                                    # kept for the first unit memory holds back: no starvation
            for unit in waiting:
                if unit["lock"] in busy_locks:
                    continue
                peak = self.expected_peak_gb(unit)
                fits = (not pressure and unit["processes"] <= cores_left and peak <= min(budget_left, available_left) - held_gb)
                if fits or not running:
                    self.start(unit)
                    self.log(f"start pid {self.children[unit['id']].pid} (attempt {self.state[unit['id']]['attempts']}, "
                             f"{unit['processes']} processes, expected {peak:.1f} GB; budget left {budget_left:.1f} GB, "
                             f"available left {available_left:.1f} GB): {unit['id']}")
                    break
                if not held_gb:
                    held_gb = peak
        return True


def run(folder: Path, reserved_gb: float, attempts: int) -> None:
    pid_file = folder / "scheduler.pid"
    if pid_file.exists():
        other = pid_file.read_text().strip()
        command = subprocess.run(["ps", "-o", "command=", "-p", other], capture_output=True, text=True).stdout
        if "scheduler" in command:
            raise SystemExit(f"scheduler pid {other} still runs {folder}: stop it first (its units keep running)")
    machine = machine_of_this_platform()
    machine.keep_awake()
    scheduler = Scheduler(folder, machine, reserved_gb, attempts)
    scheduler.log(f"start: pid {os.getpid()}, {machine.total_gb():.0f} GB, {reserved_gb} GB reserved, {attempts} attempts, "
                  f"{len(scheduler.running())} units of a previous scheduler still recorded as running")
    (folder / "scheduler.pid").write_text(str(os.getpid()))
    while True:
        more = scheduler.cycle()
        write_json_atomically(folder / "state.json", scheduler.state)
        if not more:
            break
        time.sleep(CYCLE_S)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    queue = commands.add_parser("queue", help="append a study's units to <folder>/queue.jsonl")
    queue.add_argument("folder", type=Path)
    queue.add_argument("study")
    queue.add_argument("--priority", type=int, required=True, help="higher starts first")
    queue.add_argument("--gb-per-process", type=float, required=True, help="expected peak of one main.py, GB")
    queue.add_argument("--split-groups", action="store_true", help="one unit per group (bond length) too")
    queue.add_argument("--experiments", nargs="*", default=[], help="only experiments whose name holds one of these")
    queue.add_argument("--regenerate-extended-cut", action="store_true",
                       help="also queue experiments with extended_cut = true")
    start = commands.add_parser("run", help="run <folder>/queue.jsonl")
    start.add_argument("folder", type=Path)
    start.add_argument("--reserved-gb", type=float, required=True, help="memory left to the system and other programs, GB")
    start.add_argument("--attempts", type=int, required=True, help="starts of one unit at most, the first included")
    args = parser.parse_args(argv)
    if args.command == "queue":
        units = units_of_study(args.study, args.priority, args.gb_per_process, args.experiments, args.split_groups,
                               args.regenerate_extended_cut)
        print(f"appended {append_to_queue(args.folder, units)} of {len(units)} units")
    else:
        run(args.folder.resolve(), args.reserved_gb, args.attempts)


if __name__ == "__main__":
    main()
