"""Ends each main.py of a cluster job after a whole round, before the wall time or the node's memory would cut it mid-round.

main.py writes its outputs only when its rounds end, so a kill (SLURM's time limit, the kernel's OOM killer) loses every round.
This guard writes the round in progress into a run's --file_that_stops_the_rounds instead; main.py then ends after that round with
every output written (stop_reason stop_file), and a later job resumes it (--resume_after_the_rounds_in_round_psi0_file).

It reads each run's stdout as main.py prints it (PYTHONUNBUFFERED=1): "-- round N" starts a round, "(N total)" is the bag after
sampling, "E0 = ... Ha" ends a solved round, "E0 = ... Ha (saved)" a replayed one. Every --poll_seconds, two rules:
  wall time  the round in progress and the next one, each predicted at ROUND_TIME_GROWTH x the round before, would end later than
             the deadline less --margin_seconds;
  memory     the next round's predicted peak resident memory of every run that goes on, summed, exceeds --memory_fraction of the
             node's memory. A run is stopped only once its current bag is known; the largest predicted peak is stopped first.
A peak is predicted from the run's last solved round: its peak without the kept residual couplings (stderr "[RESIDUAL] couplings
kept ... GiB"), plus a per-determinant slope over the determinants added, plus the couplings at their full budget.
Each solved round's seconds, bag, peak resident memory and kept couplings go to <cell>/round_times.tsv, read by later jobs.
"""
from __future__ import annotations

import argparse
import os
import re
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

# A round's time over the round before's: a cautious guess; the laptop's swap-bound rounds (x1.4 to x16) do not transfer.
ROUND_TIME_GROWTH = 2.5
# Prior for a run's first round when no earlier round of the cell was timed.
FIRST_ROUND_SECONDS = 1800.0
# Next bag ratio = last bag ratio ** 0.6; the laptop's ratios 125, 13.7, 3.35, 1.75, 1.23 follow roughly ** 0.5.
BAG_RATIO_DECAY = 0.6
# Least peak resident bytes per added bag determinant; laptop 15.7-16.3 kB per determinant at 2.5-3.1M, no couplings kept.
BYTES_PER_DETERMINANT_FLOOR = 16e3

ROUND_START = re.compile(r"-- round (\d+)(?:/\d+)?(?: \[started_epoch=([\d.]+)\])?")
BAG = re.compile(r"\((\d+) total\)")
ROUND_END = re.compile(r"E0 = (-?\d+\.\d+) Ha( \(saved\))?")
RUN_ENDS = re.compile(r"run ends after round (\d+): (\w+)")
KEPT_COUPLINGS = re.compile(r"\[RESIDUAL\] couplings kept for \d+ of \d+ bag determinants: ([\d.]+) GiB")
PAGE_BYTES = os.sysconf("SC_PAGE_SIZE")


@dataclass
class Cell:
    """One main.py process of the job, its stdout, stderr and stop file."""
    directory: Path
    pid: int
    stdout: Path
    stderr: Path
    stop_file: Path
    offset: int = 0
    stderr_offset: int = 0
    kept_couplings_bytes: int = 0
    round_in_progress: int = 0
    round_started: float = field(default_factory=time.time)
    bags: Dict[int, int] = field(default_factory=dict)
    peak_resident_bytes: int = 0
    stopped_after_round: Optional[int] = None
    ended: bool = False
    # (round, seconds, bag, peak resident bytes, kept coupling bytes) of every round of this cell solved in any job
    solved: List[tuple] = field(default_factory=list)

    def __post_init__(self) -> None:
        record = self.directory / "round_times.tsv"
        if record.is_file():
            for line in record.read_text().splitlines()[1:]:
                part, round_, seconds, bag, peak, kept = line.split("\t")
                self.solved.append((int(round_), float(seconds), int(bag), int(peak), int(kept)))

    def last_round_seconds(self) -> float:
        # Older polling records can contain zero seconds for a whole sub-poll round.
        return self.solved[-1][1] if self.solved and self.solved[-1][1] > 0 else FIRST_ROUND_SECONDS

    def predicted_peak_bytes(self, bag: int, couplings_budget_bytes: float) -> float:
        """Peak at ``bag``: the last measured peak without kept couplings, a slope over the added determinants, the full budget."""
        measured = [(row[2], row[3] - row[4]) for row in self.solved if row[2] > 0 and row[3] > 0]
        if not measured:
            return BYTES_PER_DETERMINANT_FLOOR * bag + couplings_budget_bytes
        last_bag, last_rest = measured[-1]
        slope = BYTES_PER_DETERMINANT_FLOOR
        if len(measured) >= 2 and last_bag > measured[-2][0]:
            slope = max(slope, (last_rest - measured[-2][1]) / (last_bag - measured[-2][0]))
        return last_rest + slope * max(bag - last_bag, 0) + couplings_budget_bytes

    def predicted_next_bag(self) -> Optional[int]:
        """The bag one round after the last known one: the last ratio damped by BAG_RATIO_DECAY."""
        known = sorted(self.bags)
        if len(known) < 2:
            return None
        last, before = self.bags[known[-1]], self.bags[known[-2]]
        return int(last * (last / before) ** BAG_RATIO_DECAY)


def parents_of_processes() -> Dict[int, int]:
    """Parent pid of every process, from /proc."""
    parents: Dict[int, int] = {}
    for entry in os.listdir("/proc"):
        if entry.isdigit():
            try:
                stat = Path(f"/proc/{entry}/stat").read_text()
                parents[int(entry)] = int(stat.rsplit(")", 1)[1].split()[1])
            except (OSError, IndexError, ValueError):
                continue
    return parents


def resident_bytes_of_tree(root: int, parents: Dict[int, int]) -> int:
    """Resident memory of a process and all its descendants (loky workers), from /proc."""
    tree, frontier = {root}, [root]
    while frontier:
        parent = frontier.pop()
        children = [pid for pid, ppid in parents.items() if ppid == parent and pid not in tree]
        tree.update(children)
        frontier.extend(children)
    total = 0
    for pid in tree:
        try:
            total += int(Path(f"/proc/{pid}/statm").read_text().split()[1]) * PAGE_BYTES
        except (OSError, IndexError, ValueError):
            continue
    return total


def node_memory_bytes() -> int:
    """The node's MemTotal, or less when this process's cgroup v2 or one of its parents sets a smaller memory.max."""
    total = next(int(line.split()[1]) * 1024 for line in Path("/proc/meminfo").read_text().splitlines()
                 if line.startswith("MemTotal:"))
    cgroup = Path("/proc/self/cgroup").read_text().strip().split("::")[-1]
    directory = Path("/sys/fs/cgroup") / cgroup.lstrip("/")
    while directory != Path("/sys/fs/cgroup").parent:
        limit = directory / "memory.max"
        if limit.is_file() and limit.read_text().strip().isdigit():
            total = min(total, int(limit.read_text().strip()))
        directory = directory.parent
    return total


def log(message: str) -> None:
    print(f"{time.strftime('%F %T')} {message}", flush=True)


def write_stop_file(cell: Cell, reason: str, detail: str) -> None:
    """Stop after the round in progress: its number in the stop file, written whole, and the reason beside it."""
    temporary = cell.stop_file.with_suffix(".tmp")
    temporary.write_text(f"{cell.round_in_progress}\n")
    os.replace(temporary, cell.stop_file)
    (cell.directory / "stopped_by_guard").write_text(f"{reason} after round {cell.round_in_progress}: {detail}\n")
    cell.stopped_after_round = cell.round_in_progress
    log(f"{cell.directory.name}: stop after round {cell.round_in_progress} ({reason}: {detail})")


def complete_lines_since(path: Path, offset: int) -> tuple:
    """The whole lines written to ``path`` past byte ``offset``, and the offset after them."""
    if not path.is_file():
        return [], offset
    with path.open("rb") as handle:
        handle.seek(offset)
        data = handle.read()
    complete = data.rfind(b"\n") + 1
    return data[:complete].decode(errors="replace").splitlines(), offset + complete


def read_new_lines(cell: Cell, part: str, now: float, resident_bytes: int = 0, poll_seconds: float = 60.0) -> None:
    """Advance a cell through the stdout and stderr printed since the last poll; time and record each solved round."""
    cell.peak_resident_bytes = max(cell.peak_resident_bytes, resident_bytes)
    stderr_lines, cell.stderr_offset = complete_lines_since(cell.stderr, cell.stderr_offset)
    for line in stderr_lines:
        for match in KEPT_COUPLINGS.finditer(line):
            cell.kept_couplings_bytes = int(float(match.group(1)) * 2**30)
    lines, cell.offset = complete_lines_since(cell.stdout, cell.offset)
    for line in lines:
        for match in ROUND_START.finditer(line):
            cell.round_in_progress = int(match.group(1))
            # Timestamped starts include admission time, even when several events arrive in one poll.
            # For old stdout, use the previous poll as a conservative start instead of recording zero.
            cell.round_started = float(match.group(2)) if match.group(2) else now - poll_seconds
            cell.peak_resident_bytes = resident_bytes
        for match in BAG.finditer(line):
            cell.bags[cell.round_in_progress] = int(match.group(1))
        for match in ROUND_END.finditer(line):
            if match.group(2):
                continue
            row = (cell.round_in_progress, now - cell.round_started, cell.bags.get(cell.round_in_progress, 0),
                   cell.peak_resident_bytes, cell.kept_couplings_bytes)
            cell.solved.append(row)
            record = cell.directory / "round_times.tsv"
            if not record.is_file():
                record.write_text("part\tround\tseconds\tbag\tpeak_resident_bytes\tkept_coupling_bytes\n")
            with record.open("a") as out:
                out.write(f"{part}\t{row[0]}\t{row[1]:.6f}\t{row[2]}\t{row[3]}\t{row[4]}\n")
            log(f"{cell.directory.name}: round {row[0]} solved in {row[1] / 60:.0f} min, bag {row[2]:,}, "
                f"peak {row[3] / 2**30:.1f} GiB, couplings kept {row[4] / 2**30:.1f} GiB")
        if RUN_ENDS.search(line):
            cell.ended = True


def apply_wall_time_rule(cell: Cell, now: float, deadline: float, margin: float) -> None:
    """Stop after the round in progress when it and the next one, as predicted, would not both end before the deadline."""
    elapsed = now - cell.round_started
    this_round = max(ROUND_TIME_GROWTH * cell.last_round_seconds(), elapsed)
    next_round = ROUND_TIME_GROWTH * this_round
    predicted_end = cell.round_started + this_round + next_round
    if predicted_end > deadline - margin:
        write_stop_file(cell, "time", f"round {cell.round_in_progress + 1} predicted to end "
                                      f"{(predicted_end - deadline + margin) / 60:.0f} min past the deadline less the margin")


def apply_memory_rule(cells: List[Cell], budget: float, couplings_budget_bytes: float) -> None:
    """Stop the largest predicted next peaks, among runs whose current bag is known, until the sum fits the budget."""
    def predicted_peak(cell: Cell) -> float:
        """The coming peak: one round past the last known bag, or the current round's bag once a stopped run knows it."""
        next_bag = cell.predicted_next_bag()
        if next_bag is None:
            bag = cell.bags[max(cell.bags)] if cell.bags else 0
        elif cell.stopped_after_round is not None and cell.round_in_progress in cell.bags:
            bag = cell.bags[cell.round_in_progress]
        else:
            bag = next_bag
        return cell.predicted_peak_bytes(bag, couplings_budget_bytes)

    running = [cell for cell in cells if not cell.ended]
    peaks = {id(cell): predicted_peak(cell) for cell in running}
    while sum(peaks.values()) > budget:
        stoppable = [cell for cell in running if cell.stopped_after_round is None and cell.round_in_progress in cell.bags
                     and cell.predicted_next_bag() is not None]
        if not stoppable:
            log(f"memory: predicted {sum(peaks.values()) / 2**30:.0f} GiB > budget {budget / 2**30:.0f} GiB, nothing left to stop")
            return
        largest = max(stoppable, key=lambda cell: peaks[id(cell)])
        write_stop_file(largest, "memory", f"next round predicted at {peaks[id(largest)] / 2**30:.0f} GiB "
                                           f"(bag {largest.predicted_next_bag():,}), all runs {sum(peaks.values()) / 2**30:.0f} "
                                           f"GiB > budget {budget / 2**30:.0f} GiB")
        peaks[id(largest)] = predicted_peak(largest)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--deadline_epoch", type=float, required=True, help="The job's end, in seconds since the epoch.")
    parser.add_argument("--margin_seconds", type=float, default=3600.0,
                        help="Kept free before the deadline for the last round's outputs.")
    parser.add_argument("--memory_fraction", type=float, default=0.85, help="Share of the node's memory the runs may use.")
    parser.add_argument("--residual_couplings_kept_across_rounds_gib", type=float, required=True,
                        help="main.py's value: each run's kept couplings are counted at this size.")
    parser.add_argument("--poll_seconds", type=float, default=60.0)
    parser.add_argument("--part", required=True, help="This job's part label, written into round_times.tsv.")
    parser.add_argument("--memory_log", type=Path, required=True, help="CSV of node and per-run memory, one row per poll.")
    parser.add_argument("--cell", nargs=5, action="append", required=True,
                        metavar=("DIRECTORY", "PID", "STDOUT", "STDERR", "STOP_FILE"))
    args = parser.parse_args()

    cells = [Cell(Path(directory), int(pid), Path(stdout), Path(stderr), Path(stop_file))
             for directory, pid, stdout, stderr, stop_file in args.cell]
    couplings_budget_bytes = args.residual_couplings_kept_across_rounds_gib * 2**30
    budget = args.memory_fraction * node_memory_bytes()
    log(f"guarding {len(cells)} runs; deadline {time.strftime('%F %T', time.localtime(args.deadline_epoch))}, margin "
        f"{args.margin_seconds / 60:.0f} min, memory budget {budget / 2**30:.0f} GiB")
    if not args.memory_log.is_file():
        args.memory_log.write_text("time,mem_available_gib," + ",".join(f"{cell.directory.name}_gib" for cell in cells) + "\n")
    while not all(cell.ended or not Path(f"/proc/{cell.pid}").exists() for cell in cells):
        now = time.time()
        parents = parents_of_processes()
        resident: Dict[int, int] = {}
        for cell in cells:
            if cell.ended or not Path(f"/proc/{cell.pid}").exists():
                cell.ended = True
                continue
            resident[cell.pid] = resident_bytes_of_tree(cell.pid, parents)
            read_new_lines(cell, args.part, now, resident_bytes=resident[cell.pid], poll_seconds=args.poll_seconds)
            if cell.stopped_after_round is None and cell.round_in_progress > 0 and not cell.ended:
                apply_wall_time_rule(cell, now, args.deadline_epoch, args.margin_seconds)
        apply_memory_rule(cells, budget, couplings_budget_bytes)
        available = next(int(line.split()[1]) * 1024 for line in Path("/proc/meminfo").read_text().splitlines()
                         if line.startswith("MemAvailable:"))
        with args.memory_log.open("a") as out:
            out.write(time.strftime("%F %T") + f",{available / 2**30:.1f},"
                      + ",".join(f"{resident[cell.pid] / 2**30:.1f}" if cell.pid in resident else "" for cell in cells)
                      + "\n")
        time.sleep(args.poll_seconds)
    log("every run has ended")


if __name__ == "__main__":
    main()
