"""Data audit: what a study's sweep directories actually contain, before any statistics.

    python -m sqdlab.inventory studies/fe2s2.toml [--no-fci] [--no-legacy] [--experiments a,b]

Writes ``<output_dir>/inventory[_<subset>]/`` (runs, samples, ucj, issues, references and round_files CSV files, inventory.md),
swapped in whole, and prints the markdown report.
"""
from __future__ import annotations

import argparse
import fcntl
import os
import re
import shutil
import time
from collections import Counter
from datetime import datetime
from typing import TextIO
from collections.abc import Sequence
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

from .columns import CELL
from .config import Study, load_study
from .layout import REPO_ROOT, ROUND_FILE_KINDS, display_path, parse_round_file, walk_files
from .load import LoadReport, load_runs, load_ucj
from .references import SystemReference, attach_errors, study_references, variational_violations

SPIN_FLAG = 1e-3        # |<S^2>| above it: a high-spin state
ENERGY_TIE_HA = 1e-9    # energies within it are one energy


def md_table(df: pd.DataFrame, float_format: str = "{:.13g}") -> str:
    """``df`` as a Markdown table, missing values empty and pipes escaped."""
    if df.empty:
        return "_(none)_\n"

    def cell(value: object) -> str:
        if value is None or value is pd.NaT or (isinstance(value, float) and np.isnan(value)):
            return ""
        text = float_format.format(value) if isinstance(value, float) else str(value)
        return text.replace("|", r"\|").replace("\n", " ")

    header = "| " + " | ".join(map(str, df.columns)) + " |"
    rule = "|" + "|".join("---" for _ in df.columns) + "|"
    body = "\n".join("| " + " | ".join(cell(v) for v in row) + " |" for row in df.itertuples(index=False))
    return f"{header}\n{rule}\n{body}\n"


def _shots(values: pd.Series) -> str:
    """The distinct shot counts, comma-joined, powers of ten as 1eN."""
    vals = sorted({int(v) for v in values.dropna()})
    return ",".join(f"1e{int(np.log10(v))}" if v > 0 and 10 ** int(np.log10(v)) == v else str(v) for v in vals)


def _joined(values: pd.Series) -> str:
    """The distinct values, sorted and comma-joined."""
    return ",".join(sorted({str(v) for v in values.dropna()}))


def _tally(values: pd.Series) -> str:
    """Each distinct value with its count, as value:count."""
    return ",".join(f"{k}:{v}" for k, v in sorted(Counter(values).items()))


def reference_table(refs: dict[str, SystemReference]) -> pd.DataFrame:
    """The reference energy of every system and frame, with each frame's deviation from its system's."""
    rows = [{"system": name, "frame": "(external)", "E_ref": ref.energy} for name, ref in refs.items() if not ref.frames]
    rows += [{"system": name, "frame": frame, "E_ref": res.energy, "S2": res.s2,
              "dev_from_system_Ha": res.energy - ref.energy, "sha256": res.sha256[:12]}
             for name, ref in refs.items() for frame, res in ref.frames.items()]
    return pd.DataFrame(rows)


def coverage(runs: pd.DataFrame) -> pd.DataFrame:
    """Rows, replicates and shots per cell of the diagonalized runs, with the regime and stale counts when tagged."""
    legacy = {"regimes": ("regime", _tally), "stale_rows": ("stale", lambda s: int(s.ne("").sum()))}
    return (runs.groupby(["condition", "system", "frame", "method", "senset", "pp_rot"], dropna=False)
            .agg(rows=("E_before", "size"), replicates=("replicate", "nunique"), shots=("shots", _shots),
                 **{k: v for k, v in legacy.items() if v[0] in runs})
            .reset_index())


def stale_summary(runs: pd.DataFrame) -> pd.DataFrame:
    """Rows per experiment and stale tag."""
    tags = runs.assign(tag=runs["stale"].str.split(";")).explode("tag")
    tags = tags[tags["tag"].fillna("").ne("")]
    return tags.groupby(["condition", "tag"]).size().rename("rows").reset_index()


def zero_variance_cells(runs: pd.DataFrame) -> pd.DataFrame:
    """Replicated cells whose energies span at most ``ENERGY_TIE_HA``, grouped by shared energy, with a diagnosis.

    One dimension: the support saturated. Several with one energy: an exact eigenstate in every subspace (high-spin if <S^2> > 0)."""
    stats = runs.groupby(list(CELL), dropna=False).agg(
        n=("E_before", "size"), E=("E_before", "mean"), span=("E_before", lambda e: e.max() - e.min()),
        dim=("dim", "first"), S2=("S2", "mean")).reset_index()
    flat = stats[(stats["n"] > 1) & (stats["span"] <= ENERGY_TIE_HA)]
    columns = ["condition", "senset", "E", "cells", "shots", "methods", "dims", "mean_S2", "diagnosis"]
    if flat.empty:
        return pd.DataFrame(columns=columns)
    summary = flat.assign(E_key=flat["E"].round(8)).groupby(["condition", "E_key"]).agg(
        senset=("senset", _joined), E=("E", "first"), cells=("n", "size"), shots=("shots", _shots),
        methods=("method", _joined), n_dims=("dim", "nunique"),
        dims=("dim", lambda d: ",".join(f"{x:.0f}" for x in sorted(set(d.dropna())))),
        mean_S2=("S2", "mean")).reset_index()
    varies = summary["n_dims"].gt(1)
    spin = np.select([summary["mean_S2"].isna(), summary["mean_S2"].gt(SPIN_FLAG)],
                     ["; spin unknown", "; a high-spin state"], "")
    summary["diagnosis"] = np.where(varies, "E independent of subspace: exact eigenstate in every subspace",
                                    "support saturated: identical subspace") + spin
    return summary[columns]


def seed_collisions(runs: pd.DataFrame) -> pd.DataFrame:
    """(cell, replicate) folders holding more than one sample, which would be averaged in as separate replicates."""
    per_rep = runs.groupby([*CELL, "replicate"], dropna=False).agg(rows=("E_before", "size"),
                                                                    seeds=("seed", "nunique"))
    bad = per_rep[per_rep["rows"] > 1].reset_index()
    return (bad.groupby(["condition", "method", "senset"])
            .agg(cells=("rows", "size"), max_rows=("rows", "max"), max_seeds=("seeds", "max")).reset_index())


def spin_audit(runs: pd.DataFrame) -> pd.DataFrame:
    """Per experiment, system and method: the rows without <S^2> or with <S^2> above SPIN_FLAG."""
    s2 = runs["S2"]
    return (runs.assign(no_spin_data=s2.isna(), high_spin=s2.abs().gt(SPIN_FLAG))
            .groupby(["condition", "system", "method"])
            .agg(rows=("S2", "size"), no_spin_data=("no_spin_data", "sum"), high_spin=("high_spin", "sum"),
                 max_S2=("S2", "max"))
            .reset_index().query("no_spin_data > 0 or high_spin > 0"))


def ucj_coverage(ucj: pd.DataFrame) -> pd.DataFrame:
    """Rows, replicates and shots per UCJ-SQD curve."""
    return (ucj.groupby(["source", "system", "frame", "reps", "split_spins", "pp_rot"])
            .agg(rows=("E_before", "size"), replicates=("replicate", "nunique"), shots=("shots", _shots))
            .reset_index())


def round_file_coverage(study: Study, experiments: Sequence[str], report: LoadReport) -> pd.DataFrame:
    """Per experiment: its round and allocation files by kind, and the names that do not parse."""
    rows = []
    for name in experiments:
        counts: Counter[str] = Counter()
        unparsed: list[str] = []
        root = REPO_ROOT / study.experiments[name].path
        for path in walk_files(root, (".csv", ".txt"), study.exclude_dirs, partial(report.add, name)):
            if not path.name.startswith(ROUND_FILE_KINDS):
                continue
            parsed = parse_round_file(path.name)
            if parsed is None:
                unparsed.append(path.name)
            else:
                counts[parsed["kind"]] += 1
        rows.append({"condition": name, **{k: counts[k] for k in ROUND_FILE_KINDS},
                     "unparsed": len(unparsed), "unparsed_examples": " ; ".join(unparsed[:2])})
    return pd.DataFrame(rows)


KEEP_VERSIONS = 1
LOCK_TIMEOUT_S = 300.0
_VERSION = re.compile(r"\.v(\d+)$")


def _version_ns(path: Path) -> int | None:
    """The snapshot time (ns) in a version directory's name, None when it has none."""
    match = _VERSION.search(path.name)
    return int(match.group(1)) if match else None


def _acquire(fh: TextIO, timeout: float) -> None:
    """Take an exclusive lock on ``fh``, retrying until ``timeout`` seconds pass."""
    deadline = time.monotonic() + timeout
    while True:
        try:
            fcntl.flock(fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            return
        except BlockingIOError:
            if time.monotonic() > deadline:
                raise TimeoutError(f"another process has held {fh.name} for over {timeout:.0f} s")
            time.sleep(0.1)


def publish(target: Path, files: dict[str, pd.DataFrame | str], *, snapshot_ns: int) -> bool:
    """Publish ``files`` as ``target``, a symlink to a directory named by ``snapshot_ns``; False when a newer snapshot is published.

    Publishers are serialized by a lock file; the newest KEEP_VERSIONS are kept, so a reader resolves the link once."""
    parent = target.parent
    parent.mkdir(parents=True, exist_ok=True)
    with (parent / f".{target.name}.lock").open("a") as lock:
        _acquire(lock, LOCK_TIMEOUT_S)
        try:
            current = _version_ns(target.resolve()) if target.is_symlink() else None
            if current is not None and current > snapshot_ns:
                return False
            version = parent / f".{target.name}.v{snapshot_ns}"
            shutil.rmtree(version, ignore_errors=True)          # a crashed publish of this snapshot
            version.mkdir()
            for name, content in files.items():
                if isinstance(content, str):
                    (version / name).write_text(content)
                else:
                    content.to_csv(version / name, index=False)
            if target.exists() and not target.is_symlink():     # a report from before versioning
                os.replace(target, parent / f".{target.name}.legacy-{snapshot_ns}")
            link = parent / f".{target.name}.link"
            link.unlink(missing_ok=True)
            os.symlink(version.name, link)
            os.replace(link, target)
            versions = sorted(parent.glob(f".{target.name}.v*"), key=lambda p: _version_ns(p) or 0)
            keep = {p for p in versions if (_version_ns(p) or 0) <= snapshot_ns}
            keep = set(sorted(keep, key=lambda p: _version_ns(p) or 0)[-KEEP_VERSIONS:])
            for old in versions:
                if old not in keep:
                    shutil.rmtree(old, ignore_errors=True)       # older ones, or unlinked leftovers
            return True
        finally:
            fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


def run(study: Study, *, fci: bool = True, legacy: bool = True, experiments: list[str] | None = None) -> str:
    """Write and publish the inventory of ``experiments`` (default: every QSENSE one) and return its Markdown."""
    snapshot_ns = time.time_ns()
    qsense = [name for name, exp in study.experiments.items() if exp.driver == "qsense"]
    names = list(dict.fromkeys(experiments or qsense))
    suffix = "" if experiments is None else "_" + "_".join(sorted(names))
    if len(suffix) > 200:
        raise ValueError(f"Inventory of {len(names)} experiments would need a {len(suffix)}-character directory "
                         "name; select fewer experiments")
    runs, samples, report = load_runs(study, names)
    if legacy and not runs.empty:
        from .legacy import annotate

        runs = annotate(runs, study, report)
    ucj = load_ucj(study, report)
    files: dict[str, pd.DataFrame | str] = {}
    loaded_at = datetime.fromtimestamp(snapshot_ns / 1e9, study.timezone).isoformat(timespec="seconds")
    sections = [f"# Inventory: {study.label}\n",
                f"Config: `{display_path(study.source)}`; experiments: {', '.join(names)}; data loaded {loaded_at}\n"]
    if fci:
        refs = study_references(study)
        files["references.csv"] = reference_table(refs)
        sections += ["## Reference energies (all frames of a system must agree)\n", md_table(files["references.csv"])]
        if not runs.empty:
            runs = attach_errors(runs, refs)
            violations = variational_violations(runs)[["condition", "system", "frame", "method", "shots",
                                                       "dE_before", "dE_after", "jsonl", "line"]]
            sections += ["## Energies below the reference (variational violations)\n", md_table(violations)]
    files.update({"runs.csv": runs, "samples.csv": samples})
    from . import raw
    raw.write(runs, samples, ucj, study.output_dir)
    if not runs.empty:
        sections += ["## Coverage (diagonalized rows)\n", md_table(coverage(runs))]
        if "stale" in runs:
            sections += ["## Rows produced by code a later fix changed (`tag`: before it; `tag?`: straddles it)\n",
                         md_table(stale_summary(runs))]
        sections += [
            "## Replicated cells with identical energies\n", md_table(zero_variance_cells(runs)),
            "## Replicate folders holding more than one sample\n", md_table(seed_collisions(runs)),
            f"## Spin: rows without <S^2>, or with <S^2> > {SPIN_FLAG:g}\n", md_table(spin_audit(runs)),
        ]
    if not ucj.empty:
        files["ucj.csv"] = ucj
        sections += ["## UCJ-SQD coverage\n", md_table(ucj_coverage(ucj))]
    files["round_files.csv"] = round_file_coverage(study, names, report)
    files["issues.csv"] = report.frame()
    sections += ["## Round / allocation files\n", md_table(files["round_files.csv"]),
                 "## Load report\n", md_table(files["issues.csv"])]
    text = "\n".join(sections)
    files["inventory.md"] = text
    if not publish(study.output_dir / f"inventory{suffix}", files, snapshot_ns=snapshot_ns):
        print(f"note: a newer inventory is already published in {study.output_dir}; this one was discarded")
    return text


def main(argv: list[str] | None = None) -> None:
    """The command line (the module docstring)."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("study", type=Path)
    parser.add_argument("--no-fci", action="store_true", help="skip reference energies (and variational checks)")
    parser.add_argument("--no-legacy", action="store_true", help="skip legacy staleness/regime tagging")
    parser.add_argument("--experiments", help="comma-separated subset of experiments")
    args = parser.parse_args(argv)
    study = load_study(args.study)
    print(run(study, fci=not args.no_fci, legacy=not args.no_legacy,
              experiments=args.experiments.split(",") if args.experiments else None))


if __name__ == "__main__":
    main()
