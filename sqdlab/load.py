"""The run records of a study as one runs table (``columns.RUN_COLUMNS``), and the UCJ-SQD results as another.

Sample-only records join their post-processing rows by sample file name; every record skipped is counted in :class:`LoadReport`.
"""
from __future__ import annotations

import csv
import errno
import fcntl
import io
import json
import os
import re
import time
from collections import Counter
from collections.abc import Callable, Iterator, Mapping
from dataclasses import dataclass, field
from functools import partial
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .columns import IDENTITY, RUN_COLUMNS, SAMPLING_OUTCOMES, THETA_TIERS, UCJ_COLUMNS
from .config import ConfigError, Experiment, Study
from .layout import REPO_ROOT, RunLocation, display_path, locate, replicate_of, repo_relative, run_tag_start, walk_files
from .references import FrameResolver
from .registry import KNOBS, METHODS, RecordKind, SchemaError, normalize_config, parse_bool, read_pp_rot

ENERGY_TOL_HA = 1e-8        # Ha; energies that must agree: rotation E_before, UCJ E against E_before, duplicates
LOCK_TIMEOUT_S = 30.0       # s; the longest wait for the shared lock of a JSONL file
_TIMING = re.compile(r"^\[TIMING\] (?P<stage>.+?): (?P<seconds>\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)s\s*$", re.M)
# setup that later calls of the same system and window read from the cache: wall times compared across settings leave it out
SETUP_STAGES_A_CACHE_HIT_SKIPS = ("csf_generation (cache miss)", "psi_ref_construction", "ucsf_generation (cache miss)")
_SAMPLE_CARRY = (*SAMPLING_OUTCOMES, "sample_jsonl")
Note = Callable[..., None]      # LoadReport.add bound to a scope: note(event, detail=...)
FrameOf = Callable[[str], 'tuple[str, str] | None']   # references.FrameResolver


@dataclass
class LoadReport:
    """Counts per (scope, event), with up to ``max_examples`` examples of each."""
    counts: Counter[tuple[str, str]] = field(default_factory=Counter)
    examples: dict[tuple[str, str], list[str]] = field(default_factory=dict)
    max_examples: int = 3

    def add(self, scope: str, event: str, detail: str = "", n: int = 1) -> None:
        self.counts[(scope, event)] += n
        bucket = self.examples.setdefault((scope, event), [])
        if detail and len(bucket) < self.max_examples:
            bucket.append(detail)

    def add_counts(self, scopes: pd.Series, event: str) -> None:
        """One ``add`` per distinct scope value, counting its occurrences."""
        for scope, n in scopes.value_counts().items():
            self.add(str(scope), event, n=int(n))

    def frame(self) -> pd.DataFrame:
        """One row per (scope, event): its count and examples."""
        rows = [{"scope": s, "event": e, "count": n, "examples": " ; ".join(self.examples.get((s, e), []))}
                for (s, e), n in sorted(self.counts.items())]
        return pd.DataFrame(rows, columns=["scope", "event", "count", "examples"])


def _num(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def _timings(stderr: str | None) -> dict[str, float]:
    return {m["stage"]: float(m["seconds"]) for m in _TIMING.finditer(stderr or "")}


def _sampling_outcomes(rec: Mapping[str, Any], timings: Mapping[str, float]) -> dict[str, Any]:
    sampled = rec.get("Total SDs (pre-enrichment)")
    if sampled is None and rec["config"].get("sample_only"):
        sampled = rec.get("Total SDs (pre-split-spins)")   # sample-only runs never enrich
    tiers = rec.get("theta_tiers") or {}
    return {"dim_sampled": _num(sampled), "t_sampling": timings.get("adaptive_sampling", timings.get("sampling", np.nan)),
            "t_sample_total": _num(rec.get("execution_time")) if rec["config"].get("sample_only") else np.nan,
            "t_setup_not_read_from_the_cache": sum(timings.get(stage, 0.0) for stage in SETUP_STAGES_A_CACHE_HIT_SKIPS),
            "theta_source": tiers.get("source"), **{f"theta_{t}": _num(tiers.get(t)) for t in THETA_TIERS}, **_rounds_outcomes(rec)}


def _rounds_outcomes(rec: Mapping[str, Any]) -> dict[str, Any]:
    """Shots, rounds and stop reason of a sampling call: its ``rounds_info``, else its --shots and --adaptive_n_rounds."""
    cfg, info = rec["config"], rec.get("rounds_info")
    if info:
        return {"shots_used": _num(info.get("shots")), "rounds_used": _num(info.get("rounds")), "stop_reason": info.get("stop")}
    adaptive = parse_bool(cfg.get("adaptive_sampling"), missing=False)
    return {"shots_used": _num(cfg.get("shots")), "rounds_used": _num(cfg.get("adaptive_n_rounds")) if adaptive else np.nan,
            "stop_reason": None}


def _energy_outcomes(rec: Mapping[str, Any], knobs: Mapping[str, Any], timings: Mapping[str, float],
                     note: Note) -> dict[str, Any] | None:
    e_before = _num(rec["calculated_ground_state_energy"])
    if np.isnan(e_before):
        note("non_numeric_energy")
        return None
    rot = rec.get("rotation_info") or {}
    e_after = np.nan
    if knobs["pp_rot"] != "none":
        e_after = _num(rot.get("E_after"))
        if np.isnan(e_after):
            note("rotation_missing")
        elif abs(_num(rot.get("E_before")) - e_before) > ENERGY_TOL_HA:
            note("rotation_E_before_mismatch")
    dim_col = "Total SDs (post-split-spins)" if knobs["split_spins"] else "Total SDs (pre-split-spins)"
    return {"E_before": e_before, "E_after": e_after, "dim": _num(rec.get(dim_col)),
            "S2": _num((rec.get("spin_info") or {}).get("S2")),
            "S2_before": _num(rot.get("S2_before", (rec.get("spin_info") or {}).get("S2"))),
            "S2_after": _num(rot.get("S2_after")),
            "rot_converged": rot.get("converged"), "rot_n_macro": rot.get("n_macro"),
            "t_total": _num(rec.get("execution_time")), "t_diag": timings.get("diagonalization", np.nan)}


# ── reading JSONL files ─────────────────────────────────────────────────────────

def _read_locked(path: Path, note: Note) -> tuple[list[str], os.stat_result]:
    """(lines, fstat) of a driver JSONL read under a shared flock, so only whole records; unlocked after a timeout or without flock."""
    with path.open() as fh:
        deadline = time.monotonic() + LOCK_TIMEOUT_S
        locked = False
        while True:
            try:
                fcntl.flock(fh.fileno(), fcntl.LOCK_SH | fcntl.LOCK_NB)
                locked = True
                break
            except BlockingIOError:
                if time.monotonic() > deadline:
                    note("lock_timeout")
                    break
                time.sleep(0.05)
            except OSError as exc:
                if exc.errno not in (errno.ENOLCK, errno.ENOTSUP, errno.EOPNOTSUPP):
                    raise
                note("unlocked_read")
                break
        try:
            return fh.readlines(), os.fstat(fh.fileno())
        finally:
            if locked:
                fcntl.flock(fh.fileno(), fcntl.LOCK_UN)


@dataclass(frozen=True)
class _FileContext:
    experiment: Experiment
    location: RunLocation
    rel: str
    run_start: pd.Timestamp     # NaT without a run tag


def _iter_experiment(exp: Experiment, study: Study, frames: FrameOf,
                     report: LoadReport) -> Iterator[dict[str, Any]]:
    root = REPO_ROOT / exp.path
    if not root.is_dir():
        report.add(exp.name, "not_run_yet" if exp.generate else "missing_dir", exp.path)
        return
    for path in walk_files(root, (".jsonl",), study.exclude_dirs, partial(report.add, exp.name)):
        rel = path.relative_to(root).as_posix()
        if path.name == "sweep_manifest.jsonl":
            continue
        location = locate(root, path)
        if location is None:
            report.add(exp.name, "off_layout_file", rel)
            continue
        try:
            lines, _ = _read_locked(path, partial(report.add, exp.name, detail=rel))
        except FileNotFoundError:
            report.add(exp.name, "vanished_file", rel)
            continue
        except OSError as exc:
            report.add(exp.name, "unreadable_file", f"{rel}: {exc.strerror}")
            continue
        run_start = run_tag_start(path, study.timezone)
        if run_start is None:
            report.add(exp.name, "no_run_tag", rel)
        report.add(exp.name, "files")
        ctx = _FileContext(exp, location, rel, pd.NaT if run_start is None else run_start)
        yield from _rows_of_file(lines, ctx, frames, report)


def _rows_of_file(lines: list[str], ctx: _FileContext, frames: FrameOf, report: LoadReport) -> Iterator[dict[str, Any]]:
    """The rows parsed from one JSONL file's lines, each with its line number; a line that is not a JSON object is counted."""
    for lineno, line in enumerate(lines, 1):
        if not line.strip():
            continue
        note = partial(report.add, ctx.experiment.name, detail=f"{ctx.rel}:{lineno}")
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:
            rec = None
        if not isinstance(rec, dict):
            note("unparseable_line")
            continue
        row = _parse_record(rec, ctx, frames, note)
        if row is not None:
            row["line"] = lineno
            yield row


def _parse_record(rec: Mapping[str, Any], ctx: _FileContext, frames: FrameOf,
                  note: Note) -> dict[str, Any] | None:
    cfg = rec.get("config") or {}
    kind: RecordKind = "sample" if cfg.get("sample_only") else ("pp" if cfg.get("read_only") else "full")
    note(f"records_{kind}", detail="")
    if rec.get("status") != "success":
        note(f"failed_{kind}")
        return None
    fcidump = repo_relative(cfg.get("input_molecule") or "")
    located = frames(fcidump)
    if located is None:
        note("unknown_hamiltonian", detail=fcidump)
        return None
    try:
        knobs = normalize_config(cfg, kind=kind)
    except SchemaError as exc:
        note("schema_error", detail=str(exc))
        return None
    if knobs["method"] not in METHODS:
        note("unknown_method")
    if knobs["method"] != ctx.location.method_dir:
        note("method_dir_mismatch")
    system, frame = located
    row: dict[str, Any] = {
        "condition": ctx.experiment.name, "group": ctx.location.group, "replicate": ctx.location.replicate,
        "method_dir": ctx.location.method_dir, "pp_label": ctx.location.pp_label, "kind": kind,
        "seed": cfg.get("seed"), "jsonl": f"{ctx.experiment.path}/{ctx.rel}", "run_start": ctx.run_start,
        "system": system, "frame": frame, "fcidump": fcidump,
        "cache_dir": repo_relative(cfg["cache_dir"]) if cfg.get("cache_dir") else None,
        **knobs, **ctx.experiment.tags,
    }
    timings = _timings(rec.get("stderr"))
    if kind == "sample":
        sds = rec.get("associated SDs file")
        row.update(sds_file=Path(sds).name if sds else None, sample_jsonl=row["jsonl"],
                   **_sampling_outcomes(rec, timings))
        return row
    if rec.get("calculated_ground_state_energy") is None:
        note(f"no_energy_{kind}")
        return None
    outcomes = _energy_outcomes(rec, knobs, timings, note)
    if outcomes is None:
        return None
    row.update(outcomes)
    read_from = cfg.get("read_from")
    row["sds_file"] = Path(read_from).name if kind == "pp" and read_from else None
    if kind == "full":
        row.update(sample_jsonl=row["jsonl"], **_sampling_outcomes(rec, timings))
    elif not read_from:
        note("pp_without_read_from")
    return row


# ── sample <-> post-processing join ─────────────────────────────────────────────

_JOIN_CHECK = ("system", "frame", "group", "replicate", "seed", "method",
               *(k.name for k in KNOBS.values() if k.stage == "sampling"))


def _join_samples(runs: pd.DataFrame, samples: pd.DataFrame, report: LoadReport) -> pd.DataFrame:
    """pp rows with the sampling columns of their sample-only record; a missing or disagreeing record leaves them NaN and is counted."""
    runs = runs.copy()
    pp = (runs["kind"] == "pp").to_numpy()
    if not pp.any():
        return runs
    keyed = samples[samples["sds_file"].notna()]
    dup = keyed.duplicated(["condition", "sds_file"], keep=False)
    report.add_counts(keyed.loc[dup, "condition"], "duplicate_sample_file")
    index = keyed[~dup].set_index(["condition", "sds_file"])
    keys = pd.MultiIndex.from_frame(runs.loc[pp, ["condition", "sds_file"]].astype(object))
    matched = index.reindex(keys).reset_index(drop=True)
    mine = runs.loc[pp, list(_JOIN_CHECK)].reset_index(drop=True)
    theirs = matched[list(_JOIN_CHECK)]
    agree = ((mine == theirs) | (mine.isna() & theirs.isna())).all(axis=1)
    found = pd.Series(keys.isin(index.index))
    good = (found & agree).to_numpy()
    report.add_counts(runs.loc[pp, "condition"][~found.to_numpy()], "orphan_pp")
    report.add_counts(runs.loc[pp, "condition"][(found & ~agree).to_numpy()], "pp_sample_mismatch")
    rows = runs.index[np.flatnonzero(pp)[good]]
    for col in _SAMPLE_CARRY:
        runs.loc[rows, col] = matched.loc[good, col].to_numpy()
    used = set(zip(runs.loc[pp, "condition"], runs.loc[pp, "sds_file"]))
    unused = [c for c, f in zip(keyed["condition"], keyed["sds_file"]) if (c, f) not in used]
    report.add_counts(pd.Series(unused, dtype=object), "unprocessed_samples")
    return runs


# ── dedupe and entry point ──────────────────────────────────────────────────────

def _dedupe(runs: pd.DataFrame, report: LoadReport) -> pd.DataFrame:
    """The latest row of each identity, by run-start hour then file path; duplicates, ties and energy spreads are counted."""
    key = list(IDENTITY)
    ordered = runs.sort_values(["run_start", "jsonl", "line"], na_position="first", kind="stable")
    grouped = ordered.groupby(key, dropna=False, sort=False)
    sizes = grouped["E_before"].transform("size")
    spread = pd.concat([grouped[c].transform("max") - grouped[c].transform("min") for c in ("E_before", "E_after")],
                       axis=1).max(axis=1).fillna(0.0)
    report.add_counts(ordered[sizes > 1].drop_duplicates(key)["condition"], "duplicate_groups")
    noisy = ordered[(sizes > 1) & (spread > ENERGY_TOL_HA)].drop_duplicates(key)
    for cond, sub in noisy.groupby("condition"):
        report.add(cond, "duplicate_groups_energy_differs", f"max spread {spread[sub.index].max():.2e} Ha", len(sub))
    latest = grouped["run_start"].transform("max")
    at_latest = ordered[(sizes > 1) & ordered["run_start"].eq(latest)]
    tied = at_latest.groupby(key, dropna=False)["jsonl"].transform("nunique").gt(1)
    report.add_counts(at_latest[tied].drop_duplicates(key)["condition"], "duplicate_order_tie")
    return ordered.drop_duplicates(key, keep="last").sort_index().reset_index(drop=True)


def _refuse_two_samples_of_one_replicate(table: pd.DataFrame, kind: str) -> None:
    """A cell holds one sample per replicate; two (a cell drawn twice) would be averaged as two replicates."""
    key = [c for c in IDENTITY if c != "sds_file"]
    twice = table[table.duplicated(key, keep=False)]
    if len(twice):
        first = twice.iloc[0]
        raise ValueError(f"{len(twice)} {kind} rows share a cell and replicate but not a sample file, e.g. {first['condition']} "
                         f"{first['group']} replicate {first['replicate']}: {sorted(twice[twice.condition == first.condition].sds_file)}; "
                         "delete the extra rows (or the cell's rows, and rerun it)")


def load_runs(study: Study, experiments: list[str] | None = None, *,
              dedupe: bool = True) -> tuple[pd.DataFrame, pd.DataFrame, LoadReport]:
    """(diagonalized rows, sample-only rows, report) of the study's QSENSE experiments, all by default."""
    report = LoadReport()
    qsense = [name for name, exp in study.experiments.items() if exp.driver == "qsense"]
    names = list(dict.fromkeys(experiments or qsense))
    unknown = sorted(set(names) - set(qsense))
    if unknown:
        raise ConfigError(f"unknown QSENSE experiment(s) {unknown}; declared: {sorted(qsense)}")
    frames = FrameResolver(study)
    table = pd.DataFrame([row for name in names
                          for row in _iter_experiment(study.experiments[name], study, frames, report)])
    table = table.reindex(columns=[*RUN_COLUMNS, *(c for c in table.columns if c not in RUN_COLUMNS)])
    table["run_start"] = pd.to_datetime(table["run_start"], utc=True)
    samples = table[table["kind"] == "sample"].reset_index(drop=True)
    runs = table[table["kind"] != "sample"].reset_index(drop=True)
    _refuse_two_samples_of_one_replicate(samples, "sample")
    if not runs.empty:
        runs = _join_samples(runs, samples, report)
        if dedupe:
            runs = _dedupe(runs, report)
            _refuse_two_samples_of_one_replicate(runs, "post-processing")
    return runs, samples, report


# ── UCJ-SQD ─────────────────────────────────────────────────────────────────────

CCSD_CONVERGED, CCSD_NOT_CONVERGED = "CCSD converged", "CCSD NOT converged"
CCSD_NOT_RECORDED = "CCSD convergence not recorded"
CCSD_JSON = "preparation metadata (JSON)"
CCSD_LOG_SUFFIX = ".log"


def ccsd_source_kind(source: str) -> str | None:
    """``JSON`` or ``text log`` for a ``ccsd_status`` source, None when the status is not recorded."""
    return "JSON" if source == CCSD_JSON else "text log" if source.endswith(CCSD_LOG_SUFFIX) else None


def _ccsd_log_status(log: Path) -> str | None:
    """CCSD convergence from a make_fcidump_and_ccsd.py log, noting an unstable RHF; None when the log is missing or unfinished."""
    try:
        text = log.read_text()
    except OSError:
        return None
    if "Running CCSD calculation" not in text or "E(CCSD) =" not in text:
        return None
    unstable = ", unstable RHF reference" if "RHF has an internal instability" in text else ""
    return (CCSD_NOT_CONVERGED if "CCSD not converged" in text else CCSD_CONVERGED) + unstable


def ccsd_status(converged: bool | None, fcidump: str | Path | None) -> tuple[str, str]:
    """(status, source) of a UCJ run's CCSD amplitudes: the JSON flag, else the run log beside the FCIDUMP, else not recorded."""
    if converged is not None:
        return (CCSD_CONVERGED if converged else CCSD_NOT_CONVERGED), CCSD_JSON
    if fcidump is not None:
        log = (REPO_ROOT / fcidump).with_name(Path(fcidump).name.removesuffix("_FCIDUMP") + "_run.log")
        if (status := _ccsd_log_status(log)) is not None:
            return status, log.name
    return CCSD_NOT_RECORDED, "none"


def _parse_ucj_row(rec: pd.Series, systems: Mapping[str, str], path_replicate: int | None,
                   note: Note) -> dict[str, Any] | None:
    missing = [c for c in ("molecule", "shots", "reps", "split_spins", "E", "SDs_final", "status") if c not in rec]
    if missing:
        note("missing_columns", detail=",".join(missing))
        return None
    if np.isnan(_num(rec["shots"])) or np.isnan(_num(rec["reps"])):
        note("incomplete_row")
        return None
    status = rec.get("status")
    if status != "success":
        note("failed" if status in ("failed", "error") else "incomplete_row")
        return None
    system = systems.get(str(rec["molecule"]))
    if system is None:
        note("unknown_hamiltonian")
        return None
    try:
        rotated = parse_bool(rec.get("rotate_orbitals"), missing=False)
        split = parse_bool(rec["split_spins"])
        # U x U strings (--pool_alpha_and_beta_strings); a record without the field ran A x B
        pooled = parse_bool(rec.get("pool_alpha_and_beta_strings"), missing=False)
        recorded_ccsd = rec.get('ccsd_converged')
        ccsd_converged = parse_bool(recorded_ccsd) if pd.notna(recorded_ccsd) and str(recorded_ccsd).strip() else None
    except SchemaError:
        note("bad_boolean")
        return None
    e = _num(rec.get("E"))
    e_before = _num(rec.get("E_before")) if rotated else e
    e_after = _num(rec.get("E_after")) if rotated else np.nan
    if np.isnan(e) or np.isnan(_num(rec.get("execution_time"))) or (rotated and np.isnan(e_after)):
        note("incomplete_row")
        return None
    if abs(e_before - e) > ENERGY_TOL_HA:
        note("E_vs_E_before_mismatch")
    if pooled and not split:
        note("pooled_strings_without_split_spins")      # the driver refuses it: a record like this was not written by it
        return None
    recorded = rec.get("replicate")
    # each orchestrator call numbers its replicates from 1: the enclosing replicate_N folder is the replicate
    replicate = path_replicate if path_replicate is not None else (int(_num(recorded)) if pd.notna(recorded) else 1)
    return {"system": system, "replicate": replicate,
            "seed": rec.get("seed"), "shots": int(rec["shots"]), "reps": int(rec["reps"]), "split_spins": split,
            "pool_alpha_and_beta_strings": pooled,
            # the soft singlet penalty's lambda the run used; a record without the field solved for any spin (0)
            "soft_singlet_penalty": 0.0 if np.isnan(_num(rec.get("soft_singlet_penalty"))) else _num(rec.get("soft_singlet_penalty")),
            "tol": _num(rec.get("eigensolver_tol")),
            "ccsd_reference": rec.get("ccsd_reference"), "ccsd_converged": ccsd_converged, "molecule": str(rec["molecule"]),
            "pp_rot": read_pp_rot(rotated, rec.get("rotation_gradient_method"), rec.get("rotation_max_macro")),
            "E_before": e_before, "E_after": e_after, "dim": _num(rec["SDs_final"]),
            "S2_before": _num(rec.get("S2_before") if rotated else rec.get("S2")), "S2_after": _num(rec.get("S2_after")),
            "dim_sampled": _num(rec.get("SDs_pre_split")) if split else _num(rec["SDs_final"]),
            "t_total": _num(rec.get("execution_time"))}


def _read_ucj_csv(path: Path, note: Note) -> pd.DataFrame | None:
    """The complete records of a UCJ results CSV with their first lines; a tail torn by the unlocked writer is dropped and noted."""
    try:
        text = path.read_text()
    except OSError as exc:
        note("unreadable_csv", detail=str(exc))
        return None
    reader = csv.reader(io.StringIO(text))
    records: list[list[str]] = []
    starts: list[int] = []
    try:
        header = next(reader)
        while True:
            start = reader.line_num + 1
            try:
                record = next(reader)
            except StopIteration:
                break
            records.append(record)
            starts.append(start)
    except StopIteration:
        note("unreadable_csv", detail="empty file")
        return None
    except csv.Error:
        note("torn_tail")                      # an unterminated quoted field
    ends_inside_quotes = text.count('"') % 2 == 1          # escaped quotes come in pairs
    if records and (len(records[-1]) != len(header) or not text.endswith("\n") or ends_inside_quotes):
        note("torn_tail")
        records, starts = records[:-1], starts[:-1]
    keep = [len(record) == len(header) for record in records]
    if not all(keep):
        note("malformed_row", detail=f"record {keep.index(False) + 1}")
        records = [r for r, ok in zip(records, keep) if ok]
        starts = [s for s, ok in zip(starts, keep) if ok]
    table = pd.DataFrame(records, columns=header).replace({"": None})
    for col in table.columns:
        if col not in ("status", "molecule"):
            try:
                table[col] = pd.to_numeric(table[col])
            except (TypeError, ValueError):
                pass                           # a text column (stderr, booleans, paths)
    table["_line"] = starts
    return table


def ucj_systems(study: Study, frame: str, systems: tuple[str, ...] | None = None) -> dict[str, str]:
    """FCIDUMP base name -> system for ``frame`` (UCJ CSVs record only the base name)."""
    owners: dict[str, set[str]] = {}
    for system in study.systems.values():
        if systems is not None and system.name not in systems:
            continue
        for path in system.frames.get(frame, ()):
            owners.setdefault(Path(path).name, set()).add(system.name)
    shared = {base: sorted(names) for base, names in owners.items() if len(names) > 1}
    if shared:
        raise ConfigError(f"FCIDUMP names shared by several systems in frame {frame!r}: {shared}")
    return {base: next(iter(names)) for base, names in owners.items()}


def load_ucj(study: Study, report: LoadReport | None = None) -> pd.DataFrame:
    """UCJ-SQD rows of every UCJ experiment's ``standard_sqd.py`` CSVs, resolved to (system, frame) by FCIDUMP base name."""
    report = report if report is not None else LoadReport()
    rows: list[dict[str, Any]] = []
    for exp in study.experiments.values():
        if exp.driver != "ucj":
            continue
        root = REPO_ROOT / exp.path
        if not root.is_dir():
            report.add(exp.name, "not_run_yet" if exp.generate else "missing_dir", exp.path)
            continue
        systems = ucj_systems(study, exp.frame, exp.systems)
        for path in walk_files(root, (".csv",), study.exclude_dirs, partial(report.add, exp.name)):
            if path.name.startswith("standard_sqd_results_"):
                rows += _ucj_rows_of_file(study, exp, path, systems, report)
    return pd.DataFrame(rows, columns=list(UCJ_COLUMNS))


def _ucj_rows_of_file(study: Study, exp: Experiment, path: Path, systems: Mapping[str, str], report: LoadReport) -> list[dict[str, Any]]:
    """The UCJ-SQD rows of one results CSV of ``exp``, with their CCSD status and provenance; skipped records are counted."""
    rel = display_path(path)
    table = _read_ucj_csv(path, partial(report.add, exp.name, detail=rel))
    if table is None:
        return []
    report.add(exp.name, "files")
    replicate = replicate_of(path)
    rows = []
    for _, rec in table.iterrows():
        report.add(exp.name, "records")
        line = int(rec["_line"])
        row = _parse_ucj_row(rec, systems, replicate, partial(report.add, exp.name, detail=f"{rel}:{line}"))
        if row is not None:
            molecule = row.pop("molecule")
            dump = next((p for p in study.systems[row["system"]].frames[exp.frame] if Path(p).name == molecule), None)
            status, source = ccsd_status(row["ccsd_converged"], dump)
            rows.append({**row, "ccsd_status": status, "ccsd_status_source": source, "source": exp.name, "frame": exp.frame,
                         "legacy": not exp.generate, "csv": rel, "line": line})
    return rows
