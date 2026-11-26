"""Directory and filename conventions shared by the sweep orchestrator and the loaders.

An experiment directory is laid out as::

    <experiment>/<group>/replicate_<N>/<method>/Results_<tag>_stretch/                    samples + round files
    <experiment>/<group>/replicate_<N>/<method>/Results_<tag>_stretch/[pp_<label>/]Results_<tag>_stretch/
                                                                                          post-processing JSONL
    <experiment>/<group>/replicate_<N>/Results_<tag>_stretch/standard_sqd_results_*.csv     UCJ-SQD

``<group>`` is a system plus one value of each split knob (``fe2s2_sen6-8-10``; legacy
directories use ``n2_1_10`` or ``all_sectors``, and the H2O ones have no group level); ``<tag>`` is the driver's
``extract_stretch_distance`` of the FCIDUMP (``1.10A`` or ``unknown``). An optional
``pp_<label>`` directory holds a later re-processing of the same samples.
"""
from __future__ import annotations

import os
import re
import fcntl
from contextlib import contextmanager
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from functools import lru_cache
from datetime import datetime, tzinfo
from pathlib import Path
from typing import Any

from en_csf_angle_options import EN_CSF_ANGLE_DONOR_SOURCE_OF_FILE_TOKEN, EN_CSF_ANGLE_REFERENCE_OF_FILE_TOKEN

from .registry import BASELINE, KNOBS, LEGACY_GROWTH_DEFAULT, METHOD_OF_SCORER_FILE_TOKEN, in_round_stem

REPO_ROOT = Path(__file__).resolve().parents[1]
DRIVER = REPO_ROOT / "experiments" / "parameter_sweep_naive_grid_search.py"
UCJ_DRIVER = REPO_ROOT / "experiments" / "parameter_sweep_standard_sqd.py"


@contextmanager
def report_lock(output: Path):
    """Only one analysis command may publish into a report directory at a time."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with (output / '.report.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f'Another analysis command is writing {output}') from None
        yield

REPLICATE_DIR = re.compile(r"replicate_(\d+)$")
RESULTS_DIR = re.compile(r"Results_(.+)_stretch$")
PP_DIR = re.compile(r"pp_(.+)$")
_RUN_TAG = re.compile(r"_(\d{10})\.jsonl$")
_WORKTREE = re.compile(r"^\.claude/worktrees/[^/]+/")


def results_tag(fcidump: Path) -> str:
    """The driver's per-geometry folder tag; mirrors ``extract_stretch_distance``.

    Kept in lockstep by ``test_sqdlab_layout.py::test_results_tag_matches_driver``
    (importing the driver here would pull its pyscf/joblib imports into every loader).
    """
    parts = Path(fcidump).stem.split("_")
    for part, nxt in zip(parts, parts[1:]):
        if part.isdigit() and nxt.isdigit() and len(nxt) <= 2:
            return f"{part}.{nxt}A"
    return "unknown"


def results_dirname(tag: str) -> str:
    return f"Results_{tag}_stretch"


def method_dir(condition_dir: Path, group: str, replicate: int, method: str) -> Path:
    return Path(condition_dir) / group / f"replicate_{replicate}" / method


def samples_dir(condition_dir: Path, group: str, replicate: int, method: str, fcidump: Path) -> Path:
    return method_dir(condition_dir, group, replicate, method) / results_dirname(results_tag(fcidump))


def pp_dir(samples: Path, pp_label: str | None) -> Path:
    """Where the post-processing pass writes (the driver adds its own ``Results_<tag>_stretch``)."""
    return Path(samples) / f"pp_{pp_label}" if pp_label else Path(samples)


def ucj_replicate_dir(experiment_dir: Path, group: str, replicate: int) -> Path:
    """UCJ-SQD output of one replicate; the UCJ driver adds ``Results_<tag>_stretch/``."""
    return Path(experiment_dir) / group / f"replicate_{replicate}"


@dataclass(frozen=True)
class RunLocation:
    group: str
    replicate: int
    method_dir: str
    results_tag: str
    pp_label: str | None


def locate(condition_dir: Path, path: Path) -> RunLocation | None:
    """Parse a result file's position inside ``condition_dir``; ``None`` if off-convention.

    Older experiments (H2O, June 2026) have no ``<group>`` level: ``replicate_<N>/<method>/Results_<tag>_stretch``.
    Their group is the results tag."""
    try:
        parts = Path(path).relative_to(condition_dir).parts
    except ValueError:
        return None
    dirs = parts[:-1]
    if dirs and REPLICATE_DIR.match(dirs[0]):
        dirs = (None, *dirs)
    if len(dirs) < 4:
        return None
    group, replicate_dir, method, results_dir, *extra = dirs
    replicate, results = REPLICATE_DIR.match(replicate_dir), RESULTS_DIR.match(results_dir)
    if not (replicate and results):
        return None
    pp_label = None
    for part in extra:
        label = PP_DIR.match(part)
        if label:
            pp_label = label.group(1)
        elif not RESULTS_DIR.match(part):
            return None
    return RunLocation(group or results.group(1), int(replicate.group(1)), method, results.group(1), pp_label)


def run_tag_start(path: Path, tz: tzinfo) -> datetime | None:
    """The driver's start hour, encoded in its JSONL name (``..._2026091601.jsonl``)."""
    match = _RUN_TAG.search(Path(path).name)
    if not match:
        return None
    try:
        return datetime.strptime(match.group(1), "%Y%m%d%H").replace(tzinfo=tz)
    except ValueError:
        return None


@lru_cache(maxsize=4096)
def repo_relative(path: str | Path) -> str:
    """Repo-relative form of a path recorded on any machine, checkout or working directory.

    Paths inside this repo (or a ``.claude/worktrees/<name>/`` checkout of it) become
    repo-relative; any other path through a ``hamiltonians/`` directory is cut there (e.g.
    ``/workspace/...`` on a cluster, ``../hamiltonians/...`` from a subdirectory), and so is any
    other absolute path through an ``experiments/`` directory (a sibling git worktree whose sweep
    data was moved into this checkout, a cluster run); any other foreign path is returned unchanged.
    """
    path = Path(path)
    text = path.as_posix()
    if path.is_absolute():
        try:
            text = path.resolve().relative_to(REPO_ROOT.resolve()).as_posix()
        except ValueError:
            pass
    text = _WORKTREE.sub("", text)
    anchor = text.find("/hamiltonians/")
    if anchor >= 0 and not text.startswith("hamiltonians/"):
        return text[anchor + 1:]
    anchor = text.find("/experiments/")
    return text[anchor + 1:] if text.startswith("/") and anchor >= 0 else text


def display_path(path: Path) -> str:
    """``path`` relative to the repo when inside it, else absolute (for reports)."""
    try:
        return Path(path).resolve().relative_to(REPO_ROOT.resolve()).as_posix()
    except ValueError:
        return str(path)


def walk_files(root: Path, suffixes: tuple[str, ...], exclude: tuple[str, ...],
               on_event: Callable[[str, str], None]) -> Iterator[Path]:
    """Files under ``root`` ending in ``suffixes``, sorted, skipping directories whose name
    contains an ``exclude`` token. Unlike ``Path.rglob`` (which swallows OSError), skipped,
    unreadable or vanished directories are reported through ``on_event(event, detail)``."""
    def report_error(exc: OSError) -> None:
        on_event("unreadable_dir", f"{exc.filename}: {exc.strerror}")

    for dirpath, dirnames, filenames in os.walk(root, onerror=report_error):
        kept = []
        for name in sorted(dirnames):
            if any(token in name for token in exclude):
                on_event("excluded_dir", os.path.join(dirpath, name))
            else:
                kept.append(name)
        dirnames[:] = kept
        for name in sorted(filenames):
            if name.endswith(suffixes):
                yield Path(dirpath) / name


def replicate_of(path: Path) -> int | None:
    """The N of the innermost ``replicate_N`` directory on ``path``, if any."""
    matches = [REPLICATE_DIR.match(part) for part in Path(path).parts]
    return next((int(m.group(1)) for m in reversed(matches) if m), None)


def fci_cache_dir(output_dir: Path) -> Path:
    return Path(output_dir) / "cache" / "fci"


# main.py's export stem: _<mol>_csf<a>-<b>[_ucsf<c>-<d>]_sen<sen>_shots<N>_<prior>[<adaptive infix>]; under the score-driven
# policies (adaptive_round_policies) _shots<bmin|bmax|btop><b>[f<floor>] and _roundsdE<epsilon_1>[E2le<delta>] in place of _shots<N> and _rounds<R>
# (main.py, `_fname_stem`). This regex is the one place to update when that stem changes;
# test_sqdlab_layout.py parses every such file on disk to catch drift.
ROUND_FILE_KINDS = ("round_history", "round_summary", "shot_allocation", "ucsf_states")


def _regex_alternation_longest_first(tokens) -> str:
    """A regex alternation of file-name tokens, the longest first (``psi0cap`` before ``psi0``)."""
    return "|".join(sorted(map(re.escape, tokens), key=len, reverse=True))


ROUND_FILE = re.compile(
    rf"^(?P<kind>{'|'.join(ROUND_FILE_KINDS)})_(?P<mol>.+?)"
    r"_csf(?P<csf>\d+-\d+)(?:_ucsf(?P<ucsf>\d+-\d+))?"
    r"_sen(?P<sen>\d+(?:-\d+)*)_shots(?:(?P<shots>\d+)|(?P<shotspolicy>bmin|bmax|btop)(?P<fixedshots>\d+)(?:f(?P<scorefloor>[^_]+))?)"
    r"_(?P<prior>uniform|clairvoyant_cut[^_]+|exp_g[^_]+|boltz_b[^_]+)"
    r"(?:_adaptive_scorer(?P<scorer>[a-z_]+?)_expl(?P<exploration>[^_]+)_adapt(?P<adaptation>[^_]+)"
    r"_rounds(?:(?P<rounds>\d+)|(?P<roundspolicy>dE)(?P<roundsthreshold>[^_]+?)(?:E2le(?P<estimatederrorthreshold>[^_]+?))?)(?:_tol(?P<tol>[^_]+))?(?P<enrichrounds>_enrichrounds)?(?P<spin>_spinS\d+)?(?P<explfirstround>_explfirstround)?"
    r"(?:_sectors(?P<sectors>\d+(?:-\d+)*))?(?:_expand(?P<expansions>\d+))?(?:_step(?P<step>\d+))?(?:_firstshare(?P<firstshare>[^_]+?))?"
    r"(?:_firstrounduniformfrac(?P<firstrounduniformfrac>[^_]+?))?"
    r"(?:_admit(?P<sectoradmissionscorer>D2state|rootDres|Dres)(?P<sectoradmissionthreshold>[^_]+?))?"
    rf"(?:_angleref(?P<encsfanglereference>{_regex_alternation_longest_first(EN_CSF_ANGLE_REFERENCE_OF_FILE_TOKEN)}))?"
    rf"(?:_donors(?P<encsfangledonorsource>{_regex_alternation_longest_first(EN_CSF_ANGLE_DONOR_SOURCE_OF_FILE_TOKEN)}))?"
    r"(?:_window(?P<window>\d+)_beta(?P<beta>[^_]+?)(?P<skipunfunded>_skipunfunded)?)?"
    r"(?P<noqsenseamp>_noqsenseamp)?)?"
    r"\.(?:csv|txt)$"
)


_PRIORS = {"uniform": "uniform", "clairvoyant_cut": "clairvoyant", "exp_g": "exp", "boltz_b": "boltzmann"}


def _prior(token: str) -> str:
    return next(label for prefix, label in _PRIORS.items() if token.startswith(prefix))


def parse_round_file(name: str) -> dict[str, Any] | None:
    """Knob values encoded in a round/allocation file name, keyed by registry knob names (per
    ``Knob.stem``); knobs that do not apply to the file's method are ``None``.

    ``sen_tag`` is main.py's ``_sen`` infix: the explicit set when ``--seniorities`` was
    given, else only ``max_seniority`` (so ``"10"`` is ambiguous with an explicit ``[10]``).
    The seed is not in the name; joins must use the file's directory as well.
    """
    match = ROUND_FILE.match(name)
    if not match:
        return None
    groups = match.groupdict()
    method = METHOD_OF_SCORER_FILE_TOKEN.get(groups["scorer"], groups["scorer"]) if groups["scorer"] else BASELINE
    out: dict[str, Any] = {"kind": groups["kind"], "sen_tag": groups["sen"], "method": method}
    for knob in KNOBS.values():
        stem = knob.stem
        if stem is None or stem.group == "sen":
            continue
        raw = groups[stem.group]
        if stem.flag is not None:
            value: Any = stem.flag if raw else not stem.flag
        elif stem.group == "prior":
            value = _prior(raw)
        else:
            value = knob.canonical(raw) if raw else stem.absent
        out[knob.name] = value if in_round_stem(knob, method) and knob.applies(out) else None
    if out.get("sector_expansions") is not None and out["sector_step"] is None:
        # a growth file written before --gradual_sector_growth (2026-10-07; recognised by its `_expand`) drops `_step2`
        out["sector_step"] = LEGACY_GROWTH_DEFAULT
    return out
