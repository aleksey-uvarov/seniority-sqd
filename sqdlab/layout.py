"""Directory and file names shared by the sweep orchestrator and the loaders, laid out as::

    <experiment>/<group>/replicate_<N>/<method>/Results_<tag>_stretch/                    samples, round files
    <experiment>/<group>/replicate_<N>/<method>/Results_<tag>_stretch/[pp_<label>/]Results_<tag>_stretch/   processing
    <experiment>/<group>/replicate_<N>/Results_<tag>_stretch/standard_sqd_results_*.csv   UCJ-SQD

``<group>`` is a system and one value of each split knob (absent in the H2O data); ``<tag>`` is the FCIDUMP's stretch (``1.10A``).
"""
from __future__ import annotations

import os
import re
import fcntl
from contextlib import contextmanager
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass
from functools import lru_cache
from datetime import datetime, tzinfo
from pathlib import Path
from typing import Any

from en_csf_angle_options import EN_CSF_ANGLE_DONOR_SOURCE_OF_FILE_TOKEN, EN_CSF_ANGLE_REFERENCE_OF_FILE_TOKEN
from seed_reference_name import name_errors as seed_reference_name_errors

from .registry import BASELINE, KNOBS, LEGACY_GROWTH_DEFAULT, METHOD_OF_SCORER_FILE_TOKEN, in_round_stem

REPO_ROOT = Path(__file__).resolve().parents[1]
DRIVER = REPO_ROOT / "experiments" / "parameter_sweep_naive_grid_search.py"
UCJ_DRIVER = REPO_ROOT / "experiments" / "parameter_sweep_standard_sqd.py"


@contextmanager
def report_lock(output: Path) -> Iterator[None]:
    """Hold ``output``'s lock while one analysis command writes into it; RuntimeError when another holds it."""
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
    """The driver's folder tag of a geometry, a copy of its ``extract_stretch_distance`` (which imports pyscf); a test keeps them equal."""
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
    """Where the post-processing pass writes; the driver adds its own ``Results_<tag>_stretch``."""
    return Path(samples) / f"pp_{pp_label}" if pp_label else Path(samples)


def ucj_replicate_dir(experiment_dir: Path, group: str, replicate: int) -> Path:
    """UCJ-SQD output of one replicate; the UCJ driver adds ``Results_<tag>_stretch/``."""
    return Path(experiment_dir) / group / f"replicate_{replicate}"


@dataclass(frozen=True)
class RunLocation:
    """Where a result file sits in its experiment directory."""
    group: str
    replicate: int
    method_dir: str
    results_tag: str
    pp_label: str | None


def locate(condition_dir: Path, path: Path) -> RunLocation | None:
    """A result file's position inside ``condition_dir``, None off the convention; without a group level (H2O) the group is the tag."""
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
    """Repo-relative form of a path recorded on any machine or checkout.

    A foreign path is cut at ``hamiltonians/``, or, when absolute, at ``experiments/``; any other is returned unchanged.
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
    """Files under ``root`` ending in ``suffixes``, sorted, outside directories named with an ``exclude`` token.

    Unlike ``Path.rglob``, which swallows OSError, skipped and unreadable directories go to ``on_event(event, detail)``.
    """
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


# The names of main.py's round files (its `_fname_stem`): ROUND_FILE is the one place to update when they change;
# test_sqdlab.py::test_every_round_file_on_disk_parses (long) parses every such file on disk.
ROUND_FILE_KINDS = ("round_history", "round_summary", "shot_allocation", "ucsf_states")


def _regex_alternation_longest_first(tokens: Iterable[str]) -> str:
    """A regex alternation of file-name tokens, the longest first (``psi0cap`` before ``psi0``)."""
    return "|".join(sorted(map(re.escape, tokens), key=len, reverse=True))


ROUND_FILE = re.compile(
    rf"^(?P<kind>{'|'.join(ROUND_FILE_KINDS)})_(?P<mol>.+?)"
    r"_csf(?P<csf>\d+-\d+)(?:_ucsf(?P<ucsf>\d+-\d+))?"
    r"_sen(?P<sen>\d+(?:-\d+)*)_shots(?:(?P<shots>\d+)|(?P<shotspolicy>bmin|bmax|btop)(?P<fixedshots>\d+)(?:f(?P<scorefloor>[^_]+))?)"
    r"_(?P<prior>uniform|clairvoyant_cut[^_]+|exp_g[^_]+|boltz_b[^_]+)"
    r"(?:_adaptive_scorer(?P<scorer>[a-z_]+?)_expl(?P<exploration>[^_]+)_adapt(?P<adaptation>[^_]+)"
    r"_rounds(?:(?P<rounds>\d+)|(?P<roundspolicy>dE)(?P<roundsthreshold>[^_]+?)(?:E2le(?P<estimatederrorthreshold>[^_]+?))?)(?:_tol(?P<tol>[^_]+))?(?P<enrichrounds>_enrichrounds)?(?P<spin>_spinS\d+)?(?P<explfirstround>_explfirstround)?"
    # the seed determinant's name (seed_reference_name): tried last and shortest, so no other token is read as a name
    r"(?:_sectors(?P<sectors>\d+(?:-\d+)*))?(?:_(?P<seedreferencename>[A-Za-z0-9]+(?:_[A-Za-z0-9]+)*?))??"
    r"(?:_expand(?P<expansions>\d+))?(?:_step(?P<step>\d+))?(?:_firstshare(?P<firstshare>[^_]+?))?"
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
    """The prior's label of its file token (``exp_g0.5`` -> ``exp``)."""
    return next(label for prefix, label in _PRIORS.items() if token.startswith(prefix))


def parse_round_file(name: str) -> dict[str, Any] | None:
    """Knob values in a round-file name, by registry knob name; a knob that does not apply to the file's method is None.

    ``sen_tag`` is the explicit set, or only the largest seniority (``"10"`` is ambiguous). The seed is in the directory only.
    """
    match = ROUND_FILE.match(name)
    if not match:
        return None
    groups = match.groupdict()
    if groups["seedreferencename"] is not None and seed_reference_name_errors(groups["seedreferencename"]):
        return None      # a token main.py never writes, read as a name: not a round file of this layout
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
        # an old growth file, recognised by its `_expand`, leaves out `_step2`
        out["sector_step"] = LEGACY_GROWTH_DEFAULT
    return out
