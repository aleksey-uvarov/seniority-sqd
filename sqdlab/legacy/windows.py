"""When the code behind each legacy run was loaded, and the staleness tags that implies.

Data written before the sweep manifest records no git commit, so every run gets [lo, hi]
windows per clock (``history.CLOCKS``), inferred from its JSONL's name and times and, for
cached pair angles, from the UCSF cache entry it used; ``history.py`` turns them into
``stale`` tags and ``regime`` labels. :func:`annotate` adds ``columns.LEGACY_COLUMNS``.
"""
from __future__ import annotations

import json
import os
import re
from collections.abc import Mapping
from dataclasses import dataclass
from datetime import datetime, timedelta, tzinfo
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ..columns import THETA_TIERS
from ..config import Study
from ..layout import REPO_ROOT, display_path, repo_relative, run_tag_start
from ..load import LoadReport
from ..registry import KNOBS, is_contiguous, parse_senset, parse_space
from .history import CLOCKS, CODE_CHANGES, regime, stale_tags, window_cols

RESUME_SLACK = timedelta(minutes=10)   # driver start-up before its first config's main.py starts
ANGLE_GEN_SLACK = timedelta(hours=1)   # a UCSF cache entry's generating main.py started at most this early


def file_window(stat: os.stat_result, tag_start: datetime | None, tz: tzinfo, *, fresh: bool,
                first_record_seconds: float | None) -> tuple[datetime | None, datetime | None]:
    """[lo, hi] bounds on when the code behind a driver JSONL's records was loaded.

    The driver stamps the file name with its start hour, then appends one record per
    finished config, possibly for hours; every config runs a fresh main.py, so records can
    straddle a code change. ``hi`` is the last append (the mtime of the fully read file); a
    later checkout that touches the file only widens the window. ``lo`` is the start hour,
    tightened by the file's birth time when that lies in the hour: for a ``fresh`` run the
    driver creates the file before any config starts, but a resumed run (earlier JSONLs in
    the directory) creates it at its first append, so the start is then backed off by that
    first record's run time and ``RESUME_SLACK`` (or not tightened at all when that run time
    is unknown). Untagged files get ``lo = None``: their birth time may be a copy's. The
    driver's clock must be ``tz``.
    """
    hi = datetime.fromtimestamp(stat.st_mtime, tz)
    if tag_start is None:
        return None, hi
    lo = tag_start
    birth = getattr(stat, "st_birthtime", None)
    if birth is not None and (fresh or first_record_seconds is not None):
        born = datetime.fromtimestamp(birth, tz)
        if not fresh:
            born -= timedelta(seconds=first_record_seconds) + RESUME_SLACK
        if tag_start <= born < tag_start + timedelta(hours=1):
            lo = born
    return lo, max(hi, lo)


def _first_record_seconds(path: Path) -> float | None:
    """Run time of the file's first record, or None when unknown."""
    try:
        with path.open() as fh:
            seconds = float(json.loads(fh.readline()).get("execution_time"))
    except (OSError, ValueError, TypeError, AttributeError):
        return None
    return None if np.isnan(seconds) else seconds


def _jsonl_window(rel: str, tz: tzinfo, report: LoadReport, scope: str) -> tuple[Any, Any]:
    path = REPO_ROOT / rel
    try:
        stat = path.stat()
    except OSError:
        report.add(scope, "vanished_file", rel)
        return pd.NaT, pd.NaT
    tag_start = run_tag_start(path, tz)
    if tag_start is not None and datetime.fromtimestamp(stat.st_mtime, tz) < tag_start:
        report.add(scope, "clock_mismatch", f"{rel}: last written before its own start tag "
                                            "(is study.timezone the driver's clock?)")
    # the driver created the file at start-up unless an earlier JSONL there made it resume
    siblings = [run_tag_start(p, tz) for p in path.parent.glob("*.jsonl") if p != path]
    fresh = all(other is not None and tag_start is not None and other > tag_start for other in siblings)
    lo, hi = file_window(stat, tag_start, tz, fresh=fresh, first_record_seconds=_first_record_seconds(path))
    return (pd.NaT if lo is None else lo), hi


# ── when the pair angles were generated (UCSF cache lookup) ─────────────────────

# Key fields added to csf_ucsf_cache keys over time, with the value an entry written before
# each existed implies: MP2 angles, no psi_ref sector, and (en-csf) the always-on MP2 fallback.
LEGACY_KEY_DEFAULTS = {"pair_amplitude_source": "mp2", "theta_ref_seniority": None,
                       "supplement_en_by_mp2": KNOBS["supplement_mp2"].read({})}


def _key(fields: Mapping[str, Any]) -> str:
    return json.dumps(dict(fields), sort_keys=True)


def _legacy_spellings(fields: Mapping[str, Any]) -> list[str]:
    """``fields`` and every spelling an older entry would have had: any earlier
    ``cache_version``, and without any subset of the later-added fields whose value equals
    what their absence implied."""
    droppable = [k for k, v in LEGACY_KEY_DEFAULTS.items() if k in fields and fields[k] == v]
    versions = range(1, int(fields.get("cache_version", 1)) + 1)
    spellings = []
    for version in versions:
        for mask in range(1 << len(droppable)):
            dropped = {k for bit, k in enumerate(droppable) if mask >> bit & 1}
            spelled = {k: v for k, v in fields.items() if k not in dropped}
            if "cache_version" in spelled:
                spelled["cache_version"] = version
            spellings.append(_key(spelled))
    return spellings


def fcidump_header(path: Path) -> tuple[int, int]:
    """(NORB, NELEC) from a FCIDUMP's namelist header."""
    with Path(path).open(errors="replace") as fh:
        head = fh.read(4096)
    values = {k.upper(): int(v) for k, v in re.findall(r"\b(NORB|NELEC)\s*=\s*(\d+)", head, re.I)}
    if "NORB" not in values or "NELEC" not in values:
        raise ValueError(f"{path}: no NORB/NELEC in the FCIDUMP header")
    return values["NORB"], values["NELEC"]


@lru_cache(maxsize=None)
def _sidecar_fingerprint(angles: str, orbene: str, fcidump: str, orbene_file: str | None) -> str | None:
    """main.py hashes the orbital-energy sidecar into the key only for MP2 angles read from one."""
    if angles != "mp2" or orbene not in ("auto", "sidecar"):
        return None
    import csf_ucsf_cache
    import main

    sidecar = main._resolve_sidecar_path(str(REPO_ROOT / fcidump), str(REPO_ROOT / orbene_file) if orbene_file else None)
    return csf_ucsf_cache.file_fingerprint(sidecar) if sidecar else None


_KEY_INPUTS = ("fcidump", "orbene_file", "csf_space", "ucsf_space", "senset", "angles", "theta_ref",
               "supplement_mp2", "orbene", "mp2_thrsh", "avo", "csf_span_weight_threshold")


def _expected_keys(row: Mapping[str, Any]) -> frozenset[str]:
    """Every key spelling the run's UCSF lookup may have matched (memoized per key inputs)."""
    return _expected_keys_for(*(None if pd.isna(row.get(c)) else row[c] for c in _KEY_INPUTS))     # no screen column: unscreened


@lru_cache(maxsize=None)
def _expected_keys_for(fcidump: str, orbene_file: str | None, csf_space: str, ucsf_space: str, senset: str,
                       angles: str, theta_ref: str | None, supplement_mp2: bool | None, orbene: str,
                       mp2_thrsh: float, avo: bool, csf_span_weight_threshold: float | None = None) -> frozenset[str]:
    """Key spellings built with the cache's own key functions (both seniority spellings, since
    the record keeps only the canonical set)."""
    import csf_ucsf_cache
    import per_csf_thetas

    path = REPO_ROOT / fcidump
    norb, nelec = fcidump_header(path)
    fingerprint = _file_fingerprint(str(path))
    lo, hi = parse_space(csf_space)
    ulo, uhi = parse_space(ucsf_space)
    theta = theta_ref
    if theta == "max":
        theta = per_csf_thetas.max_attainable_seniority(hi - lo + 1, nelec - 2 * lo)
    elif theta is not None and theta != "hf":
        theta = int(theta)
    seniorities = list(parse_senset(senset))
    spellings = [(seniorities, seniorities[-1])] + ([(None, seniorities[-1])] if is_contiguous(senset) else [])
    keys: set[str] = set()
    for explicit, max_sen in spellings:
        _, csf_fields = csf_ucsf_cache.csf_cache_key(fingerprint, nelec, norb, lo, hi, explicit, max_sen)
        _, fields = csf_ucsf_cache.ucsf_cache_key(
            csf_fields, orbene, _sidecar_fingerprint(angles, orbene, fcidump, orbene_file), ulo, uhi,
            float(mp2_thrsh), bool(avo), pair_amplitude_source=angles, theta_ref_seniority=theta,
            supplement_en_by_mp2=bool(supplement_mp2), csf_span_weight_threshold=csf_span_weight_threshold)
        keys.update(_legacy_spellings(fields))
    return frozenset(keys)


@lru_cache(maxsize=None)
def _file_fingerprint(path: str) -> str:
    import csf_ucsf_cache

    return csf_ucsf_cache.file_fingerprint(path)


@dataclass(frozen=True)
class _CacheEntry:
    tiers: Mapping[str, float]
    generated: datetime


class _CacheIndex:
    """UCSF cache entries by (cache family, exact key). A family is a cache directory plus its
    renamed (purged) siblings sharing its name's first token (``ucsf_cache_STALE_*``)."""

    def __init__(self, tz: tzinfo, report: LoadReport) -> None:
        self.tz, self.report = tz, report
        self.entries: dict[tuple[Path, str], list[_CacheEntry]] = {}
        self._families: dict[str, tuple[Path, ...]] = {}
        self._scanned: set[Path] = set()

    def family(self, cache_dir: str) -> tuple[Path, ...]:
        if cache_dir not in self._families:
            cache = REPO_ROOT / repo_relative(cache_dir)
            prefix = cache.name.split("_")[0]
            try:
                roots = tuple(sorted(p for p in cache.parent.iterdir() if p.is_dir() and p.name.startswith(prefix)))
            except OSError as exc:
                self.report.add("ucsf_cache", "unreadable_dir", f"{display_path(cache.parent)}: {exc.strerror}")
                roots = ()
            for root in roots:
                self._scan(root)
            self._families[cache_dir] = roots
        return self._families[cache_dir]

    def _scan(self, root: Path) -> None:
        if root in self._scanned:
            return
        self._scanned.add(root)
        try:
            candidates = sorted(e for e in root.iterdir() if e.name.startswith("ucsf__"))
        except OSError as exc:
            self.report.add("ucsf_cache", "unreadable_dir", f"{display_path(root)}: {exc.strerror}")
            return
        for entry in candidates:
            try:
                manifest_path = entry / "manifest.json"
                manifest = json.loads(manifest_path.read_text())
                # earliest evidence of generation: a rename (purge) keeps both timestamps
                born = min(t for t in (getattr(entry.stat(), "st_birthtime", None), manifest_path.stat().st_mtime) if t)
                key = _key(manifest["key_fields"])
            except (OSError, ValueError, KeyError, TypeError):
                self.report.add("ucsf_cache", "unreadable_entry", display_path(entry))
                continue
            summary = manifest.get("theta_summary") or {}
            tiers = {t: summary[t] for t in THETA_TIERS if t in summary}
            self.entries.setdefault((root, key), []).append(_CacheEntry(tiers, datetime.fromtimestamp(born, self.tz)))

    def generations(self, cache_dir: str, keys: set[str], row: Mapping[str, Any]) -> list[datetime]:
        """Generation times of the entries this row could have used (tiers agreeing: a cache hit
        re-emits the entry's theta summary)."""
        found = []
        for root in self.family(cache_dir):
            for key in keys:
                for entry in self.entries.get((root, key), ()):
                    if all(pd.isna(row.get(f"theta_{t}")) or row.get(f"theta_{t}") == n for t, n in entry.tiers.items()):
                        found.append(entry.generated)
        return sorted(found)


def _mp2_clip_sensitivity(runs: pd.DataFrame) -> pd.Series:
    """``probes.mp2_clip_sensitive`` for MP2-angle rows (None elsewhere, and where the orbital-energy source can no longer be read)."""
    from .probes import mp2_clip_sensitive

    out = pd.Series(None, index=runs.index, dtype=object)
    mp2 = runs["angles"].eq("mp2")
    for (fcidump, orbene, orbene_file, csf), idx in runs[mp2].groupby(
            ["fcidump", "orbene", "orbene_file", "csf_space"], dropna=False).groups.items():
        lo, hi = parse_space(csf)
        try:
            out[idx] = mp2_clip_sensitive(fcidump, orbene, orbene_file if isinstance(orbene_file, str) else None, lo, hi)
        except (ValueError, OSError):      # an orbital-energy source that is forbidden (correlated FFP/CASSCF energies) or gone: unknown, not False
            continue
    return out


def _angle_window(row: Mapping[str, Any], gens: list[datetime]) -> tuple[Any, Any]:
    """[lo, hi] for one run given the generation times of its candidate cache entries."""
    lo, hi = row["sampled_lo"], row["sampled_hi"]
    usable = [g for g in gens if pd.isna(hi) or g <= hi]
    if not usable:
        return pd.NaT, hi
    if row["theta_source"] == "cache":
        used = usable[-1] if pd.notna(lo) and usable[-1] <= lo else usable[0]
        return used - ANGLE_GEN_SLACK, usable[-1]
    # source unknown: an entry was reused, or the angles were computed during the run
    earliest = usable[0] - ANGLE_GEN_SLACK
    return (min(earliest, lo) if pd.notna(lo) else earliest), hi


def _angle_windows(runs: pd.DataFrame, study: Study, report: LoadReport) -> pd.DataFrame:
    """[angles_lo, angles_hi]: when the code that generated a run's pair angles was loaded.

    Only rows some ``angles``-clock CodeChange affects are looked up; the rest keep their
    sampling window, as do rows whose angles were computed during the run. Cached angles date
    from their UCSF cache entry (the key holds inputs only, no code version, so an entry
    outlives later fixes), backed off by ``ANGLE_GEN_SLACK`` because the generating process
    loaded its code before writing. If no entry is found the lower bound is unknown.
    """
    runs = runs.copy()
    runs["angles_lo"], runs["angles_hi"] = runs["sampled_lo"], runs["sampled_hi"]
    affected = pd.Series(False, index=runs.index)
    for change in CODE_CHANGES:
        if change.clock == "angles":
            affected |= change.affects(runs)
    # without a cache directory the angles were computed during the run
    lookup = affected & runs["theta_source"].ne("computed") & runs["cache_dir"].notna()
    if not lookup.any():
        return runs
    index = _CacheIndex(study.timezone, report)
    windows = []
    for _, row in runs.loc[lookup].iterrows():
        try:
            keys = _expected_keys(row)
        except (OSError, ValueError) as exc:
            report.add(row["condition"], "angles_key_unavailable", f"{row['jsonl']}:{row['line']}: {exc}")
            windows.append((pd.NaT, row["sampled_hi"]))
            continue
        gens = index.generations(row["cache_dir"], keys, row)
        window = _angle_window(row, gens)
        if pd.isna(window[0]):
            report.add(row["condition"], "angles_cache_entry_not_found", f"{row['jsonl']}:{row['line']}")
        windows.append(window)
    lows, highs = zip(*windows)
    # assigned as aligned tz-aware Series: an all-NaT .to_numpy() is tz-naive and pandas refuses it in the UTC column
    runs.loc[lookup, "angles_lo"] = pd.to_datetime(pd.Series(lows, index=runs.index[lookup], dtype=object), utc=True)
    runs.loc[lookup, "angles_hi"] = pd.to_datetime(pd.Series(highs, index=runs.index[lookup], dtype=object), utc=True)
    return runs


def annotate(runs: pd.DataFrame, study: Study, report: LoadReport) -> pd.DataFrame:
    """``runs`` plus ``columns.LEGACY_COLUMNS``: code-time windows, ``regime`` and ``stale``.

    The processing window is the run's own JSONL's; the sampling window is that of the
    JSONL that sampled it (``sample_jsonl``), unknown when the sample was not found."""
    runs = runs.copy()
    files = {f for f in pd.concat([runs["jsonl"], runs["sample_jsonl"]]).dropna()}
    windows = {f: _jsonl_window(f, study.timezone, report, "legacy") for f in sorted(files)}
    unknown = (pd.NaT, pd.NaT)
    runs["processed_lo"], runs["processed_hi"] = zip(*(windows.get(f, unknown) for f in runs["jsonl"]))
    runs["sampled_lo"], runs["sampled_hi"] = zip(*(windows.get(f, unknown) if isinstance(f, str) else unknown
                                                   for f in runs["sample_jsonl"]))
    for clock in CLOCKS:
        for col in window_cols(clock):
            if col in runs:
                runs[col] = pd.to_datetime(runs[col], utc=True)
    runs["mp2_clip_sensitive"] = _mp2_clip_sensitivity(runs)
    runs = _angle_windows(runs, study, report)
    for col in window_cols("angles"):
        runs[col] = pd.to_datetime(runs[col], utc=True)
    runs["regime"] = regime(runs)
    runs["stale"] = stale_tags(runs)
    return runs
