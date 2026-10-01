"""Result-changing commits, and the staleness and regime labels they imply for each run.

Legacy triage for data without a sweep manifest; see ``sqdlab/legacy/__init__.py``.
Every run carries a [lo, hi] window per clock (``CLOCKS``) bounding when the code of
that stage was loaded. A :class:`CodeChange` marks runs whose window lies wholly inside its
*stale region* (``tag``) or straddles its boundary (``tag?``). A ``fix`` makes everything
before it stale; a ``regression`` makes everything from it until its repair stale (``until``,
open while unrepaired), which also models a change later reverted. ``at`` is when the commit
entered the branch the sweeps ran from: its commit time on the first-parent line, else its
merge time. Sweeps run from the working tree, where code may predate its commit, so a
window straddling ``at`` is reported as ``tag?`` rather than guessed.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import KW_ONLY, dataclass
from datetime import datetime
from typing import Literal, get_args

import numpy as np
import pandas as pd

from ..registry import methods_where, parse_senset

# [lo, hi] bounds on when the code of each stage of a run was loaded (sqdlab.legacy.windows)
Clock = Literal["angles", "sampled", "processed"]
CLOCKS: tuple[Clock, ...] = get_args(Clock)


def window_cols(clock: Clock) -> tuple[str, str]:
    return f"{clock}_lo", f"{clock}_hi"


@dataclass(frozen=True)
class CodeChange:
    tag: str
    commit: str
    at: datetime
    clock: Clock
    predicate: Callable[[pd.DataFrame], pd.Series]
    _: KW_ONLY
    kind: Literal["fix", "regression"] = "fix"
    until: datetime | None = None      # a regression's repair (or revert); None while unrepaired
    note: str = ""

    @property
    def stale_region(self) -> tuple[datetime | None, datetime | None]:
        return (None, self.at) if self.kind == "fix" else (self.at, self.until)

    def affects(self, df: pd.DataFrame) -> pd.Series:
        return self.predicate(df).fillna(False).astype(bool)


def _en_csf(df: pd.DataFrame) -> pd.Series:
    return df["angles"].eq("en-csf")


def _mp2_clipped(df: pd.DataFrame) -> pd.Series:
    return df["angles"].eq("mp2") & df["mp2_clip_sensitive"].fillna(False).astype(bool)


def _enriched_with_sen2(df: pd.DataFrame) -> pd.Series:
    """Spin completion ran on seniority-2 determinants (not filtered out by ``sen_gt``)."""
    has_two = df["senset"].fillna("").map(lambda s: bool(s) and 2 in parse_senset(s))
    kept = df["sen_gt"].isna() | df["sen_gt"].lt(2)
    return df["enrich"].fillna(False).astype(bool) & has_two & kept


GAUGE_SENSITIVE = methods_where(lambda m: m.gauge_sensitive)
ADAPTIVE = methods_where(lambda m: m.adaptive)

SCORER_GAUGE_FIX = CodeChange(
    "scorer_gauge_fix", "802f1d7a", datetime.fromisoformat("2026-09-14T02:13:44-04:00"), "sampled",
    lambda df: df["method"].isin(GAUGE_SENSITIVE),
    note="pyci/Helm per-determinant phase fix + closed-form LOO (docs/adaptive_scorer_gauge_and_floors.md)")

CODE_CHANGES: tuple[CodeChange, ...] = (
    CodeChange("mp2_clip_threshold", "b5916a3a", datetime.fromisoformat("2026-09-01T18:16:33-04:00"), "angles",
               _mp2_clipped, kind="regression",
               note="MP2 near-degeneracy clip lowered 1e-4 -> 1e-5; 1e-4 is the intended value (manuscript). "
                    "Set `until` to the commit that restores it."),
    SCORER_GAUGE_FIX,
    CodeChange("en_csf_donor_bidirectional", "447ad428", datetime.fromisoformat("2026-09-19T16:22:01-04:00"),
               "angles", _en_csf, note="connected_donor_seniorities made bidirectional"),
    CodeChange("en_csf_donor_table", "259d027c", datetime.fromisoformat("2026-09-21T02:30:05-04:00"), "angles",
               _en_csf, kind="regression", until=datetime.fromisoformat("2026-09-24T01:38:17-04:00"),
               note="donor theta table built with l_pair_ex=True; reverted to False by d5f0eabf"),
    CodeChange("en_csf_psi_ref_sampled_space", "d5f0eabf", datetime.fromisoformat("2026-09-24T01:38:17-04:00"),
               "angles", _en_csf, note="psi_ref drawn from the sampled CSF space; `discarded` split out of `pool`"),
    CodeChange("en_csf_pool_unpruned", "1080cab1", datetime.fromisoformat("2026-09-24T19:53:57-04:00"), "angles",
               lambda df: _en_csf(df) & df["mp2_thrsh"].fillna(0.0).gt(0.0),
               note="(i,a) pool no longer pruned by MP2 amplitude; a no-op at mp2_ampld_thrsh=0; merged by 54e32042"),
    CodeChange("ucsf_order_deterministic", "970c2eaa", datetime.fromisoformat("2026-09-25T19:32:30-04:00"),
               "angles", lambda df: df["angles"].notna(),
               note="pair order of every UCSF was a random draw (ARPACK start vector); now fixed and tie-broken "
                    "(select_ia_pairs_parallel.lowest_eigenpair/order_by_improvement; csf_ucsf_cache v2). "
                    "In the working tree from the time given; committed 2026-09-30 as 970c2eaa."),
    CodeChange("sen2_enrichment_fix", "caf1c0ae", datetime.fromisoformat("2026-09-24T19:58:59-04:00"),
               "processed", _enriched_with_sen2,
               note="seniority-2 spin completion keeps the sampled determinant; merged by 7fd4530e"),
)
CHANGES = {change.tag: change for change in CODE_CHANGES}

# Not a CodeChange: the switch of the adaptive round loop from 1e-4 interior / 1e-8 final
# solves to one tolerance for every round (ce8462eb) had no measurable effect on the
# energies (docs/adaptive_scorer_gauge_and_floors.md section 6); it only splits regime A/B.
ROUND_TOLERANCE_UNIFORM = datetime.fromisoformat("2026-09-14T02:25:06-04:00")


def classify(lo: pd.Series, hi: pd.Series, start: datetime | None, end: datetime | None) -> pd.Series:
    """Where each [lo, hi] window lies relative to the region [start, end) (open where None):
    ``"inside"``, ``"outside"`` or ``"straddle"``; unknown bounds count as straddling."""
    start_ts = None if start is None else pd.Timestamp(start).tz_convert("UTC")
    end_ts = None if end is None else pd.Timestamp(end).tz_convert("UTC")
    inside = pd.Series(True, index=lo.index)
    outside = pd.Series(False, index=lo.index)
    if start_ts is not None:
        inside &= lo.ge(start_ts)
        outside |= hi.lt(start_ts)
    if end_ts is not None:
        inside &= hi.lt(end_ts)
        outside |= lo.ge(end_ts)
    return pd.Series(np.select([inside, outside], ["inside", "outside"], "straddle"), index=lo.index)


def stale_tags(df: pd.DataFrame) -> pd.Series:
    """';'-joined tags per row: ``tag`` when the run's code certainly lies in the change's
    stale region, ``tag?`` when its window straddles the region's boundary (or is unknown)."""
    columns = []
    for change in CODE_CHANGES:
        where = classify(*(df[c] for c in window_cols(change.clock)), *change.stale_region)
        affected = change.affects(df)
        columns.append(np.select([affected & where.eq("inside"), affected & where.eq("straddle")],
                                 [change.tag, f"{change.tag}?"], ""))
    return pd.Series([";".join(t for t in row if t) for row in zip(*columns)], index=df.index, dtype=object)


def regime(df: pd.DataFrame) -> pd.Series:
    """docs/adaptive_scorer_gauge_and_floors.md section 6, per sampling window.

    Gauge-sensitive scorers: A = pre-fix with the split round tolerance, B = pre-fix with one
    tolerance, C = fixed. Other adaptive scorers depend only on the tolerance scheme: A (split)
    or BC (one tolerance). Non-adaptive methods: ``-``. Undecidable windows: ``ambiguous``.
    """
    lo, hi = (df[c] for c in window_cols("sampled"))
    gauge = classify(lo, hi, *SCORER_GAUGE_FIX.stale_region)
    split_era = classify(lo, hi, None, ROUND_TOLERANCE_UNIFORM)
    explicit_tol = df["tol"].notna()
    split = ~explicit_tol & split_era.eq("inside")
    single = explicit_tol | split_era.eq("outside")
    sensitive = df["method"].isin(GAUGE_SENSITIVE)
    adaptive = df["method"].isin(ADAPTIVE)
    pre_fix = sensitive & gauge.eq("inside")
    rules = [(~adaptive, "-"), (sensitive & gauge.eq("outside"), "C"), (pre_fix & split, "A"), (pre_fix & single, "B"),
             (~sensitive & split, "A"), (~sensitive & single, "BC")]
    labels = np.select([condition for condition, _ in rules], [label for _, label in rules], "ambiguous")
    return pd.Series(labels, index=df.index)
