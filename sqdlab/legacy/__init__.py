"""Triage of data written before the sweep manifest existed. Temporary.

Such data records no git commit, so ``windows.annotate`` infers when each run's code was
loaded (file names and times, UCSF cache entries) and ``history.CODE_CHANGES`` turns that
into ``stale`` tags and A/B/C ``regime`` labels (docs/adaptive_scorer_gauge_and_floors.md
section 6); ``probes`` checks MP2-clip sensitivity. The report only uses them for warnings.

Delete this package once the re-runs replace the legacy data: new data takes its provenance
from ``sweep_manifest.jsonl`` (argv, commit, dirty flag, times). Build nothing new on it.
"""
from .windows import annotate

__all__ = ["annotate"]
