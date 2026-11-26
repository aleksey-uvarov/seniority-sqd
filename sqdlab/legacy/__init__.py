"""Triage of data written before the sweep manifest: when each legacy run's code was loaded, and the stale tags and regime labels
that implies. Temporary: new data takes its provenance from ``sweep_manifest.jsonl``, so build nothing new on it."""
from .windows import annotate

__all__ = ["annotate"]
