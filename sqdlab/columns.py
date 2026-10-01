"""Column schema of the tables sqdlab produces; producers, config validation and tests share it."""
from __future__ import annotations

from .registry import KNOBS

THETA_TIERS = ("direct", "donor", "pool", "discarded")
THETA_COLUMNS = tuple(f"theta_{t}" for t in THETA_TIERS)

# condition: the experiment (results-directory) name; run_start: the driver's start hour,
# from its JSONL file name (orders re-processings of one sample, see load._dedupe);
# sample_jsonl: the JSONL of the record that drew the sample (the row's own for full mode)
PROVENANCE = ("condition", "group", "replicate", "method_dir", "pp_label", "kind", "seed", "sds_file",
              "jsonl", "line", "run_start", "sample_jsonl", "cache_dir")
SYSTEM = ("system", "frame", "fcidump")
KNOB_COLUMNS = ("method", *KNOBS)
SAMPLING_OUTCOMES = ("dim_sampled", "t_sampling", "t_sample_total", "theta_source", *THETA_COLUMNS)
# S2 is <S^2> of the pre-rotation eigenvector, i.e. it describes E_before, not E_after
ENERGY_OUTCOMES = ("E_before", "E_after", "dim", "S2", "S2_before", "S2_after", "rot_converged", "rot_n_macro", "t_total", "t_diag")
OUTCOMES = (*ENERGY_OUTCOMES, *SAMPLING_OUTCOMES)
# dE, err: the reported deviation and error, the _after one where a post-sampling rotation ran (pp_rot != none), else the _before one;
# energy_reported = "before" reports the _before one for every run (the unrotated energy of rotated runs)
REFERENCE = ("E_ref", "dE_before", "dE_after", "err_before", "err_after", "dE", "err", "energy_reported")

RUN_COLUMNS = (*PROVENANCE, *SYSTEM, *KNOB_COLUMNS, *OUTCOMES)
# added by sqdlab.legacy.annotate for data produced before the sweep manifest existed
LEGACY_COLUMNS = ("angles_lo", "angles_hi", "sampled_lo", "sampled_hi", "processed_lo", "processed_hi",
                  "mp2_clip_sensitive", "regime", "stale")
RESERVED = frozenset((*RUN_COLUMNS, *REFERENCE, *LEGACY_COLUMNS))

# one diagonalized sample set per (sample, processing) identity; see load._dedupe
IDENTITY = ("condition", "kind", "system", "frame", "group", "replicate", "seed", *KNOB_COLUMNS, "sds_file")
# replicates of one experimental cell differ only in replicate/seed/sample
CELL = ("condition", "system", "frame", "group", *KNOB_COLUMNS)

UCJ_COLUMNS = ("source", "system", "frame", "legacy", "replicate", "seed", "shots", "reps", "split_spins", "pp_rot", "tol",
               "ccsd_reference", "ccsd_converged", "ccsd_status", "ccsd_status_source",
               "E_before", "E_after", "S2_before", "S2_after", "dim", "dim_sampled", "t_total", "csv", "line")
