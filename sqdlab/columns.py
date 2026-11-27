"""Column schema of the tables sqdlab produces; producers, config validation and tests share it."""
from __future__ import annotations

from .registry import KNOBS

THETA_TIERS = ("direct", "donor", "pool", "discarded")
THETA_COLUMNS = tuple(f"theta_{t}" for t in THETA_TIERS)

# condition: the experiment's directory name; run_start: the driver's start hour, which orders re-processings of one sample;
# sample_jsonl: the record that drew the sample
PROVENANCE = ("condition", "group", "replicate", "method_dir", "pp_label", "kind", "seed", "sds_file",
              "jsonl", "line", "run_start", "sample_jsonl", "cache_dir")
SYSTEM = ("system", "frame", "fcidump")
KNOB_COLUMNS = ("method", *KNOBS)
# shots_used, rounds_used, stop_reason: what the sampling call spent and why it stopped (main.py's [ROUNDS] line);
# t_setup_not_read_from_the_cache: see load.SETUP_STAGES_A_CACHE_HIT_SKIPS
SAMPLING_OUTCOMES = ("dim_sampled", "t_sampling", "t_sample_total", "t_setup_not_read_from_the_cache", "theta_source", *THETA_COLUMNS,
                     "shots_used", "rounds_used", "stop_reason")
# S2 is <S^2> of the eigenvector before rotation: it belongs to E_before, not E_after
ENERGY_OUTCOMES = ("E_before", "E_after", "dim", "S2", "S2_before", "S2_after", "rot_converged", "rot_n_macro", "t_total", "t_diag")
OUTCOMES = (*ENERGY_OUTCOMES, *SAMPLING_OUTCOMES)
# dE, err: the _after deviation and error when a post-sampling rotation ran, else the _before ones;
# energy_reported = "before" takes the _before ones for every run
REFERENCE = ("E_ref", "dE_before", "dE_after", "err_before", "err_after", "dE", "err", "energy_reported")

RUN_COLUMNS = (*PROVENANCE, *SYSTEM, *KNOB_COLUMNS, *OUTCOMES)
# added by sqdlab.legacy.annotate to data older than the sweep manifest
LEGACY_COLUMNS = ("angles_lo", "angles_hi", "sampled_lo", "sampled_hi", "processed_lo", "processed_hi",
                  "mp2_clip_sensitive", "regime", "stale")
RESERVED = frozenset((*RUN_COLUMNS, *REFERENCE, *LEGACY_COLUMNS))

# one diagonalized sample set per (sample, processing) identity; see load._dedupe
IDENTITY = ("condition", "kind", "system", "frame", "group", "replicate", "seed", *KNOB_COLUMNS, "sds_file")
# replicates of one experimental cell differ only in replicate/seed/sample
CELL = ("condition", "system", "frame", "group", *KNOB_COLUMNS)

# pool_alpha_and_beta_strings: the split-spin solve in U x U, not A x B; soft_singlet_penalty: its lambda, 0 for any spin; both unrecorded = off
UCJ_COLUMNS = ("source", "system", "frame", "legacy", "replicate", "seed", "shots", "reps", "split_spins", "pool_alpha_and_beta_strings",
               "soft_singlet_penalty", "pp_rot", "tol",
               "ccsd_reference", "ccsd_converged", "ccsd_status", "ccsd_status_source",
               "E_before", "E_after", "S2_before", "S2_after", "dim", "dim_sampled", "t_total", "csv", "line")
