# Cost anatomy of main.py runs (2026-10-25 night, read-only)

Where the wall time and memory of a `main.py` run go, from logs only (nothing was rerun). Feeds
`docs/handoff_2026-10-26_proposals_bottleneck_lucj_krylov.md` §3.

- `collect_timings.py` → `timings.csv`: every `param_sweep_results*.jsonl` record from 2026-10-21 onward (15,252), its
  `[TIMING]` stages, execution time, bag dimension. Rotation time = `execution_time − [TIMING] total`, because `total` is
  printed before the rotation (`main.py` ~2367 vs ~2389). Threads pinned to 1 (`sqdlab/sweep.py`), 2-6 processes at once.
- `aggregate.py` → `timings_agg.csv`, `n2_10o_agg.csv`, `n2_14o_agg.csv`, `fe2s2_agg.csv`: medians per cell.
- `pt_cost.py` → `pt_cost.csv`: exact-PT scorer cost model, time ≈ c Σ_r N_cand,r × D_{r−1}.
- `rebuild_times.py` → `rebuild.csv`: psi_0-angle rebuild seconds from `round_summary` (`rebuild_seconds_*`; these replay the
  original run's seconds on a rebuild-cache hit).
- `mem_pids.py`: matches queue `memory_footprint*.log` PIDs to cells by duration.
- `rotation_convergence.py` → `rotation_convergence.csv`: per-iteration `[micro-CASSCF]` energies of the 258 N2 (10e,14o)
  end-to-end records (all hit the 20-iteration cap).
- `conn.py`, `masks.py`: Fe2S2 (22e,16o) excitation counts per determinant (4,235) and Hamiltonian-term mask catalog sizes.

Scripts were written and run from the session scratchpad; their hard-coded output paths point there.
