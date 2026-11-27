# Random-CR under the soft singlet penalty (2026-11-26)

Owner, 2026-11-26: "benchmarks should enforce singlet baseline"; "soft penalty, record when result is spin contaminated". Bug ledger O-52.

## Declaration

- **What.** `random_cr_sqd.py --soft_singlet_penalty 0.2` (written out in every command): each recovery iteration solved for the lowest
  root of H + λ(P S² P)², λ = 0.2 Ha (Robledo-Moreno et al. 2025, Eq. 12), S² restricted to the solved space, its ⟨H⟩ reported; the next
  recovery reads that root's occupancies. The solve: `standard_sqd.lowest_root_with_soft_singlet_penalty` (dense up to 400
  determinants, else Davidson preconditioned exactly in S² inside each spatial configuration).
- **Arms**, one folder each, the any-spin arms' systems, seeds (the grid's replicate seeds) and shot levels, 7 replicates, 5 recovery
  iterations, carryover off, the aufbau reference added:
  `random_cr/` (A × B, 10-10,000 draws), `random_cr_pooled_alpha_and_beta_strings/` (U × U, 10-10,000),
  `random_cr_sampled_determinants_only/` (the span of the configurations, 100-100,000).
- **Launch.** `launch_the_three_arms.sh` (the three arms in a row, 4 runs at a time, 2 threads each; `../run_random_cr.py`). Each arm's
  `code_state_<launch>/` holds HEAD and `git diff HEAD`; each run's manifest record has the sha256 of `random_cr_sqd.py`, `standard_sqd.py`
  and `utils_sample_reallocation_optimized.py` (per run since the pooled arm; the first two arms record the launch's).
- **Code during `random_cr/`.** A fix that touches no penalized solve (contiguous vectors into PySCF, bug ledger R-57) landed while it ran:
  three of its runs (started before and after) rerun on the launch's tree (HEAD + its patch) and on the fixed one give the stored rows bit
  for bit.

## Result

- 952 of 952 runs exited 0 (compute 1.5, 0.9, 1.9 h; the longest run 89 s). The first penalized arm, on the earlier solve, stalled
  (`../random_cr_soft_singlet_penalty/`, superseded, deleted on 2026-11-27).
- Read by `../build_baseline_runs_table.py` into `../baseline_runs.csv` (columns `soft_singlet_penalty`, `S2`); `../readout_baselines.md`
  lists every point with its largest ⟨S²⟩ and the seeds above 0.1.
- At the last iteration, mean error over 7 seeds, mHa, any spin → singlet:

  | arm, draws | N2 1.10 Å | 1.50 Å | 2.50 Å | [2Fe-2S] |
  |---|---|---|---|---|
  | A × B, 100 | 58 → 62 | 105 → 112 | 139 → 278 | 14 → 338 |
  | A × B, 300 | 13 → 17 | 22 → 24 | 45 → 108 | 4.8 → 212 |
  | U × U, 300 | 1.4 → 1.8 | 5.6 → 6.8 | 5.6 → 16 | 17 → 139 |
  | span, 10,000 | 17 → 17 | 61 → 51 | 97 → 156 | 3.7 → 289 |
  | span, 100,000 | 0.29 → 0.28 | 5.0 → 6.0 | 1.8 → 2.0 | 1.4 → 176 |

  From 5,000 draws the product arms reach FCI (largest error 0.9 µHa; 2,000 draws: 70 µHa). Where the any-spin roots were not singlets the singlet
  costs most: N2 2.50 Å and [2Fe-2S]. On [2Fe-2S] a random subset of the 63,504 determinants cannot hold a singlet of its open shells:
  at iteration 0 (the same draws in both arms) the singlet lies 395-480 mHa above FCI against 206-267 mHa for any spin.
- Spin: ⟨S²⟩ at the last iteration ≤ 0.1 in 299 of 336 (A × B), 333 of 336 (U × U) and 251 of 280 (span) runs; the largest 1.0 (a triplet
  the penalty did not lift, small spaces).
