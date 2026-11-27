# UCJ-SQD under the soft singlet penalty (2026-11-26)

Owner: "rerun all the UCJ-SQD benchmarks with this updated procedure, with and without split spins (if necessary)".

## Declaration

- **What.** `standard_sqd.py --split_spins` with `--soft_singlet_penalty 0.2` (written out; the default since 2026-11-26): the lowest
  root of H + λ(P S² P)² in the product of strings, its ⟨H⟩ reported (Robledo-Moreno et al. 2025, Eq. 12; bug ledger O-52).
- **Arms.** U × U (pooled) and A × B, UCJ reps 3, shots 1e2-1e7, replicates 1-7, N2 (10e,10o) 1.10, 1.50, 2.50 Å (HF frame) and
  [2Fe-2S] (`reopt` frame): 2 × 28 calls, 336 cells, the cells of `../baseline_runs.csv`.
- **Calls.** The 28 stored pooled calls (`../ucj_sqd_pooled_sweep_root_*/*/sweep_manifest.jsonl`), token for token, plus
  `--soft-singlet-penalty 0.2`; the A × B arm sets `--pool-alpha-and-beta-strings false`. Same seeds, so the same samples, as the
  stored A × B and pooled rows. Launcher `launch_ucj_soft_singlet_penalty.py`, three calls at a time, `--n-jobs 2` each.
- **Not rerun: split spins off.** The penalty acts only on the split-spin solve; the span of the sampled determinants is solved as before,
  so `../ucj_sqd_sampled_determinants_only_sweep_root_*` stand. (Superseded the same day: the owner put the penalty in the span too;
  the span sweeps and the other stored UCJ experiments are replayed under it in `experiments/singlet_baselines_2026-11-26/`.)
- **Checked before the launch.** The largest cell ([2Fe-2S], replicate 7, 1e7 shots, U × U, 165 × 165 strings): without the penalty the
  stored row back (E = −116.394040 Ha, ⟨S²⟩ = 3.25); with it, before a penalty-aware Davidson preconditioner, no convergence in 1,000
  iterations; with it, ⟨H⟩ = −116.340798 Ha, ⟨S²⟩ = 0.0011, 70 s.
- **Code.** Uncommitted on `main` (`code_state_<launch>/`: HEAD and `git diff HEAD`); the runs also import main's uncommitted
  `sqdlab/prepare_ucj.py` ([2Fe-2S] CCSD bundle).
- **Expected cost.** About 40 min of compute (the stored arms took 4-6 min each without the penalty; the penalty about 3× on the
  largest cells).

## Result

Launched 2026-11-26; 56 of 56 calls exited 0 (11.5 min wall, 34 min compute; `launch.log`, `manifest.jsonl`). Read-out:
`readout_ucj_soft_singlet_penalty.py` → `ucj_soft_singlet_penalty_cells.csv` (336 cells) and `ucj_soft_singlet_penalty_summary.csv`.

- 336 of 336 cells solved. The 332 with a stored partner have its dimension (same samples) and an energy at or above its any-spin
  energy; every error is ≥ 13.8 mHa. ⟨S²⟩ of the penalized roots: median 0.0013, max 0.043.
- The 4 pooled cells that failed on 2026-11-25 (N2 1.10 Å, 1e2 shots, replicates 1, 2, 4, 6: a 16-determinant space, bug ledger O-49) solve:
  ⟨H⟩ = −109.015303 Ha, 0.26 mHa above that space's dense any-spin root, ⟨S²⟩ = 6e-5.
- Mean error over 7 seeds, mHa, any spin → penalized (λ = 0.2):

  | system | A × B, 1e4 shots | A × B, 1e7 | U × U, 1e4 | U × U, 1e7 |
  |---|---|---|---|---|
  | N2 1.10 Å | 20.7 → 21.1 | 13.2 → 13.8 | 17.9 → 18.4 | 13.2 → 13.8 |
  | N2 1.50 Å | 19.8 → 21.8 | 15.5 → 17.3 | 18.0 → 20.0 | 15.4 → 17.2 |
  | N2 2.50 Å | 17.2 → 65.3 | 5.5 → 55.6 | 15.0 → 63.4 | 5.5 → 55.6 |
  | [2Fe-2S] | 226.9 → 233.3 | 139.5 → 183.1 | 222.5 → 229.8 | 112.6 → 174.4 |

  Near equilibrium the singlet costs 0.5-2 mHa. At 2.50 Å and on [2Fe-2S] the any-spin roots were mostly not singlets (⟨S²⟩ 2.78 and
  3.25 in the cells checked), and the lowest singlet of the same sampled space lies 50 mHa (N2 2.50 Å) and 44-62 mHa ([2Fe-2S], 1e7)
  higher.
- Reports: since 2026-11-27 these cells are `../baseline_runs.csv`'s UCJ-SQD rows and every report that draws baselines was regenerated
  (bug ledger O-52). The solve changed after these runs (a spin-block preconditioner); 12 of these cells recomputed with it agree within
  6e-8 Ha. The any-spin partners this read-out pairs with were deleted on 2026-11-27 (owner): the read-out stands, it cannot be rerun.
