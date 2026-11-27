# UCJ-SQD replays under the soft singlet penalty (2026-11-26)

Owner, 2026-11-26: "benchmarks should enforce singlet baseline. Delete the old runs which don't"; for the runs without split spins:
"soft penalty, record when result is spin contaminated". Bug ledger O-52.

## Declaration

- **What.** Every stored UCJ-SQD call of the experiments the current studies draw, token for token, plus `--soft-singlet-penalty 0.2`:
  the lowest root of H + λ(P S² P)², λ = 0.2 Ha (Robledo-Moreno et al. 2025, Eq. 12), S² restricted to the solved space (the product of
  strings with split spins, the sampled determinants without), its ⟨H⟩ reported. Same seeds, so the same samples as the stored rows.
- **Experiments** (`EXPERIMENTS` in `replay_ucj_experiments_with_the_soft_singlet_penalty.py`): N2 (10e,10o) important reruns (split);
  [2Fe-2S] (10e,10o) end-to-end (split and not); N2 (10e,14o) sector growth, split and not; the 10o span sweeps of N2 and [2Fe-2S]
  (`../baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/ucj_sqd_sampled_determinants_only_sweep_root_*`).
  Outputs: `<stored experiment>_softsingletpenalty0.2/` beside each stored one (same layout, `sweep_manifest.jsonl`, one log per call).
  The studies point at these folders.
- **Code.** Uncommitted on `main`, `code_state/` (HEAD `31c5e2cf` and `git diff HEAD`, taken at the launch). Two calls at a time.

## Result

- 78 of 78 calls exited 0 (`replay_ucj.log`). Read-out: `readout_replays.py` → `readout_replays_output.txt`.
- All 805 cells pair with their stored any-spin cell: same dimension in every one, ⟨H⟩ at or above the any-spin energy (0.04 to
  69.7 mHa higher), ⟨S²⟩ ≤ 0.034 (no cell above the 0.1 that sqdlab counts as spin-contaminated).
- The singlet costs most where the any-spin roots were not singlets: N2 2.50 Å up to 50 mHa (10o) and 70 mHa (14o, no split spins);
  [2Fe-2S] up to 54 mHa (split) and 18 mHa (span). Near equilibrium 0.2-5 mHa.
- **N2 (10e,14o) at 1e8 shots** (2026-11-27). The any-spin record's 1e8 rows were stitched in after its sweep (2026-10-26), so the
  replay had none and the 14o curves stopped at 1e7. `replay_ucj_1e8_with_the_soft_singlet_penalty.py`: the 15 replayed calls with only
  --shots and --output_dir changed (`ucj_1e8_outputs/`, its `code_state/`), checked against the any-spin 1e8 row of each cell (45 of 45:
  same seed and determinants, ⟨H⟩ 0.8-53 mHa higher, ⟨S²⟩ ≤ 0.0051), appended to the replay's CSVs (`backup_before_stitch_1e8/`;
  provenance in the replay folder's `stitched_1e8_2026-11-27.json`).
- **The solve changed after these runs** (the same evening, O-52 "One penalized solve"): a Davidson preconditioned exactly in S²
  inside each spatial configuration, dense up to 400 determinants. Recomputed with it: 17 stored penalized cells (5 of them from this
  replay, [2Fe-2S] span replicate 1) with the same dimension, ⟨H⟩ within 6e-8 Ha and ⟨S²⟩ within 1e-6. These runs stand.

## Other files

- `random_cr.log`: the first penalized random-CR chain (launched 22:32 UTC), stopped after 232 runs, 8 of them failed (the old
  preconditioner); its folder `../baselines_ucj_sqd_and_random_configuration_recovery_2026-11-25/random_cr_soft_singlet_penalty/`,
  superseded by `soft_singlet_penalty_0.2/` there, was deleted on 2026-11-27 (owner).
