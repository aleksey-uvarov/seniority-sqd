# Phase B acceptance runs: declared design (2026-11-17, written before any run)

Ledger: `docs/unsolved/2026-11-16_final_policy_convergence.md`, section 5. Launcher: `run_phase_b_acceptance.py`. Comparison:
`compare_phase_b_acceptance.py`. Run data: `phase_b_acceptance_runs/<step>/` (not in git).

## What is tested

Phase B rewires the method step by step. A step passes when a stored record, made before the step, is reproduced by the code
after it. These are checks of an implementation, not experiments: no arm is compared with another and nothing is decided
from them.

| step | code change | reference records | run again |
|---|---|---|---|
| `residual_from_generated_determinants` | admission's D_res and the exact PT score read ⟨d\|H\|ψ₀⟩ from one pass over the determinants generated from the sampled ones (`residual_outside_bag`), instead of one PyCI operator over every candidate's stored list (admission) and a Python loop of matrix elements (exact PT) | the stored π/5 headline, `experiments/{N2,Fe2S2}_sweep_angle_cap_magnitudes_2026-11-11/…_donors_round_candidates/<group>_anglecap-fifth_pi/`, replicates 1-3 | the same commands: N2 (10e,10o) 1.10, 1.50, 2.50 Å at 1e4-1e7 shots, Fe2S2 (10e,10o) at 1e3-1e7 shots, R = 3 and 5: 34 cells × 3 replicates = 102 runs |
| `states_built_at_admission` (declared 2026-11-18 01:18, before its runs) | a sector's state is built when the sector is admitted, from its open-shell pattern alone: no list of every sector, no state of a sector that is not admitted. Admission reads D_res per sector from the generated determinants | the Fermi-distance arm of 2026-11-17 (a pool of 512 states, only admitted states rebuilt), `iteration1_runs/end_to_end/tractable__fermi_level_distance/`, replicates 1-3 | the same commands, 102 runs, from an **empty** UCSF cache and with no warm-up, so every state the run samples is built by the new code |

Everything else is the stored command: seeds, shots, rounds, exact PT without amplitude access, spin targeting, spin
completion between rounds, π/5 cap, ψ₀-referenced angles, the orbital rotation (analytical gradient, 20 iterations). The UCSF
cache is a copy-on-write clone of the pair-order study's, as on 2026-11-17, so stored angle rebuilds are read where the bag
and ψ₀ are bit for bit the stored ones.

## Pass criteria (per run, against the stored record of the same cell and replicate)

1. Every round admits the same labels.
2. Every state gets the same shots in every round.
3. Every round adds the same number of determinants, and the final determinant count is the same.
4. The energy before the rotation agrees within 1e-9 Ha, and after the rotation within 1e-5 Ha (bug ledger O-37: an unconverged
   rotation depends on the determinant order; with the same order the difference is expected far below this bound).
5. Recorded for information, with no bound: the largest relative difference of the admission scores and of the exact PT scores.

Scores are sums in another order, so they differ at round-off (expected about 1e-14 relative). An admission or a shot can
change only if a score lies that close to the threshold or to a rounding boundary. Any failed criterion is reported with its
cell; a run is not rerun or dropped to make the table clean.

For `states_built_at_admission` criteria 1-3 are read on the rows of active states: a run without a pool has no row for a
sector it never scored, where a run over a pool has one for each of its 512 states. Recorded with criterion 5: the largest
admission score of a candidate that only one of the two runs lists (expected 0: the pool run lists candidates whose
pattern is near a sampled one but that have no residual). Seen before this declaration: a preview of 4 of the 102 cells
(N2 1.10 Å, replicate 1, 1e4 and 1e5 shots, R = 3 and 5), run at 01:11 from a scratch copy of the code while the first
step's runs were live; all four reproduced their stored records bit for bit.

## Limits

- 10 orbitals only, where every stored state lists the whole determinant set of its label. That is the condition under which
  the per-label sum equals the per-list sum.
- The reference commands rebuild every candidate each round, so the "rebuild only what was admitted" path is exercised by the
  second step only.
- Stored angle rebuilds are read from the cache where they hit, so the rebuild code is not what this step tests.
