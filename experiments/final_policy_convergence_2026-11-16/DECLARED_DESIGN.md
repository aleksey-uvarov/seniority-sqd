# Declared design: iteration-1 arms of the final policy convergence (written 2026-11-17 00:45, before any run)

Ledger: `docs/unsolved/2026-11-16_final_policy_convergence.md` (gate G1 answered by the owner on 2026-11-17).
Launcher: `run_iteration1_arms.py` (this folder). Analysis: `analyze_iteration1_arms.py` (this folder, written before the
runs finish; it reads the run records only).

## 1. Question each arm answers

All arms: N2 (10e,10o) at 1.10 / 1.50 / 2.50 Å and Fe2S2 (10e,10o); every EN-CSF angle capped at π/5; D_res > 1e-6 Ha²
admission from the seed sector (N2: seniority 0; Fe2S2: seniority 10); spin targeting; per-state seeding; draws from |c|² of
the prepared state; orbital rotation after sampling (analytical gradient, 20 macro-iterations); R = 3 and 5; shots 1e4-1e7
(N2), 1e3-1e7 (Fe2S2); replicates 1-3 with the seeds of the stored π/5 records (`sqdlab.sweep.seed_for`).

**Reference** (stored, not rerun): the π/5 headline records of 2026-11-11,
`experiments/{N2,Fe2S2}_sweep_angle_cap_magnitudes_2026-11-11/` (groups `*_anglecap-fifth_pi`): ψ₀-referenced angles, donors =
every candidate of the round, default pair order (R0), exact PT without amplitude access. R = 3 has two more replicates
(4, 5) in `experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end/{n2_10o,fe2s2_10o}__fifth_pi__global_energy_lowering/`.

Every arm's command is the reference's stored sampling command with only the flags below changed (plus output and cache paths).

| arm (folder under `iteration1_runs/end_to_end/`) | flags changed against the reference | question (ledger id) |
|---|---|---|
| `reference_rerun` (control, replicate 1 only) | none | does today's code state reproduce the stored records bit for bit at R = 3 and R = 5? (R = 5 was never rerun) |
| `fixed_reference` | `--en-csf-angle-reference fixed_reference`; no donor source | S2: does referencing the angles to ψ₀ of the previous round pay at π/5? At π/4 it was 3-9 % worse on Fe2S2 |
| `admitted_only_rebuild` | `--en-csf-angle-donor-source round_admitted_candidates` | P4: rebuild only the labels just admitted (what on-demand building needs) instead of every candidate |
| `tractable__two_state_lowering_vs_own_csf` | admitted-only rebuild + `--ucsf-pair-excitation-order two_state_lowering_vs_own_csf` (the owner's "2D-subspace order") | the on-demand-compatible configuration as a whole, against today's headline |
| `tractable__fermi_level_distance` | admitted-only rebuild + `--ucsf-pair-excitation-order fermi_level_distance`; on Fe2S2 also `--fermi-level-distance-in-any-frame` (there it is an orbital-index distance, not an energy distance: the owner's flag of 2026-11-16) | same, with the order that needs no matrix element |
| `uniform_shots_over_active_states` | `--adaptive-sampling-scorer uniform_sectors` | C2: exact PT without amplitude access against equal shots over the active states, at π/5 |

Not in this iteration (owner did not select them at G1): label-local orders at R = 5 with every-candidate rebuild; a flat-draw
run at a second cap; admission thresholds other than 1e-6. The three-dimensional subspace order is the owner's own work in
another session (`docs/handoff_2026-11-17_pair_orders_14o_and_three_dimensional_subspace.md`).

## 2. Comparisons and decision rules (declared before the runs)

For each arm X, cell = (system or geometry, shots, R), replicate r:
ratio_r = error(X, r) / error(reference, r), same seed, errors relative to FCI **after** the orbital rotation (the before-rotation
ratio is reported next to it). The cell's value is the median of the three ratios.

- Rule (i): the arm is worse in a cell if the median exceeds 1.05.
- Rule (ii): the arm is worse in a cell if the median exceeds the largest ratio the reference shows against itself in that cell
  (all ordered pairs of reference replicates: 5 replicates at R = 3, 3 at R = 5).
- Better than the reference is never a miss. Cells where the arm is better by more than the same bound are reported separately.
- Also reported per cell: determinants (arm) / determinants (reference); the equal-determinant ratio where the two curves
  overlap (log-log interpolation of the reference); for `admitted_only_rebuild`, whether the admitted labels of each round are
  the same as the reference's.
- Seed pairing is not common random numbers once a setting changes what is sampled, so each ratio is a ratio of two noisy runs.
- No headline switch is attached to any outcome. The owner reads the tables and decides.

`reference_rerun` passes if E_before, E_after and the determinant count equal the stored record's in every cell. If it fails,
every arm is compared with the rerun instead of the stored records, and the failure is reported first.

## 3. Cost (estimated from finished π/5 jobs in `cheap_pair_excitation_orders_2026-11-15/logs/jobs.jsonl`)

About 1.5 CPU-hours per arm (R = 3 and 5, 3 replicates), 0.5 for the control: about 8 CPU-hours, 1.3-1.5 h of wall time at 6
processes, under 1.5 GB each. Budget from G0: about 2 h on the laptop.

## 4. Provenance

- Code: the `cheap-pair-excitation-orders` checkout (`../seniority-sqd-cheap-pair-excitation-orders`, owner's choice at G0: no
  new worktree), commit and uncommitted diff saved in `iteration1_runs/logs/launch_*/` at launch. Its uncommitted edits belong to
  the other session (the `--fermi_level_distance_in_any_frame` flag, line endings of the sweep driver).
- That checkout is also where the owner's next session will work. The launcher hashes the run-path code every minute
  (`code_hashes.log`); a job that starts after a change is listed by the analysis and rerun.
- UCSF caches: copy-on-write clones of `cheap_pair_excitation_orders_2026-11-15/ucsf_cache_{n2_10o,fe2s2_10o}` in
  `iteration1_runs/` (the reference's round-1 states, so no state is rebuilt with a different last bit); nothing is written
  into another study's folder.
- Every job's full command is the first line of its log; seeds are the stored ones.
