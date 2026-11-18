# Why the headline stops improving with shots (2026-11-18)

Owner, 2026-11-18: "let's try to figure out why adaptive sampling plus adaptive sector selection plateaus". The curve in
question: sector admission (D_res > 1e-6 Ha²) with exact PT shot allocation, R = 5, π/5, Fermi order, in
`results/fe2s2/final_improved_supercharged_end_to_end/`: 0.461, 0.127, 0.098, 0.095, 0.095 mHa at 1e3-1e7 shots, 18,652
determinants from 1e6. Ledger: `docs/unsolved/2026-11-16_final_policy_convergence.md` §5.12.

## Part 1: exact, offline (`analyze_plateau.py`, no sampling; written before its numbers were seen except for one cell)

For a stored headline cell it reads the exported subspace (`round_psi0_*.npz`), the states table and the last round's
admission scores, builds H over the whole (10e,10o) space with PyCI (63,504 determinants) and computes, in the FCIDUMP's
orbitals (before the rotation):
1. whether the final subspace is every determinant of the admitted sectors;
2. the second-order estimate Σ_D r_D²/(E0 − H_DD) of what lies outside it, split into never-drawn determinants of admitted
   sectors and determinants of sectors that were never admitted;
3. the exact ground-state energy in every determinant of the admitted sectors (what infinitely many shots would give with
   the same admissions), and in that set plus the not-admitted sectors whose last-round D_res is above 3e-7, 1e-7, 3e-8,
   1e-8, 1e-9 Ha² (one step, no further rounds).
Checks built in: the recomputed subspace energy against the recorded one, and the recomputed D_res of every not-admitted
sector against the recorded one.

Cells: `cells_to_analyze.txt` (the one seen first: [2Fe-2S] 1e7, replicate 1). Output: `plateau_cells.jsonl`, one row per
cell; table: `tabulate_plateau.py` → `plateau_cells.md`.

## Part 2: a run with a looser threshold (declared 2026-11-18 before any such run)

Question: does the plateau move when the admission threshold is lowered, as part 1 predicts? Not a proposal for a new
default.
- Arms: the stored headline command of [2Fe-2S] (10e,10o) with `--sector-admission-threshold` 1e-7 and 1e-8 (the stored
  1e-6 cells are the reference; nothing else changes: R = 5, π/5, Fermi order, exact PT without amplitude access, spin
  targeting, the stored seeds).
- Cells: 1e5, 1e6, 1e7 shots, replicates 1-3: 18 runs, about 1 min each.
- Read-out: error against FCI after the rotation and the final number of determinants and admitted sectors, per cell,
  beside the stored 1e-6 cells. Prediction from part 1 (one-step, so an upper bound on the error if the run admits more
  in later rounds): about 0.011 mHa at 1e-7 and 0.003 mHa at 1e-8 once the admitted sectors are exhausted.
- No test: 3 replicates, descriptive.
