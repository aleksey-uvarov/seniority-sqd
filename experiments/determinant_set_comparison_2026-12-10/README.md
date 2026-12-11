# Determinant sets of HCI, UCJ-SQD and SQuAD (2026-12-10)

Owner, 2026-12-10: compare the sets of determinants of the three methods; HCI against SQuAD first; UCJ-SQD's draws (raw) and its
Cartesian-product expansions (A x B, and U x U, the one the benchmark figures draw). Not committed; nothing in `results/` written.

## What is compared

| Method | Set | Source | Replicates |
|---|---|---|---|
| SQuAD | the bag of the last round (the determinants the final diagonalization before the orbital rotation spans) | `round_psi0_*.npz` of the headline arm: exact PT, b = 1e4 (N2 10o), 1e3 ([2Fe-2S]) or 1e6 (N2 14o), eps_1 = 1e-12 Ha (10o) or 1e-5 Ha (14o), D_res 1e-6 (eps_2 = 1e-3 Ha); runs found through `csv/*round_runs.csv` | 7 (10o, [2Fe-2S]), 5 (14o) |
| HCI | the variational space of each threshold of `[benchmark.hci]` (seed hf) | rebuilt, `hci_sets/` (dimension and energy equal `csv/hci.csv`) | deterministic |
| UCJ-SQD | `raw` (distinct draws), `a_times_b`, `pooled` (U x U) | `../ucj_sqd_with_stored_samples_2026-12-10/run_1/samples` | 5 per (shots, reps) |

`compare_determinant_sets.py --systems n2_10o fe2s2 n2_14o` writes `<system>/{pairs,weights,coverage}.csv` and `sanity_checks.txt`;
`summarize.py` writes `summary.txt`. Matching by dimension: the HCI threshold, or the SQuAD round, whose size is nearest on a log scale.
The replicate k of UCJ-SQD and of SQuAD only share a label.

## Sanity checks (all pass: N2 10o 476, [2Fe-2S] 156, N2 14o 647; `sanity_checks.txt`)

- Every rebuilt HCI point equals the report's dimension and energy (1e-8 Ha); the exact (10o) energy equals the report's `E_ref`.
- Every SQuAD bag: electrons, unique strings, bag size equals the recorded one, file belongs to the study's FCIDUMP.
- 10o SQuAD: H in the span of the stored bag has the energy the run recorded (|difference| < 2e-13 Ha, 36 bags): the strings are read right.
- Every UCJ draw: the identity file names the FCIDUMP used; raw / A x B / U x U sizes equal the run records (`SDs_final`, `SDs_pre_split`).
- UCJ U x U: `standard_sqd.py`'s own solver on the set read here gives the energy the run recorded (1e-6 Ha), in every frame.
- N2 10o: reading orbital p as bit p captures 0.67-0.98 of the exact state, bit-reversed reading below 5e-9. In [2Fe-2S] this test cannot tell
  (the UCJ draws hold ~1 % of the exact state; they are not the AF state), so the energy check above carries it. Said in the NOTE line.

## Caveats

- SQuAD's reported energy is after a final orbital rotation; the bag compared here is the set before it, in the study's orbitals.
- [2Fe-2S]: UCJ-SQD is in the `reopt` frame, SQuAD in `CASSCF`: their sets are in other orbitals, so UCJ against SQuAD is flagged
  `same_frame = False` and means little. UCJ against HCI uses HCI rebuilt in the UCJ frame.
- 14 orbitals: the HCI thresholds (1e-2 .. 1e-4 Ha) end at 3-9.5e4 determinants, below the SQuAD bags (1.9-3.5e5), so "nearest dimension" is the
  tightest threshold, and the exact state is not available: weights are against the tightest HCI vector.
