# UCJ-SQD baselines with their sampled determinants stored (2026-12-10)

Owner, 2026-12-10: the UCJ-SQD baselines were rerun so that the determinants each circuit draw produced are kept. Before this, only the
energies were kept, and a draw could not be inspected or reused without rerunning the circuit (the costly step).

## Where the draws are

`run_1/samples/sampled_sds_<FCIDUMP stem>_shots<S>_reps<R>_seed<seed>.txt`, one file per draw, each with a sidecar `<file>.identity.json`
(FCIDUMP and CCSD hashes, reps, connectivity, shots, seed). 315 draws (630 files, 18 MB): 5 seeds (replicates) for each of 63 settings.

| System | Geometries | Shots | Reps |
|---|---|---|---|
| N2 (10o,10e) | 1.10, 1.50, 2.50 A | 1e2 .. 1e7 | 3 |
| N2 (14o,10e) | 1.10, 1.50, 2.50 A | 1e4 .. 1e7 (reps 1, 2, 3); 1e8 (reps 3) | 1, 2, 3 |
| [2Fe-2S] (10e,10o), `reopt` frame | one | 1e2 .. 1e7 | 3 |

Which draw belongs to which run: `run_1/runs_manifest.jsonl` (argv, arm, molecule, replicate); the seed is in the file name.

## Format

Text, one determinant per line: `[a0 b0 a1 b1 ...]`, occupations in interleaved spin order (alpha then beta of each spatial orbital),
distinct determinants only. This is not PyCI's (alpha, beta) integer strings: do not parse it by hand. Read it with

- `standard_sqd.sample_determinants(path, norb, nelec)`: no identity check, returns (alpha, beta) strings with bit p = orbital p;
- `standard_sqd.read_sample(path, identity, norb, nelec)`: the same, but refuses a file whose sidecar identity differs from `identity`;
- `experiments/determinant_set_comparison_2026-12-10/determinant_sets.ucj_spaces(path, norb, nelec)`: the three spaces a baseline solves,
  `raw` (the distinct draws), `a_times_b` (alpha strings x beta strings, `--split_spins`) and `pooled` (U x U, U = union of both string sets).

A run reads a stored draw instead of building the circuit with `--sample_input F`; `parameter_sweep_standard_sqd.py --samples-dir D` does it
per (molecule, shots, reps, seed). Use the stored draw whenever the seed and the settings up to the draw agree.

## Files

- `run_ucj_with_stored_samples.py`: the rerun (every call is a stored call of the earlier run: same seed, shots, reps, solve).
- `verify_against_stored.py`, `verify_against_stored_output.txt`: dimensions equal the earlier runs'; energies differ by at most the solver's
  changes since then.
- `run_1/`: the arms (`pooled_*`, `a_times_b_10o`, `sampled_determinants_only_*`), `samples/`, logs.

## Using the draws

The comparison against HCI and SQuAD is in `../determinant_set_comparison_2026-12-10/` (README there). Caveat carried over from it: the
[2Fe-2S] draws are in the `reopt` orbitals and the SQuAD runs in CASSCF orbitals, so UCJ against SQuAD there is cross-frame.
