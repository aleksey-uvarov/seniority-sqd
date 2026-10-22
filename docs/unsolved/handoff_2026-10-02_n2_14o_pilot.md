# Handoff: N2 (10e,14o) pilot with three CSF windows (written 2026-10-02)

## Prompt for the new session (paste this)

> Read `docs/unsolved/handoff_2026-10-02_n2_14o_pilot.md`. FIRST check that the five-replicate sweeps of `docs/solved/handoff_2026-10-01_five_replicates_and_csf_completion.md` have finished (`pgrep -fl sqdlab.sweep` is empty,
> that handoff's "After the sweeps" steps are done and committed); if not, stop and tell me. Then run the pilot it describes, one call at a time, record time and peak memory of every call, regenerate the pilot report, look at the
> figures, write the numbers into the "Pilot results" section at the end of that file, and commit (no raw data). Do not scale up (more replicates, geometries, shots, scorers) until I have seen the numbers.

## State at handoff (all committed; nothing launched)

- **Hamiltonians**, generated 2026-10-02 in seconds each, with the 10-orbital recipe on a larger window (`make_fcidump_and_ccsd.py --mol "N 0 0 0; N 0 0 R" --spin 0 --ncas 14 --nelecas 10 --basis cc-pvdz --no_cheating`):
  `hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes/n2_{1_10,1_50,2_50}_ccpvdz_14o10e_*` (tracked: FCIDUMP, `_mo_energy.npy` sidecar, `_dm0.npy`, `_t2.npy`; on disk but ignored by `.gitignore`, as for the 10-orbital set: `_t1.txt`, `_run.log`, `_scf_provenance.json`).
  Frozen: cc-pVDZ orbitals 0, 1 (core) and 16 to 27 (virtuals); the active orbitals are 2 to 15. As in the 10-orbital set the RHF is internally unstable at 1.50 and 2.50 A (proceeded anyway, same as before) and CCSD does not converge at 2.50 A.
- **Orbital order** (active-orbital energies, Ha): 1.10 A `-1.469 -0.775 -0.626 -0.607 -0.607 | 0.174 0.174 0.594 0.821 0.873 0.873 0.992 1.051 1.051`; so index 0, 1 = 2sigma_g, 2sigma_u, then 3sigma_g and the two 1pi_u, then
  the virtuals (1pi_g, 3sigma_u, ...). At 2.50 A the first two (-1.049, -0.997) are well separated from the rest (-0.405 ...). The CSF windows below rely on this ordering; recheck the sidecars if a Hamiltonian is regenerated.
- **FCI reference**: (10e,14o) at 1.10 A, 4,008,004 determinants, PySCF `direct_spin1`: 24.5 s, peak 0.97 GB (E = -109.11473630 Ha). The report computes and caches the references.
- **Study**: `studies/old_adhoc_and_neg/n2_14o_pilot.toml` (output `results/n2_14o/pilot`, data `experiments/N2_14o_sweep/`). One experiment: EN-CSF angles, exact PT without amplitude access (`en`, `amp_access = false`), pair window `ucsf_space = 0-13`,
  `senset = 0-2-4-6`, `orbene = sidecar`, shots 1e4 to 1e7, rounds 3 and 9, post-sampling rotation `pp_rot = analytical_max20` only (the owner's decision 2026-10-02; no unrotated pass, as in the 10-orbital N2 study), five replicates declared.
  The CSF window `csf_space = 0-9 | 2-11 | 2-13` gives one group per window. Resources are throttled for the pilot (`max_concurrent = 1`, 2 sampling jobs, 2 processing jobs).
  There is no `[benchmark]` headline and no `[power]` section on purpose: the CSF window varies inside the experiment, so a headline would be ambiguous. The one declaration is `[[comparison]] csf_window` (error against shots and dimension).
- **Windows** (singlet CSFs with seniority <= 6): `0-9` = 10 electrons in 10 orbitals, 18,102 CSFs, the same CSF space as the 10-orbital study with the pair window widened; `2-11` = 6 electrons in 10 orbitals (orbitals 0, 1 permanently
  doubly occupied), 4,950; `2-13` = 6 electrons in 12 orbitals, 15,730 (about the cost of `0-9`, more open-shell freedom for the six correlated electrons). With 6 electrons in the window, `senset 0-2-4-6` truncates nothing.
  Pair rotations (`ucsf_space 0-13`) can still excite pairs out of orbitals 0, 1 and into all virtuals, so the core pairs are correlated, but through pair excitations only. For comparison, open shells allowed in all 14 orbitals would be 707,707 CSFs.
- **Tapering** (discussed 2026-10-02): no storage gain from "not storing" always-occupied orbitals (a determinant is two bit strings; the saving is combinatorial and the CSF window already takes it). Freezing orbitals 0, 1 in the
  diagonalization too would give a frozen-core (6e,12o) Hamiltonian with only C(12,3)^2 = 48,400 determinants, about the size of the 10-orbital problem, so it would defeat the purpose of a large-space test; it could be a separate system.
  Point-group symmetry tapering (up to 8x) is untested in this code.

## The pilot (run only after the five-replicate sweeps are done; one geometry, one replicate, nothing in parallel)

Geometry 1.50 A (middle), replicate 1, all three windows, both round counts, all four shot budgets (12 cells). Start with the two small budgets if the first calls look slow (`--only` accepts group names and methods; there is no shots filter,
so to cap the budget temporarily edit `shots` in the TOML to `[10000, 100000]` and put it back).
```
/usr/bin/time -l python -m sqdlab.sweep studies/old_adhoc_and_neg/n2_14o_pilot.toml n2_14o --replicates 1 --only 1.50 --stage warmup
/usr/bin/time -l python -m sqdlab.sweep studies/old_adhoc_and_neg/n2_14o_pilot.toml n2_14o --replicates 1 --only 1.50 --stage sample
/usr/bin/time -l python -m sqdlab.sweep studies/old_adhoc_and_neg/n2_14o_pilot.toml n2_14o --replicates 1 --only 1.50 --stage pp
```
`--dry-run` prints the calls (3 warm-ups, 3 sample, 3 pp for this selection; the whole study is 9 warm-ups, 45 + 45 for five replicates). `/usr/bin/time -l` reports the peak resident set of the largest child process: write down "maximum resident set size" (bytes)
for each stage, and the wall time. The UCSF/CSF warm-up cache (`experiments/N2_14o_sweep/ucsf_cache`) is the unknown to watch: its build time and size at 14 orbitals decide everything else. Watch `memory_pressure`; stop if the machine swaps.

What to record: per stage wall time and peak memory; the cache sizes (`du -sh experiments/N2_14o_sweep/*`); the diagonalized dimension per cell (`dim` in the run table) against the 4,008,004 determinants; the t_end_to_end per cell.
Then `python -m sqdlab.report studies/old_adhoc_and_neg/n2_14o_pilot.toml` (first run computes the three FCI references) and read `figures/diagnostics/comparison_csf_window*`.

Decision points after the pilot: (1) is a cell affordable (the 10-orbital reference is 85 to 1,090 s per (shots, rounds) cell under load); (2) peak memory per job times the number of jobs you want in parallel; (3) which window is worth scaling;
(4) then, with the owner: more geometries, five replicates, the analytical rotation pass, other scorers (MLE/Good-Turing deflated, amplitude access), MP2 angles, and baselines at 14 orbitals (UCJ `input`, HCI, DMRG).

## Pilot results (run 2026-10-02, 1.50 A, replicate 1, `pp_rot = analytical_max20`; one sweep at a time)

**FCI references** (10e,14o), computed once into `results/n2_14o/pilot/cache/fci/*.npz` (CI vector + energy, read by the report): 1.10 A -109.1147362995 Ha; 1.50 A -108.9922111184 Ha; 2.50 A -108.8205234438 Ha
(<S^2> below 1e-8). The report's PyCI solver builds an explicit sparse Hamiltonian and was killed at 4,008,004 determinants (109 GB footprint after 22 min); `sqdlab/references.py` now uses PySCF's matrix-free `direct_spin1`
above 1,000,000 determinants (283 s for the three geometries, 1.1 GB peak; it agrees with PyCI to 1e-9 Ha on the 10-orbital system, tested). CCSD for comparison at 1.50 A: -108.9692 Ha (23 mHa above FCI).

**Cost** (wall time, peak resident memory of the largest process of the stage):

| window | UCSF states | warm-up (cache) | sampling | `pp` (rotation) |
|---|---|---|---|---|
| `0-9`  | 466   | ~11 min, 72 MB cache  | ~45 min (2 jobs); cells 72 s to 36 min | 275 s, 0.95 GB |
| `2-11` | 466   | ~12 min, 72 MB        | 26 min (8 jobs); cells 99 s to 26 min  | 181 s, 1.16 GB |
| `2-13` | 1,486 | ~57 min, 214 MB, 4.7 GB peak | 152 min (8 jobs); slowest cell (1e7, R = 9) about 2.5 h; 1.6 GB | 635 s, 3.5 GB |

The `2-13` warm-up "failed" with `Fewer shots than UCSFs` (the warm-up sampled 1000 shots); its cache was written first. The warm-up now samples the experiment's smallest declared budget (`sweep.py`, tested).

**Rotated-energy error against FCI (mHa)**, 1.50 A, replicate 1 (diagonalized dimension in brackets, thousands):

| shots | R | `0-9` | `2-11` | `2-13` |
|---|---|---|---|---|
| 1e4 | 3 | 43.4 (9.3) | 45.3 (8.4) | 39.5 (26.1) |
| 1e4 | 9 | 43.2 (7.7) | 45.7 (7.1) | **124.6** (15.7) |
| 1e5 | 3 | 39.8 (15.5) | 42.1 (14.3) | 36.2 (46.4) |
| 1e5 | 9 | 39.0 (13.2) | 41.9 (12.0) | 36.0 (36.2) |
| 1e6 | 3 | 38.0 (30.1) | 40.4 (26.6) | 34.9 (81.7) |
| 1e6 | 9 | 38.0 (24.1) | 40.4 (21.5) | 35.2 (65.9) |
| 1e7 | 3 | 37.7 (54.4) | 40.2 (46.8) | 34.7 (153.6) |
| 1e7 | 9 | 37.6 (44.2) | 40.1 (38.2) | 34.7 (122.0) |

Unrotated errors are 48 to 84 mHa. All rotations hit the 20-macro-iteration cap (`rot_converged = False`).

**Reading**: (1) every window plateaus from 1e6 shots at 35 to 40 mHa, far above chemical accuracy (1.6 mHa) and above CCSD's error, with at most 4% of the 4,008,004 determinants diagonalized; more shots do not help, so the ansatz is
the limit, not sampling. (2) `2-13` is best (about 3 mHa below `0-9`) at about 3 times the dimension; `2-11` is about 2.5 mHa worse than `0-9`, so freezing the 2sigma pair costs little. (3) The `2-13` cell at 1e4 shots with R = 9 is an outlier
(124.6 mHa): 1,111 shots per round for 1,486 UCSF states (0.75 per state), the regime flagged before the run. (4) R = 3 and R = 9 agree within 0.5 mHa from 1e5 shots. One replicate, one geometry: indicative only.

Failed records with `returncode -15` after about 1.3 s in the 2-11 and 2-13 groups are cells the pipeline stopped (SIGTERM) when it took over from the first sweep; they were rerun and succeeded.

## Diagnostics after the pilot (2026-10-04 to 06; 1.50 A, replicate 1, saved samples, no new sampling; scratch scripts, not in the repo)

**Exact ground state.** `hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb` and `utils_gs_sector_seclection_cheating.py` (the version on the branch since commit `73d2b6ae`, which also has the sector weights, the low-BD DMRG comparison and the CSF-window ranking)
give the seniority content of the exact state per geometry. The local seniority is evaluated through the RDMs, omega_p = n_p,up + n_p,dn - 2 n_p,up n_p,dn, P_double = (<n_p> - <omega_p>) / 2.

**Oracle subspace** (top-K exact determinants, matrix-free `eigsh` with `contract_2e`; K set to the diagonalized dimension of the 1e7 cells of each window): error against FCI of 2.35 / 0.53 / 0.20 mHa at K = 9,315 / 30,131 / 54,365, against 74 / 66 / 65 mHa for the sampled sets (unrotated) and 43 / 38 / 38 mHa (rotated).
So the dimension is not the limit: a set of the same size chosen with knowledge of the state would be one to two orders of magnitude better. By the decision rule of `2026-10-05_n2_14o_floor.md` that supports H1 (selection), not H2.

**Coverage** (FCI weight carried by the determinants of the sampled `sampled_sds` files, 1e7, R = 9): 0.969 / 0.962 / 0.976 for `0-9` / `2-11` / `2-13`.
- `0-9` misses 3.1%, of which 3.08% is weight with unpaired electrons in orbitals 10 to 13: structural, the CSF window cannot open them.
- `2-11` misses the same kind of weight for orbitals 12, 13 (structural).
- `2-13` has no structural gap; its missing weight is mostly seniority 4 (1.9%), unexplained: the ansatz covers the window but does not sample these determinants.
- Open shells in all 14 orbitals with seniority at most 4 would need about 287,000 CSFs: probably impractical with the current CSF construction.

**Rotation cap.** 100 macro-iterations instead of 20 (scratch copy, 8 pilot cells): 7 of 8 cells gain 0.05 to 0.22 mHa; the 1e7, R = 3 cell gains 7.7 mHa (to a 30.0 mHa error). None converged (`rot_converged = False`).
The cap therefore matters only at the largest subspace; by the decision rule of the floor note (more than 5 mHa at 1e6, R = 9) H3 is not supported there (the 1e6 cells gained 0.05 to 0.22 mHa). A 300-iteration test on the two 1e7 cells was offered and not run.

**Updated reading of the Reading above.** The 35 to 40 mHa plateau is mostly a selection/ansatz problem (weight the sampled strings do not contain), partly structural for `0-9` and `2-11` (orbitals 10 to 13 cannot be open) and unexplained for `2-13` (seniority 4). Rotation depth is a secondary effect, relevant at 1e7 shots.
Still one geometry, one replicate. Not done: 1.10 and 2.50 A pilots, UCJ at 14 orbitals, the `2-13` seniority-4 gap.
