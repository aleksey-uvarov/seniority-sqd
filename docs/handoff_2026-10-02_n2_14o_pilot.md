# Handoff: N2 (10e,14o) pilot with three CSF windows (written 2026-10-02)

## Prompt for the new session (paste this)

> Read `docs/handoff_2026-10-02_n2_14o_pilot.md`. FIRST check that the five-replicate sweeps of `docs/handoff_2026-10-01_five_replicates_and_csf_completion.md` have finished (`pgrep -fl sqdlab.sweep` is empty,
> that handoff's "After the sweeps" steps are done and committed); if not, stop and tell me. Then run the pilot it describes, one call at a time, record time and peak memory of every call, regenerate the pilot report, look at the
> figures, write the numbers into the "Pilot results" section at the end of that file, and commit (no raw data). Do not scale up (more replicates, geometries, shots, scorers) until I have seen the numbers.

## State at handoff (all committed; nothing launched)

- **Hamiltonians**, generated 2026-10-02 in seconds each, with the 10-orbital recipe on a larger window (`make_fcidump_and_ccsd.py --mol "N 0 0 0; N 0 0 R" --spin 0 --ncas 14 --nelecas 10 --basis cc-pvdz --no_cheating`):
  `hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes/n2_{1_10,1_50,2_50}_ccpvdz_14o10e_*` (tracked: FCIDUMP, `_mo_energy.npy` sidecar, `_dm0.npy`, `_t2.npy`; on disk but ignored by `.gitignore`, as for the 10-orbital set: `_t1.txt`, `_run.log`, `_scf_provenance.json`).
  Frozen: cc-pVDZ orbitals 0, 1 (core) and 16 to 27 (virtuals); the active orbitals are 2 to 15. As in the 10-orbital set the RHF is internally unstable at 1.50 and 2.50 A (proceeded anyway, same as before) and CCSD does not converge at 2.50 A.
- **Orbital order** (active-orbital energies, Ha): 1.10 A `-1.469 -0.775 -0.626 -0.607 -0.607 | 0.174 0.174 0.594 0.821 0.873 0.873 0.992 1.051 1.051`; so index 0, 1 = 2sigma_g, 2sigma_u, then 3sigma_g and the two 1pi_u, then
  the virtuals (1pi_g, 3sigma_u, ...). At 2.50 A the first two (-1.049, -0.997) are well separated from the rest (-0.405 ...). The CSF windows below rely on this ordering; recheck the sidecars if a Hamiltonian is regenerated.
- **FCI reference**: (10e,14o) at 1.10 A, 4,008,004 determinants, PySCF `direct_spin1`: 24.5 s, peak 0.97 GB (E = -109.11473630 Ha). The report computes and caches the references.
- **Study**: `studies/n2_14o_pilot.toml` (output `results/n2_14o/pilot`, data `experiments/N2_14o_sweep/`). One experiment: EN-CSF angles, exact PT without amplitude access (`en`, `amp_access = false`), pair window `ucsf_space = 0-13`,
  `senset = 0-2-4-6`, `orbene = sidecar`, shots 1e4 to 1e7, rounds 3 and 9, no post-sampling rotation (`pp_rot = none`; the analytical rotation is a later `pp` pass on the same samples), five replicates declared.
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
/usr/bin/time -l python -m sqdlab.sweep studies/n2_14o_pilot.toml n2_14o --replicates 1 --only 1.50 --stage warmup
/usr/bin/time -l python -m sqdlab.sweep studies/n2_14o_pilot.toml n2_14o --replicates 1 --only 1.50 --stage sample
/usr/bin/time -l python -m sqdlab.sweep studies/n2_14o_pilot.toml n2_14o --replicates 1 --only 1.50 --stage pp
```
`--dry-run` prints the calls (3 warm-ups, 3 sample, 3 pp for this selection; the whole study is 9 warm-ups, 45 + 45 for five replicates). `/usr/bin/time -l` reports the peak resident set of the largest child process: write down "maximum resident set size" (bytes)
for each stage, and the wall time. The UCSF/CSF warm-up cache (`experiments/N2_14o_sweep/ucsf_cache`) is the unknown to watch: its build time and size at 14 orbitals decide everything else. Watch `memory_pressure`; stop if the machine swaps.

What to record: per stage wall time and peak memory; the cache sizes (`du -sh experiments/N2_14o_sweep/*`); the diagonalized dimension per cell (`dim` in the run table) against the 4,008,004 determinants; the t_end_to_end per cell.
Then `python -m sqdlab.report studies/n2_14o_pilot.toml` (first run computes the three FCI references) and read `figures/diagnostics/comparison_csf_window*`.

Decision points after the pilot: (1) is a cell affordable (the 10-orbital reference is 85 to 1,090 s per (shots, rounds) cell under load); (2) peak memory per job times the number of jobs you want in parallel; (3) which window is worth scaling;
(4) then, with the owner: more geometries, five replicates, the analytical rotation pass, other scorers (MLE/Good-Turing deflated, amplitude access), MP2 angles, and baselines at 14 orbitals (UCJ `input`, HCI, DMRG).

## Pilot results

(to be filled in by the pilot session)
