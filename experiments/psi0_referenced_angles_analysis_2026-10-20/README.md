# psi_0-referenced EN-CSF angles: analysis scripts

Scripts behind `docs/unsolved/2026-10-18_psi0_referenced_angles.md` (section numbers below) and the blockers audit in
`docs/unsolved/2026-10-15_n2_14o_sector_admission.md` §6. Run them with the repo's Python from the repo root; each prints its usage
in its docstring. FCI vectors are the sqdlab report caches (`results/<report>/cache/fci/<sha>_5_5_S0.npz`); UCSF cache entries
are `experiments/N2_14o_sweep_psi0_referenced_angles/ucsf_cache/ucsf__*` (they hold `dets.npy`, `coeffs.npy`, `manifest.json`
and the kept `pair_selection.pkl`). Run data are not committed.

The numbers in the docs were computed on 2026-10-18..20 with the code before the refactor of 2026-10-20 (every EN-CSF angle capped
at π/4, bug ledger O-31; `--en_csf_angle_reference {fixed_reference, previous_round_psi0}`). The scripts were updated to the
current API, so rerunning them now gives the current rule's numbers: `count_closed_shell_angles.py` then finds no angle above π/4,
and `capture_rounds.py` replays a `previous_round_psi0` run whose round-1 angles are capped too (the captured runs' were not).
The pre-cap N2 (10e,14o) UCSF cache entries were deleted on 2026-10-21 (owner; `docs/unsolved/2026-10-21_experiment_inventory.md`),
so the scripts that read cached angles can no longer reproduce the docs' numbers for the pre-cap runs (the blockers audit and § 7.5);
they read the capped entries. Since en-csf angles are `arctan(c2/c1)` (`04fc35c3`, 2026-10-21), an entry rebuilt from its pair
selection differs from the kept one in the last bit of about 12 % of its angles; cache keys are unchanged.

| script | what it does | doc |
|---|---|---|
| `missing_weight_14o.py` | partition of the FCI weight a run's final set misses (admitted unseen / not admitted / outside) | admission report §6 |
| `p_zero_cause.py` | for FCI weight on p = 0 determinants: the pair moves needed, and whether their rows are discarded | admission report §6 |
| `energy_of_unreachable.py` | error of a final set with the p = 0 determinants added, and a same-size control | § 2 |
| `o22_offline.py`, `o22_inbag.py` | bug ledger O-22: are the determinants exact PT skips under singlet targeting real intruders | ledger O-22 |
| `phase0_build_pair_selection.py` | the reference-independent half of the UCSF build, pickled, checked against the cache | § 5 |
| `phase0_psi0_angles.py` | shot-free gate: psi_0 angles against the cached ones on the same states and shots | § 5 |
| `phase1_compare.py` | paired ratios of the Phase 1 runs (args: psi_0 sweep root, admission sweep root, FCI cache dir) | § 6 |
| `capture_rounds.py` | replays one capped 1e7 run and pickles its round-2/3 rebuild inputs | § 7.1 |
| `count_donor_variants.py` | re-tiers the captured candidates under four donor tables; angle shifts and timings | § 7.1 |
| `count_closed_shell_angles.py` | recomputes a 14o geometry's cached closed-shell angles and counts \|θ\| > π/4 by tier (args: `1_10`, `1_50` or `2_50`; 7 / 67 / 122 on 2026-10-20) | handoff § 1 |
| `compare_fci_final.py` | final SQD singlet against FCI: fidelity, missing weight by reason, energy recovered per reason | § 7.5 |
| `run_spin_targeted_chain.sh`, `memory_guard.sh` | the spin-targeted study's launcher (`PY=<python> ./run_spin_targeted_chain.sh &`) and the unattended memory guard (`./memory_guard.sh <chain pid>`: pauses one main.py below 15 % free memory, resumes it above 30 %) | § 7.2 |

`capture_rounds.py` writes about 34 MB of rebuild-cache entries per geometry and round (psi_0 is not bitwise reproducible between
runs, so replays miss the cache).
