# Parity with the notebook summaries: N$_2$ (cc-pVDZ, 10e,10o)

## N2_HF_orbs_pp_rot_summary

`notebooks/N2_HF_orbs_pp_rot_summary.csv`; selection `{'condition': 'HF_orbitals_sample-only', 'pp_rot': 'analytical_max20'}`; keys `{'input_molecule': 'system', 'adaptive_sampling_scorer': 'method', 'adaptive_n_rounds': 'rounds', 'en_bandit_window': 'window', 'en_bandit_beta': 'beta', 'shots': 'shots'}`.

84 notebook rows, 84 matched, 0 without a counterpart.
- geometric mean and mean dimension: 84 rows agree to 1e-10 relative; 0 differ, of which 0 have another replicate count.
- rows with the same replicate count: largest relative difference 0, largest absolute difference 0 Ha.
- mean dimension: largest relative difference among rows with the same count 0.

**Parity to 1e-10: yes.**

## N2_dmrg_rotated_summary

`notebooks/N2_dmrg_rotated_summary.csv`; selection `{'condition': 'dmrg_ref_rotated', 'pp_rot': 'none'}`; keys `{'input_molecule': 'system', 'adaptive_sampling_scorer': 'method', 'adaptive_n_rounds': 'rounds', 'en_bandit_window': 'window', 'en_bandit_beta': 'beta', 'shots': 'shots'}`.

132 notebook rows, 132 matched, 0 without a counterpart.
- geometric mean and mean dimension: 69 rows agree to 1e-10 relative; 63 differ, of which 10 have another replicate count.
- rows with the same replicate count: largest relative difference 3.65e-09, largest absolute difference 5.55e-13 Ha.
- mean dimension: largest relative difference among rows with the same count 0.

**Parity to 1e-10: no.** The 1.50 A cells have two independent samples (different seeds, run an hour apart) in replicate_1. The loader averages a replicate folder's samples into one replicate (n = 5); the notebook counted each sample (n = 6). Cells with the same count differ by at most 5.6e-13 Ha (relative up to 3.7e-9): the notebook's reference energy differs from the PyCI solve used here by 1e-13 Ha (E_FCI at 1.10 A: -109.04823164388054 in adaptive_no_oracle.ipynb, -109.04823164388019 here).

