# First pass on QSENSE (2026-10-29..31): frozen tables

Thirteen tables of the first pass at "why is HCI smaller", shown by `notebooks/but_why.ipynb` without recomputing them. They cannot be
regenerated with today's code: the [2Fe-2S] adaptive runs declare options removed on 2026-11-18 (`gradual_sector_growth`,
`sector_step`), and the UCSF cache entries they read are gone.

- Files: byte-identical to their committed versions at `21414fd50` (paths `experiments/but_why_2026-10-29/tables_2026-10-30/` and
  `experiments/but_why_2026-10-29/followup_2026-10-30/tables/`).
- Code that made them: `git show 21414fd50:notebooks/but_why_lib.py` (tables_2026-10-30) and
  `git show 21414fd50:experiments/but_why_2026-10-29/followup_2026-10-30/followup_tables.py`, `.../review_checks_2026-10-31.py`.
- Findings and corrections: `docs/solved/2026-10-30_why_hci_is_smaller.md` (section 10 holds the 2026-10-31 corrections) and
  `docs/solved/2026-10-30_why_hci_is_smaller_than_qsense_report.md`.

Runs: N2 (10e,10o) at 1.50 and 2.50 Å, seniority at most 6 unless a row says otherwise, and [2Fe-2S] (10e,10o); 1e7 shots unless a
row says otherwise; every state in the FCIDUMP's orbitals, before the final orbital rotation. S is the final solve's determinant set,
A the union of the admitted sectors (a sector is every determinant of one open-shell pattern).

| Table | What it holds |
|---|---|
| `hci_states.csv` | the 40 HCI grid states compared against (energy, dimension, <S^2>, fidelity) |
| `hci_comparison_by_budget.csv` | every QSENSE record against the HCI grid at equal or better energy; `dim_over_hci_at_energy` |
| `review_size_gap_on_one_scan.csv` | N2: \|S\| over HCI's dimension on one fine HCI scan, with and without the seniority cap |
| `no_cap_vs_capped_runs.csv`, `seniority_floors.csv` | N2: the seniority-6 cap sets the energy floor |
| `review_both_sides_pruned.csv` | N2: S and HCI each pruned by their own \|c\| ranking to a target error |
| `coverage.csv` | admitted FCI weight against the best-k-sector oracle, split into preprocessing and selection shortfalls |
| `missing_determinant_split.csv` | the determinants between S and A by cause (out of reach, never funded, rest) and their energy |
| `review_fe2s2_reach_gap.csv`, `review_pi4_scaling_classes.csv`, `path_sum_examples.csv` | [2Fe-2S]: zero preparation probabilities from amplitudes that cancel at an angle of exactly pi/4 |
| `energetic_removal.csv` | the energy cost bound of deleting below-cutoff determinants from S |
| `review_fe2s2_wins_by_rival.csv` | [2Fe-2S]: whether S beats HCI depends on which HCI variant is the rival |

## Units (from `experiments/but_why_2026-10-29/README_2026-10-30.md`)

| Quantity | Columns | Unit |
|---|---|---|
| Energy error above FCI and energy penalties | `*_mha` | mHa |
| The same, and solver checks | `energy_error`, `qsense_energy_error`, `hci_energy_error_at_energy`, `error_*`, `trial_penalty`, `reoptimized_increase`, `energy_check`, `lowest_root_gap`, `residual*` | Ha |
| Determinant counts | `dim*`, `*_sds`, `sds*`, `out_of_reach`, `never_funded`, `rest`, `retained`, `removed` | determinants |
| Sector counts | `k`, `k_funded_through_round`, `*sectors*` | sectors |
| FCI weight of a set, W(X) = sum over X of \|c_d\|^2 | `weight*`, `*missing*`, `fci_weight_*` | 1 = the whole normalized FCI state |
| Ratios | `dim_over_hci_at_energy`, `s_over_hci`, `below_cutoff_sds_per_above` | dimensionless |
| Amplitude cutoff | `epsilon` | \|c_d\|, an amplitude, not a weight |
| Spin | `spin_square`, `*_spin_square` | <S^2> in units of hbar^2, 0 for a singlet |
