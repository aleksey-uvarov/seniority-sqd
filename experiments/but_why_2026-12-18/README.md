# but_why merge (2026-12-18..19)

`notebooks/but_why.ipynb` with its library `notebooks/but_why/` merges the first pass on QSENSE (2026-10-29..31), the determinant-set
comparisons (2026-11-30..12-13), the CIPSI runs (2026-12-11..13) and an exchange test (2026-12-19). 10 orbitals only (owner, 2026-12-18).

- `cache/` (not in Git, about 124 MB): everything the notebook computes or copied from the first write-ups. Delete a file to recompute it.
  Only the [2Fe-2S] selection-score references (3.8 h, 26 GB) refuse to recompute unless `systems.ALLOW_EXPENSIVE_COMPUTATION = True`.
- `check_figure_order_independence.py`: draws every notebook figure in notebook order and alone; all 19 are pixel-identical (2026-12-19).
  Needed because `sqdlab.plots.grid` changes matplotlib's global settings; the notebook draws each figure inside
  `systems.matplotlib_settings_of_a_fresh_process()`.

## What each module reproduces (rerun on the 10-orbital systems, 2026-12-18..19)

| module | compared with | result |
|---|---|---|
| `systems.py`, `determinant_sets.py` | `determinant_set_comparison_2026-12-10/{n2_10o,fe2s2}/{pairs,weights,coverage}.csv`, `sanity_checks.txt`, `summary.txt`; 87 cached HCI sets | max difference 1.1e-16; HCI keys equal, energies equal |
| `exclusive_determinants.py` | useful/useless CSV and output text, mechanism and deadwood text, Table 1, four workbooks | max difference 1.1e-16; texts diff-empty; workbook cells equal. 2026-12-20: `spin_orientation_table`, `class_weight_table`, `seniority_eight_sector_table` give the closing session's inline tables (handoff 2026-12-20) to every printed digit |
| `spin_completion.py` | Table 2, `in_loop_spin_completion_check.log`, sqdlab `hci_completed.csv`, three figures | equal at printed precision; 130 in-loop sets bit-identical; figures pixel-identical. 2026-12-20: `score_test_table` (singlet HCI on the summed coupling); its largest-term control reproduces the singlet column at all 20 thresholds (sizes exact, energies < 1e-8 Ha). 2026-12-21: `figure_fe2s2_score_test` draws both scores against SQuAD and plain HCI |
| `sector_graphs.py` | `hamiltonian_couplings_between_sectors_output.txt`, eight H-edge figures, exact-state graph | report character-equal; eight figures byte-identical; exact-state graph 0.5 % of pixels differ (exact state from PyCI, not PySCF; couplings within 1.5e-7 Ha, same 155 edges) |
| `selection_scores.py` | `logs/figures_and_tables.txt`, eight figures; full N2 reruns | tables diff-empty; figures pixel-identical; [2Fe-2S] read from the copied results |
| `direct_selection.py` | `logs/tables_rep1.md`, results json, trajectories figure; every 10o arm rerun | counts identical, energies within 2.1e-13 Ha; figure pixel-identical |
| `cipsi.py` | six recorded CIPSI runs, HCI from the seniority-10 seed, five figures | four runs bitwise, two within 8.5e-14 Ha (spin penalty 1.0 then, 0.2 now: no effect on sets closed under S^2); figures pixel-identical |
| `exchange.py` | FCI energy, diagonal of aaaaabbbbb, lowest seniority-10 singlet, exact weights by electrons moved between the irons | 4e-14 Ha; -116.481183 and -116.477187 Ha; 0.924 / 0.076 / 1.8e-4 |
| `first_pass.py` | the 13 frozen tables | byte-identical to their versions at `21414fd50` |

Since 2026-12-21 the figures follow sqdlab's label rules, so "pixel-identical" above holds for the merge only: dimension axes read
`figures_shared.DIMENSION` ("CI dimension"), the chemical-accuracy line `plots.CHEMICAL_ACCURACY` ("Target"), names on reference lines
are at most `figures_shared.CAPTION_REFERENCE_NAME_SHARE` of the legend, legends at most `plots.LEGEND_SHARE_OF_THE_SMALLEST_AXIS_LABEL`
of the axis labels, and SQuAD's legend entry gives no replicate count (the notebook's conventions section does).

Corrections found on the way: the old `exclusive` check paired the N2 1.50 and 2.50 A bags with the 1.10 A Hamiltonian (its recorded
output was empty; nothing used it). Prose numbers quoted from earlier notes were checked against the tables; ten were corrected
(e.g. in-loop spin completion 6-29 % smaller, not 20-25 %; spin-adapted CIPSI below SQuAD from about 1,800 determinants, not 3,500).
