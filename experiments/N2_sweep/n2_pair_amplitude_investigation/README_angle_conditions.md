# Angle-condition comparison (added 2026-09-24)

Direct comparison of pair-rotation angles θ from different schemes on identical
(CSF, i, a) rows. Background and results: `docs/pt_angles_reference_choice.md`.

```bash
# from the repo root
python experiments/N2_sweep/n2_pair_amplitude_investigation/generate_angle_conditions.py \
    --orbitals saddle stable --validate          # ~10 min serial, all 6 conditions
python experiments/N2_sweep/n2_pair_amplitude_investigation/compare_angle_conditions.py
```

| condition | θ | notes |
|---|---|---|
| `mp2` | MP2 pool amplitude, one per (i,a) | sidecar orbital energies; degenerate pairs = π/4 |
| `en` | EN pool amplitude vs the Aufbau determinant | fewer rows (occupied → empty pairs only) |
| `en_csf_prefix` | EN-CSF, pre-d5f0eabf flags | psi_ref and donors from all DMO placements |
| `en_csf` | EN-CSF, current code | matches main.py exports exactly |
| `en_selfref` | arctan(⟨Φ^(ia)|H|Φ⟩ / (E_Φ − E_Φ^(ia))) | exploratory: each CSF its own reference |
| `zero` | 0 | baseline |

Outputs:
- `angle_conditions/<saddle|stable>/<condition>/<saddle|stable>_<mol>_<condition>.csv`
  (main.py's `--export_pair_amplitudes` schema; the name encodes frame, geometry and method so the files stay unambiguous
  when uploaded flat, e.g. `saddle_n2_2_50_oracle_raw.csv`) and `manifest_<mol>.json` (provenance,
  tier counts, validation result);
- `angle_condition_figures/theta_distributions_<orb>_<mol>.{png,pdf}` and
  `theta_vs_mp2_<orb>_<mol>.{png,pdf}`;
- `angle_condition_summary.csv`.

Orbital sets: `saddle` = `hamiltonians/.../minimal_examples_no_cheating_orbenes`
(RHF saddle point at 1.50/2.50 Å), `stable` =
`.../minimal_example_no_cheating_orbenes_ensure_local_HF_stability`.

The pre-existing `visualize_pair_amplitudes_n2.py`, its CSV copies and figures in this
folder are untouched. The `csf_pair_selection_*` CSVs here are the only surviving
copy of the 2026-09-22 EN-CSF export (before donor seeding), since the warm-up
directory has since been overwritten; keep them.

## Oracle (FCI-derived) angles and the SQD runs behind them (added 2026-09-29)

Question: is the en-csf reference/angle choice what limits the N2 SQD energy, or the sampled space,
the shots, or the product-of-rotations ansatz? Code: `oracle_fci_angles.py` (repo root),
`main.py --oracle_fci_angles {raw,cap,zero,joint}` (off by default; flag-off output is byte-identical),
`study_amplitudes/oracle_fci_validation.py`, `study_amplitudes/oracle_fci_experiment.py`.

New conditions in `generate_angle_conditions.py` (same rows as the others):

| condition | θ |
|---|---|
| `en_csf_hfdet` | EN-CSF with the literal Aufbau HF det. (`--theta_ref_hf`); own-row angles go through the donor tier (clipped to π/4) |
| `oracle_raw` | atan2(c2·sign(c1), |c1|), c1 = ⟨Φ\|FCI⟩, c2 = ⟨Φ^(ia)\|FCI⟩ of the spin-pure singlet FCI ground state |
| `oracle_cap` | the same, \|θ\| ≤ π/4 |
| `oracle_joint` | per-CSF θ vector maximising \|⟨U(θ)Φ\|FCI⟩\|² for the pipeline's own product of rotations |

```bash
python .../generate_angle_conditions.py --orbitals saddle stable --conditions en_csf_hfdet oracle_raw oracle_cap oracle_joint
python .../compare_angle_conditions.py --oracle      # + theta_oracle_focus_<orb>_<mol>, *_oracle_* figures
python .../oracle_sqd_energy_plots.py                # energy error vs shots / vs dimension (grouped by shots)
```
New figures in `angle_condition_figures/`: `theta_oracle_focus_*` (EN-CSF vs oracle scatter, the HF CSF's own
pairs per condition, |θ| ECDF, |θ| composition), `theta_distributions_oracle_*`, `theta_vs_oracle_raw_*`,
`oracle_sqd_energy_error_vs_shots`, `oracle_sqd_energy_error_vs_dim`.

Frames: `saddle` and `stable` differ only from 1.50 Å up (n2_1_10 FCIDUMPs are byte-identical). They are
DIFFERENT 10o/10e problems (other active subspace of the 28 MOs): 2.50 Å singlet FCI is −108.75703369
(saddle) vs −108.72671532 (stable). SQD run data and per-frame tables: `experiments/N2_sweep/oracle_fci_angles/`
(`REPRODUCE.md`, `results_table.md`, `ceilings.json`; stable frame under `stable_HF/`).

### Self-row clip (added 2026-09-29)
`per_csf_thetas.compute_per_csf_thetas` now caps psi_ref's own row at pi/4 (`clip_to_quarter_pi`), the same
value/form the donor seeding already used. `en_csf` is the CURRENT behaviour; `en_csf_selfrow_raw` is the
pre-fix output (raw c2 for the HF CSF's own pairs), kept for comparison. The fix changes 5 rows at saddle
2.50 A (the HF CSF's pi->pi* pairs, 1.37 -> 0.785) and 1 at stable 2.50 A, none elsewhere, and makes
`en_csf` identical to `en_csf_hfdet` (max |dtheta| = 0). Hence SQD arm F of the oracle experiment IS the
post-fix arm A; arm A's stored numbers are the pre-fix (raw) ones.

## Self-reference angle rules (added 2026-09-29; uncommitted)
`main.py --theta_selfref_rule {raw,cap,mp2,e0}` (+ `--theta_selfref_e0`, `--theta_selfref_rule_seed_only_old`) chooses the angle of
psi_ref's own pairs. Conditions `en_csf_selfrow_rule_*` in `generate_angle_conditions.py` (`en_csf` = cap);
`selfref_rule_angle_checks.py` -> `selfref_rules/` (metrics vs the oracle, per-row HF tables);
`compare_angle_conditions.py --selfref` -> `theta_selfref_rules_*`, `theta_distributions_selfref_*`;
`oracle_sqd_energy_plots.py` -> `selfref_rule_sqd_energy_error_vs_{shots,dim}`. SQD data and decision:
`experiments/N2_sweep/oracle_fci_angles/` (`selfref_decision.md`, `REPRODUCE.md`). The old `en_csf_selfrow_raw` folder is a
hand copy of the pre-cap output (= condition `en_csf_selfrow_rule_raw_seedcap` only for the direct rows; not regenerated).
