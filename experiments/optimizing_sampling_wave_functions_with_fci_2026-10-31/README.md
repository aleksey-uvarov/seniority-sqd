# FCI-informed sampling laws (2026-10-31): data and code

Supporting study of [sampling from the FCI state](../sampling_from_fci_and_sector_projected_fci_2026-10-30/README.md), whose README reports both studies (section "Supporting: FCI-informed sampling laws"), and whose scripts write every table and figure of it. This folder holds the cells, caches and runner of the supporting arms. Nothing is committed.

The question (owner, 2026-10-31): given the FCI state, which sampling wave functions give the lowest energy with the fewest SDs on the (10e,10o) systems? Three proposals: sharpened FCI amplitudes (P1), the law that minimizes the expected missing energy plus a price per SD (P2, log water-filling over configurations), and the same pair-rotation circuits with trained angles (P3). The runner's docstring defines every arm.

## Files

| Path | What |
|---|---|
| `explore_fci_informed_sampling_wave_functions.py` | The arms, in stages (see Reproduce). Builds on `../sampling_from_fci_and_sector_projected_fci_2026-10-30/simulate_sampling_from_fci_and_sector_projected_fci.py` (systems, final solve, pipeline) |
| `cells/`, `cells.csv` | One JSON per cell; `cells.csv` is all of them, written by the report's tabulate script. Cells of two rankings dropped from the report on 2026-11-02 (W_C/\|C\| and the largest \|c_d\|) are still in `cells/` and are not read |
| `cache/` | Within-configuration Hamiltonians, circuit fits to FCI, circuit angles and shots per price |
| `tables/final_solve_audit.csv` | The audit stage: 594 water-filling and circuit-and-shots sets rebuilt from their seeds against PyCI's own lowest root |
| `logs/`, `provenance.json` | Prints of every cell; provenance per stage |

## Reproduce

From the repo root, about 25 min at 3 jobs (0.8 h of CPU in cells). A finished cell is never recomputed.

```bash
E=experiments/optimizing_sampling_wave_functions_with_fci_2026-10-31
.venv/bin/python $E/explore_fci_informed_sampling_wave_functions.py --stage prepare --jobs 3
.venv/bin/python $E/explore_fci_informed_sampling_wave_functions.py --stage cells --jobs 3 --arms deterministic_ranking energy_per_sd_global water_filling_global sharpened_fci_global
.venv/bin/python $E/explore_fci_informed_sampling_wave_functions.py --stage elimination --jobs 3
.venv/bin/python $E/explore_fci_informed_sampling_wave_functions.py --stage cells --jobs 3 --arms sharpened_fci_adaptive energy_per_sd_adaptive circuit_fit_to_fci_adaptive
.venv/bin/python $E/explore_fci_informed_sampling_wave_functions.py --stage circuit_prices --jobs 3
.venv/bin/python $E/explore_fci_informed_sampling_wave_functions.py --stage cells --jobs 3 --arms circuit_energy_per_sd
.venv/bin/python $E/explore_fci_informed_sampling_wave_functions.py --stage audit --jobs 3
```

Then the report's tables and figures: `.venv/bin/python experiments/sampling_from_fci_and_sector_projected_fci_2026-10-30/tabulate_and_plot_sampling_from_fci_and_sector_projected_fci.py`.
