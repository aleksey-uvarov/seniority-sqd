# Pilot power analysis: N$_2$ (cc-pVDZ, 10e,10o)

Replicates per cell for 80% power at alpha = 0.05 (two-sided), from the existing pilot data. Filter: `{"system": "1.10", "frame": "HF", "senset": "0-2-4-6", "window": 1, "enrich_between_rounds": false, "angles": ["en-csf", "mp2", "uniform"]}`; rotation `analytical_max20` (preference ['analytical_max20', 'none']); 472 rows in 80 cells.

## Pilot spread (y = log10 error in Ha)

| shots | cells used | stuck (left out) | replicates | pooled sigma | sigma, 80% UCL | typical cell SD | largest cell SD | e0 (mHa) | rho | pairs |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e+04 | 20 | 0 | 94 | 0.236 | 0.254 | 0.114 | 1.127 | 11.2 | 0.47 | 164 |
| 1e+05 | 20 | 0 | 94 | 0.433 | 0.467 | 0.062 | 1.698 | 2.41 | 0.67 | 164 |
| 1e+06 | 20 | 0 | 94 | 0.083 | 0.089 | 0.071 | 0.185 | 0.603 | -0.05 | 164 |
| 1e+07 | 20 | 0 | 94 | 0.117 | 0.126 | 0.019 | 0.259 | 0.221 | 0.04 | 164 |

Pooled sigma within each level of the crossed factors and of the experiment (a level far above the others drives the pooled value):

| factor | level | 1e+04 | 1e+05 | 1e+06 | 1e+07 |
|---|---|---|---|---|---|
| scorer | en | 0.331 | 0.474 | 0.045 | 0.017 |
| scorer | en_bandit_block | 0.096 | 0.180 | 0.151 | 0.250 |
| scorer | en_bandit_loo | 0.121 | 0.073 | 0.121 | 0.170 |
| scorer | en_noamp | 0.148 | 0.563 | 0.033 | 0.008 |
| scorer | uniform | 0.220 | 0.381 | 0.098 | 0.140 |
| rounds | 3.0 | 0.108 | 0.068 | 0.091 | 0.119 |
| rounds | 9.0 | 0.311 | 0.605 | 0.065 | 0.104 |
| rounds | nan | 0.220 | 0.381 | 0.098 | 0.140 |
| angles | en-csf | 0.097 | 0.052 | 0.048 | 0.034 |
| angles | mp2 | 0.114 | 0.121 | 0.115 | 0.181 |
| angles | uniform | 0.749 | 1.491 | 0.081 | 0.093 |
| condition | HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only | 0.081 | 0.045 | 0.040 | 0.039 |
| condition | HF_orbitals_sample-only | 0.114 | 0.121 | 0.115 | 0.181 |
| condition | HF_orbitals_uniform_angles_ablation_sample-only | 0.749 | 1.491 | 0.081 | 0.093 |
| condition | stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only | 0.110 | 0.059 | 0.055 | 0.028 |

## Replicates per cell

Columns: paired t with the pilot's correlation rho, paired t with rho = 0, Wilcoxon signed-rank (pilot residual pairs, then independent residuals), three-factor OLS contrast between two scorers (design {'scorer': 5, 'rounds': 2, 'angles': 3}), and the one-way F-test cross-check. `-` = not applicable (D >= e0); `>200` = beyond the search grid.

### 1e+04 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.002 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.1 mHa | 0.004 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.2 mHa | 0.008 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.5 mHa | 0.020 | >200 | >200 | >200 | >200 | >200 | >200 |
| 1 mHa | 0.040 | >200 | >200 | 155 | 200 | 105 | 104 |
| 1.6 mHa | 0.067 | 123 | >200 | 58 | 80 | 40 | 39 |
| 1.25x | 0.097 | 60 | 110 | 30 | 40 | 19 | 19 |
| 1.5x | 0.176 | 20 | 35 | 13 | 18 | 6 | 6 |
| 2x | 0.301 | 9 | 14 | 6 | 12 | 3 | 3 |

### 1e+04 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.002 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.1 mHa | 0.004 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.2 mHa | 0.008 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.5 mHa | 0.020 | >200 | >200 | 125 | 175 | 90 | 88 |
| 1 mHa | 0.040 | 69 | 127 | 34 | 46 | 22 | 21 |
| 1.6 mHa | 0.067 | 27 | 48 | 16 | 22 | 8 | 8 |
| 1.25x | 0.097 | 14 | 24 | 12 | 14 | 4 | 4 |
| 1.5x | 0.176 | 6 | 9 | 6 | 10 | 2 | 2 |
| 2x | 0.301 | 4 | 5 | 6 | 6 | 2 | 2 |

### 1e+05 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.009 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.1 mHa | 0.018 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.2 mHa | 0.038 | >200 | >200 | 180 | 155 | >200 | >200 |
| 0.5 mHa | 0.101 | 112 | >200 | 32 | 36 | 60 | 56 |
| 1 mHa | 0.233 | 23 | 65 | 12 | 21 | 11 | 11 |
| 1.6 mHa | 0.475 | 8 | 18 | 6 | 16 | 3 | 3 |
| 1.25x | 0.097 | 121 | >200 | 34 | 36 | 60 | 61 |
| 1.5x | 0.176 | 38 | 113 | 14 | 22 | 19 | 19 |
| 2x | 0.301 | 15 | 40 | 8 | 17 | 7 | 7 |

### 1e+05 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.009 | >200 | >200 | 58 | 60 | 125 | 121 |
| 0.1 mHa | 0.018 | 60 | 179 | 19 | 26 | 32 | 30 |
| 0.2 mHa | 0.038 | 16 | 45 | 8 | 20 | 8 | 8 |
| 0.5 mHa | 0.101 | 5 | 8 | 6 | 10 | 2 | 2 |
| 1 mHa | 0.233 | 3 | 4 | 6 | 6 | 2 | 2 |
| 1.6 mHa | 0.475 | 3 | 3 | 6 | 6 | 2 | 2 |
| 1.25x | 0.097 | 5 | 9 | 6 | 11 | 2 | 2 |
| 1.5x | 0.176 | 3 | 5 | 6 | 7 | 2 | 2 |
| 2x | 0.301 | 3 | 3 | 6 | 6 | 2 | 2 |

### 1e+06 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.038 | 91 | 91 | 100 | 85 | 15 | 15 |
| 0.1 mHa | 0.079 | 23 | 23 | 24 | 23 | 4 | 4 |
| 0.2 mHa | 0.175 | 7 | 7 | 7 | 7 | 2 | 2 |
| 0.5 mHa | 0.766 | 3 | 3 | 6 | 6 | 2 | 2 |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 16 | 16 | 17 | 17 | 3 | 3 |
| 1.5x | 0.176 | 7 | 7 | 7 | 7 | 2 | 2 |
| 2x | 0.301 | 4 | 4 | 6 | 6 | 2 | 2 |

### 1e+06 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.038 | 58 | 58 | 65 | 56 | 10 | 10 |
| 0.1 mHa | 0.079 | 15 | 15 | 16 | 16 | 3 | 3 |
| 0.2 mHa | 0.175 | 5 | 5 | 7 | 7 | 2 | 2 |
| 0.5 mHa | 0.766 | 3 | 3 | 6 | 6 | 2 | 2 |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 11 | 11 | 12 | 12 | 2 | 2 |
| 1.5x | 0.176 | 5 | 5 | 7 | 7 | 2 | 2 |
| 2x | 0.301 | 4 | 4 | 6 | 6 | 2 | 2 |

### 1e+07 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.111 | 22 | 23 | 23 | 21 | 4 | 4 |
| 0.1 mHa | 0.261 | 6 | 6 | 7 | 7 | 2 | 2 |
| 0.2 mHa | 1.017 | 3 | 3 | 6 | 6 | 2 | 2 |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 28 | 29 | 29 | 24 | 5 | 5 |
| 1.5x | 0.176 | 10 | 11 | 11 | 12 | 2 | 2 |
| 2x | 0.301 | 5 | 5 | 7 | 7 | 2 | 2 |

### 1e+07 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.111 | 3 | 3 | 6 | 6 | 2 | 2 |
| 0.1 mHa | 0.261 | 3 | 3 | 6 | 6 | 2 | 2 |
| 0.2 mHa | 1.017 | 2 | 2 | 6 | 6 | 2 | ? |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 3 | 3 | 6 | 6 | 2 | 2 |
| 1.5x | 0.176 | 3 | 3 | 6 | 6 | 2 | 2 |
| 2x | 0.301 | 3 | 3 | 6 | 6 | 2 | 2 |

## Robustness of sigma to the nuisance factors

Pooled sigma with one nuisance moved off its default, relative to the default subset (median over shot budgets).

| nuisance | value | cells per budget | sigma ratio |
|---|---|---|---|
| system | 1.50 | 15 | 0.66 |
| system | 2.50 | 15 | 0.68 |
| system | 1.50-stable | 5 | 0.24 |
| system | 2.50-stable | 5 | 0.01 |
| frame | DMRG | 7 | 0.61 |
| window | 3.0 | 16 | 0.91 |
| pp_rot | none | 10 | 1.32 |
| pp_rot | analytical_max1 | 7 | 0.69 |

## Assumptions and caveats

- The pilot is legacy data: sampled before the UCSF-order fix (a random draw of the pair order) and before the current code. Its spreads inform the re-run; they are not measurements of it.
- sigma is the pooled within-cell SD of log10(error): the replicate-to-replicate spread of one configuration, estimated separately at each budget. Cells differing in any knob (including the experiment) are separate cells. A pooled SD assumes equal spread everywhere; the by-level table shows where it does not hold.
- Stuck cells (0: every replicate gives the same energy, from no experiment) and cells with one replicate (0) carry no replicate-to-replicate spread and are left out of sigma, e0 and the residual pool.
- Effects: D mHa becomes a log effect at e0, the geometric mean of the cell-mean errors of the subset at that budget; a different baseline changes the log effect, not sigma.
- Paired t: SD of the differences is sigma * sqrt(2 (1 - rho)); rho comes from residual pairs of cells of one experiment sharing seeds (fewer than 10 pairs: rho = 0), capped at 0.95. Legacy seeds may not have been matched across methods; the re-runs pair by design.
- Wilcoxon: simulated from the pilot's own scaled residuals (2000 draws per n, no normality assumed), exact two-sided signed-rank p-values. With n <= 5 pairs the smallest attainable p is 0.0625, so n >= 6 is a floor, not a power result. Heavy-tailed pilot residuals make it need fewer replicates than the t-test.
- OLS: all interactions of the crossed factors (cell-means model), so the power of the contrast between two scorers, averaged over the other factors, does not depend on the other effects in a balanced design; simulated from normal errors with the pilot sigma. The F-test column ignores the degrees of freedom the other cells cost (slightly optimistic).
- Monte-Carlo error of a simulated power is about 1% near 80%, so a simulated value can be off by one grid step.
- Replicates are independent draws of the sampling stage only; every comparison holds the Hamiltonian, frame and UCSF pool fixed.
