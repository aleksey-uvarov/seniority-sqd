# Pilot power analysis: [2Fe--2S] (10e,10o)

Replicates per cell for 80% power at alpha = 0.05 (two-sided), from the existing pilot data. Filter: `{"system": "fe2s2", "frame": "CASSCF", "senset": "0-2-4-6-8-10", "window": 1, "enrich_between_rounds": false, "skip_unfunded": false, "tol": "unset", "angles": ["en-csf", "mp2", "uniform"]}`; rotation `analytical_max20` (preference ['analytical_max20', 'none']); 800 rows in 148 cells.

## Pilot spread (y = log10 error in Ha)

| shots | cells used | stuck (left out) | replicates | pooled sigma | sigma, 80% UCL | typical cell SD | largest cell SD | e0 (mHa) | rho | pairs |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e+04 | 30 | 7 | 150 | 0.196 | 0.207 | 0.061 | 0.615 | 1 | 0.01 | 323 |
| 1e+05 | 30 | 7 | 150 | 0.107 | 0.113 | 0.058 | 0.227 | 0.444 | 0.03 | 323 |
| 1e+06 | 30 | 7 | 150 | 0.079 | 0.084 | 0.067 | 0.144 | 0.181 | -0.01 | 317 |
| 1e+07 | 30 | 7 | 150 | 0.101 | 0.107 | 0.070 | 0.239 | 0.0687 | 0.03 | 325 |

Pooled sigma within each level of the crossed factors and of the experiment (a level far above the others drives the pooled value):

| factor | level | 1e+04 | 1e+05 | 1e+06 | 1e+07 |
|---|---|---|---|---|---|
| scorer | en | 0.129 | 0.049 | 0.077 | 0.083 |
| scorer | en_bandit_block | 0.089 | 0.156 | 0.088 | 0.130 |
| scorer | en_bandit_loo | 0.330 | 0.123 | 0.057 | 0.088 |
| scorer | en_bandit_loo_goodturing | 0.159 | 0.022 | 0.067 | 0.151 |
| scorer | en_noamp | 0.034 | 0.042 | 0.043 | 0.072 |
| scorer | uniform | 0.107 | 0.114 | 0.117 | 0.090 |
| rounds | 3.0 | 0.111 | 0.103 | 0.073 | 0.097 |
| rounds | 9.0 | 0.270 | 0.108 | 0.070 | 0.109 |
| rounds | nan | 0.107 | 0.114 | 0.117 | 0.090 |
| angles | en-csf | 0.152 | 0.046 | 0.081 | 0.111 |
| angles | mp2 | 0.236 | 0.149 | 0.077 | 0.089 |
| condition | casscf_orbitals_broken_orbenes_sample-only | nan | nan | nan | nan |
| condition | casscf_orbitals_en_per_csf_orbene_en_bandit_goodturing_ablation-sample-only | 0.263 | 0.051 | 0.069 | 0.136 |
| condition | casscf_orbitals_en_per_csf_orbene_qsense_amp_ablation_sample-only | 0.071 | 0.038 | 0.073 | 0.054 |
| condition | casscf_orbitals_en_per_csf_orbene_sample-only | 0.097 | 0.047 | 0.091 | 0.124 |
| condition | casscf_orbitals_rohf_orbenes_sample-only | 0.259 | 0.122 | 0.083 | 0.109 |
| condition | casscf_orbitals_sample-only | 0.210 | 0.172 | 0.071 | 0.062 |

## Replicates per cell

Columns: paired t with the pilot's correlation rho, paired t with rho = 0, Wilcoxon signed-rank (pilot residual pairs, then independent residuals), three-factor OLS contrast between two scorers (design {'scorer': 5, 'rounds': 2, 'angles': 3}), and the one-way F-test cross-check. `-` = not applicable (D >= e0); `>200` = beyond the search grid.

### 1e+04 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.022 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.1 mHa | 0.046 | >200 | >200 | 140 | 165 | 56 | 54 |
| 0.2 mHa | 0.097 | 74 | 74 | 42 | 44 | 12 | 13 |
| 0.5 mHa | 0.301 | 10 | 10 | 10 | 11 | 2 | 2 |
| 1 mHa | 3.398 | 2 | 2 | 6 | 6 | 2 | 2 |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 74 | 74 | 42 | 44 | 12 | 13 |
| 1.5x | 0.176 | 24 | 24 | 19 | 18 | 4 | 4 |
| 2x | 0.301 | 10 | 10 | 10 | 11 | 2 | 2 |

### 1e+04 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.022 | 118 | 119 | 65 | 65 | 20 | 20 |
| 0.1 mHa | 0.046 | 30 | 30 | 21 | 21 | 5 | 5 |
| 0.2 mHa | 0.097 | 9 | 9 | 10 | 10 | 2 | 2 |
| 0.5 mHa | 0.301 | 3 | 3 | 6 | 6 | 2 | 2 |
| 1 mHa | 3.398 | 2 | 2 | 6 | 6 | 2 | ? |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 9 | 9 | 10 | 10 | 2 | 2 |
| 1.5x | 0.176 | 5 | 5 | 6 | 7 | 2 | 2 |
| 2x | 0.301 | 3 | 3 | 6 | 6 | 2 | 2 |

### 1e+05 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.052 | 75 | 77 | 58 | 70 | 13 | 13 |
| 0.1 mHa | 0.111 | 18 | 19 | 16 | 18 | 3 | 3 |
| 0.2 mHa | 0.260 | 6 | 6 | 7 | 7 | 2 | 2 |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 23 | 24 | 19 | 23 | 4 | 4 |
| 1.5x | 0.176 | 9 | 9 | 10 | 10 | 2 | 2 |
| 2x | 0.301 | 5 | 5 | 6 | 6 | 2 | 2 |

### 1e+05 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.052 | 22 | 22 | 18 | 21 | 4 | 4 |
| 0.1 mHa | 0.111 | 7 | 7 | 7 | 8 | 2 | 2 |
| 0.2 mHa | 0.260 | 4 | 4 | 6 | 6 | 2 | 2 |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 8 | 8 | 9 | 9 | 2 | 2 |
| 1.5x | 0.176 | 4 | 4 | 6 | 6 | 2 | 2 |
| 2x | 0.301 | 3 | 3 | 6 | 6 | 2 | 2 |

### 1e+06 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.140 | 8 | 8 | 10 | 9 | 2 | 2 |
| 0.1 mHa | 0.349 | 4 | 4 | 6 | 6 | 2 | 2 |
| 0.2 mHa | - | - | - | - | - | - | - |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 14 | 14 | 16 | 15 | 3 | 3 |
| 1.5x | 0.176 | 6 | 6 | 7 | 7 | 2 | 2 |
| 2x | 0.301 | 4 | 4 | 6 | 6 | 2 | 2 |

### 1e+06 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.140 | 6 | 6 | 7 | 7 | 2 | 2 |
| 0.1 mHa | 0.349 | 3 | 3 | 6 | 6 | 2 | 2 |
| 0.2 mHa | - | - | - | - | - | - | - |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 10 | 10 | 12 | 11 | 2 | 2 |
| 1.5x | 0.176 | 5 | 5 | 6 | 6 | 2 | 2 |
| 2x | 0.301 | 4 | 4 | 6 | 6 | 2 | 2 |

### 1e+07 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.565 | 3 | 3 | 6 | 6 | 2 | 2 |
| 0.1 mHa | - | - | - | - | - | - | - |
| 0.2 mHa | - | - | - | - | - | - | - |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 21 | 22 | 20 | 22 | 4 | 4 |
| 1.5x | 0.176 | 8 | 8 | 9 | 9 | 2 | 2 |
| 2x | 0.301 | 5 | 5 | 6 | 6 | 2 | 2 |

### 1e+07 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.565 | 3 | 3 | 6 | 6 | 2 | 2 |
| 0.1 mHa | - | - | - | - | - | - | - |
| 0.2 mHa | - | - | - | - | - | - | - |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 11 | 11 | 12 | 11 | 2 | 2 |
| 1.5x | 0.176 | 5 | 5 | 7 | 7 | 2 | 2 |
| 2x | 0.301 | 4 | 4 | 6 | 6 | 2 | 2 |

## Robustness of sigma to the nuisance factors

Pooled sigma with one nuisance moved off its default, relative to the default subset (median over shot budgets).

| nuisance | value | cells per budget | sigma ratio |
|---|---|---|---|
| frame | DMRG | 7 | 1.21 |
| senset | 8-10 | 15 | 0.10 |
| senset | 6-8-10 | 30 | 0.67 |
| window | 3.0 | 18 | 0.92 |
| window | 9.0 | 14 | 0.75 |
| window | 5.0 | 14 | 0.75 |
| skip_unfunded | True | 18 | 0.99 |
| tol | 1e-06 | 30 | 1.00 |
| tol | 1e-08 | 30 | 1.00 |
| tol | 1e-10 | 30 | 0.99 |
| tol | 1e-12 | 30 | 1.00 |
| tol | 0.0001 | 30 | 1.00 |
| pp_rot | none | 37 | 0.85 |

## Assumptions and caveats

- The pilot is legacy data: sampled before the UCSF-order fix (a random draw of the pair order) and before the current code. Its spreads inform the re-run; they are not measurements of it.
- sigma is the pooled within-cell SD of log10(error): the replicate-to-replicate spread of one configuration, estimated separately at each budget. Cells differing in any knob (including the experiment) are separate cells. A pooled SD assumes equal spread everywhere; the by-level table shows where it does not hold.
- Stuck cells (28: every replicate gives the same energy, from casscf_orbitals_broken_orbenes_sample-only) and cells with one replicate (0) carry no replicate-to-replicate spread and are left out of sigma, e0 and the residual pool.
- Effects: D mHa becomes a log effect at e0, the geometric mean of the cell-mean errors of the subset at that budget; a different baseline changes the log effect, not sigma.
- Paired t: SD of the differences is sigma * sqrt(2 (1 - rho)); rho comes from residual pairs of cells of one experiment sharing seeds (fewer than 10 pairs: rho = 0), capped at 0.95. Legacy seeds may not have been matched across methods; the re-runs pair by design.
- Wilcoxon: simulated from the pilot's own scaled residuals (2000 draws per n, no normality assumed), exact two-sided signed-rank p-values. With n <= 5 pairs the smallest attainable p is 0.0625, so n >= 6 is a floor, not a power result. Heavy-tailed pilot residuals make it need fewer replicates than the t-test.
- OLS: all interactions of the crossed factors (cell-means model), so the power of the contrast between two scorers, averaged over the other factors, does not depend on the other effects in a balanced design; simulated from normal errors with the pilot sigma. The F-test column ignores the degrees of freedom the other cells cost (slightly optimistic).
- Monte-Carlo error of a simulated power is about 1% near 80%, so a simulated value can be off by one grid step.
- Replicates are independent draws of the sampling stage only; every comparison holds the Hamiltonian, frame and UCSF pool fixed.
