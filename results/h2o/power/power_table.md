# Pilot power analysis: H$_2$O (cc-pVDZ, 6e,8o)

Replicates per cell for 80% power at alpha = 0.05 (two-sided), from the existing pilot data. Filter: `{"system": "1.44", "frame": "HF", "senset": "0-2-4", "window": 1, "beta": 0.0, "enrich_between_rounds": false, "enrich": true, "orbene": "auto", "angles": ["en-csf", "mp2", "uniform"]}`; rotation `none` (preference ['analytical_max20', 'none']); 120 rows in 40 cells.

## Pilot spread (y = log10 error in Ha)

| shots | cells used | stuck (left out) | replicates | pooled sigma | sigma, 80% UCL | typical cell SD | largest cell SD | e0 (mHa) | rho | pairs |
|---|---|---|---|---|---|---|---|---|---|---|
| 1e+03 | 10 | 0 | 30 | 0.273 | 0.319 | 0.156 | 0.528 | 14.4 | 0.04 | 135 |
| 1e+04 | 10 | 0 | 30 | 0.398 | 0.467 | 0.393 | 0.648 | 1.59 | -0.02 | 135 |
| 1e+05 | 10 | 0 | 30 | 0.485 | 0.568 | 0.321 | 0.761 | 0.137 | -0.01 | 135 |
| 1e+06 | 10 | 0 | 30 | 0.523 | 0.613 | 0.493 | 0.708 | 0.00436 | 0.51 | 135 |

Pooled sigma within each level of the crossed factors and of the experiment (a level far above the others drives the pooled value):

| factor | level | 1e+03 | 1e+04 | 1e+05 | 1e+06 |
|---|---|---|---|---|---|
| scorer | en | 0.314 | 0.544 | 0.263 | 0.601 |
| scorer | en_bandit_block | 0.314 | 0.318 | 0.632 | 0.580 |
| scorer | en_bandit_loo | 0.216 | 0.346 | 0.439 | 0.464 |
| scorer | uniform | 0.103 | 0.187 | 0.608 | 0.020 |
| rounds | 3.0 | 0.258 | 0.447 | 0.154 | 0.592 |
| rounds | 9.0 | 0.395 | 0.324 | 0.481 | 0.570 |
| rounds | 27.0 | 0.147 | 0.461 | 0.638 | 0.487 |
| rounds | nan | 0.103 | 0.187 | 0.608 | 0.020 |
| angles | mp2 | 0.273 | 0.398 | 0.485 | 0.523 |
| condition | H2O_compare_all | 0.273 | 0.398 | 0.485 | 0.523 |

## Replicates per cell

Columns: paired t with the pilot's correlation rho, paired t with rho = 0, Wilcoxon signed-rank (pilot residual pairs, then independent residuals), three-factor OLS contrast between two scorers (design {'scorer': 5, 'rounds': 2, 'angles': 3}), and the one-way F-test cross-check. `-` = not applicable (D >= e0); `>200` = beyond the search grid.

### 1e+03 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.002 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.1 mHa | 0.003 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.2 mHa | 0.006 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.5 mHa | 0.015 | >200 | >200 | >200 | >200 | >200 | >200 |
| 1 mHa | 0.031 | >200 | >200 | >200 | >200 | >200 | >200 |
| 1.6 mHa | 0.051 | >200 | >200 | >200 | >200 | 105 | 102 |
| 1.25x | 0.097 | 165 | 173 | 120 | 185 | 32 | 29 |
| 1.5x | 0.176 | 52 | 54 | 50 | 56 | 9 | 9 |
| 2x | 0.301 | 19 | 20 | 20 | 20 | 3 | 4 |

### 1e+03 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.002 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.1 mHa | 0.003 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.2 mHa | 0.006 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.5 mHa | 0.015 | >200 | >200 | >200 | >200 | >200 | >200 |
| 1 mHa | 0.031 | >200 | >200 | >200 | >200 | 65 | 65 |
| 1.6 mHa | 0.051 | 141 | 147 | 110 | 160 | 25 | 25 |
| 1.25x | 0.097 | 41 | 43 | 40 | 42 | 7 | 7 |
| 1.5x | 0.176 | 14 | 15 | 16 | 15 | 3 | 3 |
| 2x | 0.301 | 7 | 7 | 8 | 7 | 2 | 2 |

### 1e+04 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.014 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.1 mHa | 0.028 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.2 mHa | 0.058 | >200 | >200 | >200 | >200 | 170 | 167 |
| 0.5 mHa | 0.164 | 129 | 129 | 125 | 135 | 22 | 22 |
| 1 mHa | 0.431 | 21 | 21 | 23 | 23 | 4 | 4 |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | >200 | >200 | >200 | >200 | 65 | 61 |
| 1.5x | 0.176 | 113 | 113 | 115 | 120 | 19 | 19 |
| 2x | 0.301 | 40 | 40 | 44 | 44 | 7 | 7 |

### 1e+04 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.014 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.1 mHa | 0.028 | >200 | >200 | >200 | >200 | >200 | >200 |
| 0.2 mHa | 0.058 | >200 | >200 | >200 | >200 | 120 | 119 |
| 0.5 mHa | 0.164 | 92 | 92 | 95 | 100 | 15 | 16 |
| 1 mHa | 0.431 | 16 | 16 | 17 | 17 | 3 | 3 |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | >200 | >200 | >200 | >200 | 42 | 44 |
| 1.5x | 0.176 | 80 | 80 | 85 | 85 | 13 | 14 |
| 2x | 0.301 | 29 | 29 | 32 | 30 | 5 | 5 |

### 1e+05 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.197 | 133 | 133 | 135 | 135 | 23 | 22 |
| 0.1 mHa | 0.568 | 18 | 18 | 21 | 19 | 3 | 3 |
| 0.2 mHa | - | - | - | - | - | - | - |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | >200 | >200 | >200 | >200 | 90 | 91 |
| 1.5x | 0.176 | 166 | 166 | 170 | 175 | 27 | 28 |
| 2x | 0.301 | 58 | 58 | 65 | 60 | 10 | 10 |

### 1e+05 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | 0.197 | 44 | 44 | 46 | 46 | 8 | 8 |
| 0.1 mHa | 0.568 | 8 | 8 | 9 | 8 | 2 | 2 |
| 0.2 mHa | - | - | - | - | - | - | - |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 175 | 175 | 175 | 180 | 29 | 29 |
| 1.5x | 0.176 | 55 | 55 | 54 | 56 | 10 | 9 |
| 2x | 0.301 | 20 | 20 | 23 | 21 | 3 | 4 |

### 1e+06 shots, conservative: sigma at its 80% upper confidence limit

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | - | - | - | - | - | - | - |
| 0.1 mHa | - | - | - | - | - | - | - |
| 0.2 mHa | - | - | - | - | - | - | - |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | >200 | >200 | >200 | >200 | 110 | 105 |
| 1.5x | 0.176 | 95 | 193 | 125 | >200 | 32 | 32 |
| 2x | 0.301 | 34 | 68 | 40 | 80 | 11 | 12 |

### 1e+06 shots, typical: sigma = the median cell SD (optimistic for the noisiest cells)

| effect | delta (log10) | t, rho | t, rho=0 | Wilcoxon, rho | Wilcoxon, rho=0 | OLS | F check |
|---|---|---|---|---|---|---|---|
| 0.05 mHa | - | - | - | - | - | - | - |
| 0.1 mHa | - | - | - | - | - | - | - |
| 0.2 mHa | - | - | - | - | - | - | - |
| 0.5 mHa | - | - | - | - | - | - | - |
| 1 mHa | - | - | - | - | - | - | - |
| 1.6 mHa | - | - | - | - | - | - | - |
| 1.25x | 0.097 | 200 | >200 | >200 | >200 | 70 | 68 |
| 1.5x | 0.176 | 62 | 126 | 80 | 145 | 21 | 21 |
| 2x | 0.301 | 23 | 45 | 27 | 50 | 7 | 8 |

## Robustness of sigma to the nuisance factors

Pooled sigma with one nuisance moved off its default, relative to the default subset (median over shot budgets).

| nuisance | value | cells per budget | sigma ratio |
|---|---|---|---|
| system | 0.96 | 10 | 0.43 |
| system | 1.92 | 10 | 1.69 |
| window | 3.0 | 10 | 0.98 |
| beta | 2.0 | 10 | 0.78 |
| beta | 1.0 | 10 | 0.78 |
| beta | 0.5 | 10 | 0.78 |
| enrich | False | 10 | 1.00 |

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
