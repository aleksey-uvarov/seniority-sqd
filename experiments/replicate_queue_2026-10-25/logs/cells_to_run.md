# Cells to run for replicates (proposal, 2026-10-24)

Every run spin-targeted, exact PT where the arm says so, post-processing with the final analytical rotation (20), the subspace-state export on.
Seed = replicate index of the study (its seed salt). Times: the median of the cell's recorded runs (sample + processing), in hours per run.
Not listed: the non-spin-targeted uniform baselines (owner, 2026-10-23: not replicated).

| group | cells | runs | call-h |
|---|---|---|---|
| A | 8.0 | 18.0 | 22.8 |
| B | 16.0 | 16.0 | 9.4 |
| C | 75.0 | 150.0 | 6.5 |
| D | 132.0 | 264.0 | 83.2 |
| E | 30.0 | 90.0 | 3.3 |

## A. N2 (10e,14o) headline, saved states with no replicate: reruns of existing seeds (must reproduce the record)

| system | arm | allocation | R | shots | seeds recorded | seeds with states | seeds to run | h per run |
|---|---|---|---|---|---|---|---|---|
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e7 | 1, 2, 3 | 1 | 2, 3 | 0.23 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e7 | 1, 2, 3 | 1 | 2, 3 | 0.97 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e7 | 1, 2, 3 | 1 | 2, 3 | 0.27 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e7 | 1, 2, 3 | 1 | 2, 3 | 2.40 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e7 | 1, 2, 3 | 1 | 2, 3 | 0.33 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e8 | 1, 2, 3 | - | 1, 2, 3 | 0.46 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e7 | 1, 2, 3 | 1 | 2, 3 | 2.91 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e8 | 1, 2, 3 | - | 1, 2, 3 | 2.42 |

## B. N2 (10e,14o) headline, seed 1 without saved states (cells that already have 2 seeds with states): reruns

| system | arm | allocation | R | shots | seeds recorded | seeds with states | seeds to run | h per run |
|---|---|---|---|---|---|---|---|---|
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e5 | 1, 2, 3 | 2, 3 | 1 | 0.10 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e6 | 1, 2, 3 | 2, 3 | 1 | 0.12 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e8 | 1, 2, 3 | 2, 3 | 1 | 0.29 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e5 | 1, 2, 3 | 2, 3 | 1 | 0.36 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e6 | 1, 2, 3 | 2, 3 | 1 | 0.55 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e8 | 1, 2, 3 | 2, 3 | 1 | 1.26 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e5 | 1, 2, 3 | 2, 3 | 1 | 0.12 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e6 | 1, 2, 3 | 2, 3 | 1 | 0.16 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e8 | 1, 2, 3 | 2, 3 | 1 | 0.39 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e5 | 1, 2, 3 | 2, 3 | 1 | 0.60 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e6 | 1, 2, 3 | 2, 3 | 1 | 0.98 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e8 | 1, 2, 3 | 2, 3 | 1 | 2.10 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e5 | 1, 2, 3 | 2, 3 | 1 | 0.15 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e6 | 1, 2, 3 | 2, 3 | 1 | 0.21 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e5 | 1, 2, 3 | 2, 3 | 1 | 0.77 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e6 | 1, 2, 3 | 2, 3 | 1 | 1.26 |

## C. Fe2S2 (10e,10o) arms with one seed: seeds 2 and 3 (new runs)

| system | arm | allocation | R | shots | seeds recorded | seeds with states | seeds to run | h per run |
|---|---|---|---|---|---|---|---|---|
| Fe2S2 (10e,10o) | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.00 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.00 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.00 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-10, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-10, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.05 |
| Fe2S2 (10e,10o) | D_res > 1e-10, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.06 |
| Fe2S2 (10e,10o) | D_res > 1e-10, fixed angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.13 |
| Fe2S2 (10e,10o) | D_res > 1e-10, fixed angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 0.16 |
| Fe2S2 (10e,10o) | D_res > 1e-10, fixed angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 0.16 |
| Fe2S2 (10e,10o) | D_res > 1e-10, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.04 |
| Fe2S2 (10e,10o) | D_res > 1e-10, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.05 |
| Fe2S2 (10e,10o) | D_res > 1e-10, psi_0 angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.06 |
| Fe2S2 (10e,10o) | D_res > 1e-10, psi_0 angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.13 |
| Fe2S2 (10e,10o) | D_res > 1e-10, psi_0 angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 0.16 |
| Fe2S2 (10e,10o) | D_res > 1e-10, psi_0 angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 0.17 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | residual norm | 3 | 1e5 | 1 | - | 2, 3 | 0.00 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | residual norm | 3 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | residual norm | 3 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | residual norm | 5 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | residual norm | 5 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | residual norm | 5 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | uniform over admitted states | 5 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | uniform over admitted states | 5 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | uniform over admitted states | 5 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | residual norm | 5 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | residual norm | 5 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | residual norm | 5 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | uniform over admitted states | 5 | 1e5 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | uniform over admitted states | 5 | 1e6 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | uniform over admitted states | 5 | 1e7 | 1 | - | 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-7, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.02 |
| Fe2S2 (10e,10o) | D_res > 1e-7, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-7, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-7, fixed angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.07 |
| Fe2S2 (10e,10o) | D_res > 1e-7, fixed angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 0.06 |
| Fe2S2 (10e,10o) | D_res > 1e-7, fixed angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 0.06 |
| Fe2S2 (10e,10o) | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.02 |
| Fe2S2 (10e,10o) | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.04 |
| Fe2S2 (10e,10o) | D_res > 1e-7, psi_0 angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.07 |
| Fe2S2 (10e,10o) | D_res > 1e-7, psi_0 angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 0.06 |
| Fe2S2 (10e,10o) | D_res > 1e-7, psi_0 angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 0.06 |
| Fe2S2 (10e,10o) | D_res > 1e-8, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-8, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.04 |
| Fe2S2 (10e,10o) | D_res > 1e-8, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.05 |
| Fe2S2 (10e,10o) | D_res > 1e-8, fixed angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.09 |
| Fe2S2 (10e,10o) | D_res > 1e-8, fixed angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 0.11 |
| Fe2S2 (10e,10o) | D_res > 1e-8, fixed angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 0.11 |
| Fe2S2 (10e,10o) | D_res > 1e-8, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-8, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.04 |
| Fe2S2 (10e,10o) | D_res > 1e-8, psi_0 angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.05 |
| Fe2S2 (10e,10o) | D_res > 1e-8, psi_0 angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.10 |
| Fe2S2 (10e,10o) | D_res > 1e-8, psi_0 angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 0.11 |
| Fe2S2 (10e,10o) | D_res > 1e-8, psi_0 angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 0.11 |
| Fe2S2 (10e,10o) | every state from round 1 | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.13 |
| Fe2S2 (10e,10o) | every state from round 1 | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.11 |
| Fe2S2 (10e,10o) | every state from round 1 | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.09 |

## D. N2 (10e,14o) arms with one seed: seeds 2 and 3 (new runs)

| system | arm | allocation | R | shots | seeds recorded | seeds with states | seeds to run | h per run |
|---|---|---|---|---|---|---|---|---|
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.02 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.04 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.01 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.03 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.05 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.05 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.05 |
| N2 (10e,14o) 1.10 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.05 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.13 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e8 | 1 | - | 2, 3 | 0.22 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.26 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 0.44 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 0.81 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e8 | 1 | - | 2, 3 | 1.11 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e5 | 1 | - | 2, 3 | 0.03 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e6 | 1 | - | 2, 3 | 0.04 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e7 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e8 | 1 | - | 2, 3 | 0.14 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.03 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.04 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.08 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e8 | 1 | - | 2, 3 | 0.20 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e5 | 1 | - | 2, 3 | 0.07 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e6 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e7 | 1 | - | 2, 3 | 0.17 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e8 | 1 | - | 2, 3 | 0.20 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.08 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.13 |
| N2 (10e,14o) 1.10 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e8 | 1 | - | 2, 3 | 0.25 |
| N2 (10e,14o) 1.10 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.04 |
| N2 (10e,14o) 1.10 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.08 |
| N2 (10e,14o) 1.10 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.22 |
| N2 (10e,14o) 1.10 A | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.08 |
| N2 (10e,14o) 1.10 A | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.13 |
| N2 (10e,14o) 1.10 A | every state from round 1 | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.80 |
| N2 (10e,14o) 1.10 A | every state from round 1 | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 1.19 |
| N2 (10e,14o) 1.10 A | every state from round 1 | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 1.83 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.02 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.03 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.02 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.03 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.04 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.08 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.10 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.07 |
| N2 (10e,14o) 1.50 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.08 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.07 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.10 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.20 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e8 | 1 | - | 2, 3 | 0.40 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.51 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 0.88 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 1.32 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e8 | 1 | - | 2, 3 | 1.80 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e5 | 1 | - | 2, 3 | 0.04 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e6 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e7 | 1 | - | 2, 3 | 0.12 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e8 | 1 | - | 2, 3 | 0.27 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.14 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e8 | 1 | - | 2, 3 | 0.23 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e5 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e6 | 1 | - | 2, 3 | 0.12 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e7 | 1 | - | 2, 3 | 0.19 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e8 | 1 | - | 2, 3 | 0.25 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.13 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.22 |
| N2 (10e,14o) 1.50 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e8 | 1 | - | 2, 3 | 0.29 |
| N2 (10e,14o) 1.50 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 1.50 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.14 |
| N2 (10e,14o) 1.50 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.25 |
| N2 (10e,14o) 1.50 A | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.11 |
| N2 (10e,14o) 1.50 A | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.19 |
| N2 (10e,14o) 1.50 A | every state from round 1 | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 1.07 |
| N2 (10e,14o) 1.50 A | every state from round 1 | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 1.61 |
| N2 (10e,14o) 1.50 A | every state from round 1 | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 2.82 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.02 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.05 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.01 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.02 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.04 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.08 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.10 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.13 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.07 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.08 |
| N2 (10e,14o) 2.50 A | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.12 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.14 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.24 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | exact PT | 3 | 1e8 | 1 | - | 2, 3 | 0.43 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e5 | 1 | - | 2, 3 | 0.62 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e6 | 1 | - | 2, 3 | 1.12 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e7 | 1 | - | 2, 3 | 1.54 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | exact PT | 5 | 1e8 | 1 | - | 2, 3 | 2.22 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e5 | 1 | - | 2, 3 | 0.05 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e6 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e7 | 1 | - | 2, 3 | 0.14 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | residual norm | 3 | 1e8 | 1 | - | 2, 3 | 0.22 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.06 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.18 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e8 | 1 | - | 2, 3 | 0.30 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e5 | 1 | - | 2, 3 | 0.13 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e6 | 1 | - | 2, 3 | 0.17 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e7 | 1 | - | 2, 3 | 0.20 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e8 | 1 | - | 2, 3 | 0.27 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e5 | 1 | - | 2, 3 | 0.12 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e6 | 1 | - | 2, 3 | 0.15 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e7 | 1 | - | 2, 3 | 0.25 |
| N2 (10e,14o) 2.50 A | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e8 | 1 | - | 2, 3 | 0.35 |
| N2 (10e,14o) 2.50 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.09 |
| N2 (10e,14o) 2.50 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.19 |
| N2 (10e,14o) 2.50 A | D_res > 1e-7, fixed angles | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 0.32 |
| N2 (10e,14o) 2.50 A | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 0.15 |
| N2 (10e,14o) 2.50 A | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 0.28 |
| N2 (10e,14o) 2.50 A | every state from round 1 | exact PT | 3 | 1e5 | 1 | - | 2, 3 | 1.79 |
| N2 (10e,14o) 2.50 A | every state from round 1 | exact PT | 3 | 1e6 | 1 | - | 2, 3 | 1.91 |
| N2 (10e,14o) 2.50 A | every state from round 1 | exact PT | 3 | 1e7 | 1 | - | 2, 3 | 2.63 |

## E. Fe2S2 (10e,10o) at 1e4 shots (new budget): seeds 1-3 of every spin-targeted arm

| system | arm | allocation | R | shots | seeds recorded | seeds with states | seeds to run | h per run |
|---|---|---|---|---|---|---|---|---|
| Fe2S2 (10e,10o) | D_2state > 1e-6, fixed angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, fixed angles | uniform over admitted states | 3 | 1e4 | - | - | 1, 2, 3 | 0.00 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, psi_0 angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_2state > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-10, fixed angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-10, fixed angles | exact PT | 5 | 1e4 | - | - | 1, 2, 3 | 0.13 |
| Fe2S2 (10e,10o) | D_res > 1e-10, psi_0 angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.04 |
| Fe2S2 (10e,10o) | D_res > 1e-10, psi_0 angles | exact PT | 5 | 1e4 | - | - | 1, 2, 3 | 0.13 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | exact PT | 5 | 1e4 | - | - | 1, 2, 3 | 0.02 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | residual norm | 3 | 1e4 | - | - | 1, 2, 3 | 0.00 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | residual norm | 5 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | uniform over admitted states | 3 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, fixed angles | uniform over admitted states | 5 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | exact PT | 5 | 1e4 | - | - | 1, 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | residual norm | 3 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | residual norm | 5 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | uniform over admitted states | 3 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-6, psi_0 angles | uniform over admitted states | 5 | 1e4 | - | - | 1, 2, 3 | 0.01 |
| Fe2S2 (10e,10o) | D_res > 1e-7, fixed angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.02 |
| Fe2S2 (10e,10o) | D_res > 1e-7, fixed angles | exact PT | 5 | 1e4 | - | - | 1, 2, 3 | 0.07 |
| Fe2S2 (10e,10o) | D_res > 1e-7, psi_0 angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.02 |
| Fe2S2 (10e,10o) | D_res > 1e-7, psi_0 angles | exact PT | 5 | 1e4 | - | - | 1, 2, 3 | 0.07 |
| Fe2S2 (10e,10o) | D_res > 1e-8, fixed angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-8, fixed angles | exact PT | 5 | 1e4 | - | - | 1, 2, 3 | 0.09 |
| Fe2S2 (10e,10o) | D_res > 1e-8, psi_0 angles | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.03 |
| Fe2S2 (10e,10o) | D_res > 1e-8, psi_0 angles | exact PT | 5 | 1e4 | - | - | 1, 2, 3 | 0.10 |
| Fe2S2 (10e,10o) | every state from round 1 | exact PT | 3 | 1e4 | - | - | 1, 2, 3 | 0.13 |
| Fe2S2 (10e,10o) | uniform baseline (spin-targeted) | uniform | - | 1e4 | - | - | 1, 2, 3 | 0.04 |
