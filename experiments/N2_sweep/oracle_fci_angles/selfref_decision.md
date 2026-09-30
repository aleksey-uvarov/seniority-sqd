# Decision rule, saddle frame (2.50 A main, 1.10 A control)

## G1: mp2  ->  does NOT fix it
- FAIL  (1) singlet in every seed from 1e5
- FAIL  (2) beats F beyond spread at 1e6, 1e7  [1e+06: F-G = -0.155 vs spread 0.104; 1e+07: F-G = +0.058 vs spread 0.099]
- FAIL  (3) no worse than A at 1.10 A beyond spread  [1e+04: G-A = +9.719 vs spread 12.184; 1e+05: G-A = +7.826 vs spread 5.262; 1e+06: G-A = +2.605 vs spread 1.301; 1e+07: G-A = +0.537 vs spread 0.833]

## G2: e0 (E_HF + MP2)  ->  does NOT fix it
- FAIL  (1) singlet in every seed from 1e5
- FAIL  (2) beats F beyond spread at 1e6, 1e7  [1e+06: F-G = +0.077 vs spread 0.144; 1e+07: F-G = +0.052 vs spread 0.099]
- PASS  (3) no worse than A at 1.10 A beyond spread  [1e+04: G-A = +0.130 vs spread 12.340; 1e+05: G-A = -0.290 vs spread 3.434; 1e+06: G-A = +0.359 vs spread 0.955; 1e+07: G-A = -0.103 vs spread 0.211]

## G2d: e0 (E_FCI, diagnostic)  ->  does NOT fix it
- FAIL  (1) singlet in every seed from 1e5
- FAIL  (2) beats F beyond spread at 1e6, 1e7  [1e+06: F-G = -0.863 vs spread 0.831; 1e+07: F-G = +0.025 vs spread 0.099]
- PASS  (3) no worse than A at 1.10 A beyond spread  [1e+04: G-A = +5.152 vs spread 12.184; 1e+05: G-A = +1.218 vs spread 2.901; 1e+06: G-A = +0.812 vs spread 1.112; 1e+07: G-A = -0.116 vs spread 0.211]

## G1 vs G1i (does the donor seeding dominate?), 2.50 A saddle, error mHa mean +- sd (singlets/5)
- 1e+04: G1 11.389 +- 2.405 (0/5)   G1i 6.944 +- 1.130 (0/5)
- 1e+05: G1 7.320 +- 0.165 (0/5)   G1i 3.577 +- 0.240 (0/5)
- 1e+06: G1 2.066 +- 0.104 (5/5)   G1i 1.858 +- 0.139 (5/5)
- 1e+07: G1 1.275 +- 0.049 (5/5)   G1i 1.384 +- 0.121 (5/5)

## Preference: no rule passes the pre-registered rule