# N2 (10e,14o) variable-rounds loop at b = 1e5 / 1e6, epsilon_1 = 1e-6, epsilon_2 = 1e-3 / 1e-4 Ha (declared 2026-11-26)

Owner, 2026-11-26: "try b = 1e5 and 1e6, epsilon_1 = 1e-6, epsilon_2 = 1e-3 and 1e-4; time this; replicates; ablations". The headline and the
residual-norm scorer only (no full grid).

Study: `studies/n2_14o_window0-13_rounds_and_shots_b1e5_b1e6_eps1_1e-6.toml` (generator study; no report built). Two experiments, each one
process per geometry and replicate that runs its 4 configurations one after another (b x epsilon_2):
`headline_exact_pt_b_1e5_1e6` (exact PT without amplitude access) and `headline_residual_norm_b_1e5_1e6` (residual norm, not squared).
epsilon_2 = 1e-3 / 1e-4 Ha is `sector_admission_threshold` 1e-6 / 1e-8 Ha^2 (support_residual_norm). Seeds: the 14o study's seed_salt, 3
replicates declared. UCSF cache: a copy of the 14o study's (`ucsf_cache/`).

Timing pilot (started 2026-11-26 23:49): replicate 1, N2 1.10 A, both scorers side by side, `run_pilot.sh`; log `run.log`, `sweep_*.log`.
Replicates 2-3, the other geometries and the ablation arms (uniform shots over the admitted states, fixed sectors + exact PT, flat draws)
wait for the pilot's times. Prior 14o times (b = 1e5, epsilon_1 = 1e-5, epsilon_2 = 1e-3 Ha, exact PT, one seed): 27 / 69 / 92 min at 1.10 / 1.50 / 2.50 A.

## Change 2026-11-27 (owner): epsilon_1 = 1e-5 Ha for tonight

The epsilon_1 = 1e-6 pilot ran 1 h 25 min and was stopped: its first exact-PT setting (b = 1e5, 1.10 A) took 54 min of sampling and ended at 51 rounds,
2.1e7 shots, 122,444 SDs; the other settings were far from done. Its outputs are kept in `sweep_root_eps1_1e-6_pilot_stopped_2026-11-27/` (logs `*_eps1_1e-6_pilot.log`,
`run_pilot_eps1_1e-6.log`); its study is `studies/n2_14o_window0-13_rounds_and_shots_b1e5_b1e6_eps1_1e-6.toml`.

New study `studies/n2_14o_window0-13_rounds_and_shots_b1e5_b1e6_eps1_1e-5.toml`: the same, epsilon_1 = 1e-5 Ha, three geometries at once per scorer.
`run_replicate1.sh` (started 2026-11-27 01:30): replicate 1, both scorers, three geometries: six processes, each with its four settings in turn
(b 1e5/1e6 x epsilon_2 1e-3/1e-4 Ha). Replicates 2-3 and the ablations are not launched.

## Replicate 1 result and replicates 2-3 (2026-11-27)

Replicate 1 (started 01:30): the exact-PT sweep ended 08:14 (6 h 44 min); every setting sampled and rotated except the last residual-norm setting at 2.50 A (rotating at 10:06).
Error after rotation, one seed, mHa: b 1e5 -> 1e6 cuts it x2.3 at every geometry; epsilon_2 1e-4 against 1e-3 gains little (0.38 -> 0.35 at 1.10 A, exact PT, b 1e5) for twice the SDs;
at equal dimension exact PT beats the residual norm. Per-setting times 20-135 min (sampling).

Replicates 2 and 3, owner's go at 10:42: `run_replicates_2_3.sh` (the same four settings, both scorers; study max_concurrent raised to 6 so both replicates run at once): the exact-PT sweep started at 10:42, the
residual-norm sweep waits for replicate 1's residual-norm sweep to release its lock. `watch_rep23.py` logs to `monitor_log.md` every 30 min. The ablation arms are not launched.

## Flat-draw run (owner, 2026-11-27 13:00: "exchange one of the jobs for a run of uniform sampling of the determinants of a sector")

Third experiment of the study, `headline_exact_pt_flat_draws_b_1e5_1e6`: exact PT, `flat_sampling_within_each_state = true` (every determinant a state lists drawn with probability 1/n),
b 1e5/1e6, epsilon_2 = 1e-3 Ha, epsilon_1 = 1e-5 Ha. One run: replicate 1, N2 1.10 A (`run_flat_draws.sh`, `sweep_flat_draws.log`). The machine was saturated when it was asked for (load 19 on 15 cores, swap 25.7 of 26.6 GB,
12 main.py running), so nothing was killed: the script starts when the first of the replicates 2-3 processes has ended. The other geometries and replicates are not launched.

## Results table (2026-11-28)

Error = energy after the orbital rotation minus FCI (-109.1147363, -108.9922111, -108.8205234 Ha at 1.10, 1.50, 2.50 A), mean (min-max) over replicates 1-3. Times are wall clock on a saturated machine (load up to 19 on 15 cores, swap full), so they are inflated and noisy; they are for ranking, not benchmarking. Sampling = the variable-rounds loop, rotation = the 20-iteration orbital rotation.

| N2 | scorer | b | eps2 (Ha) | n | error after rotation (mHa) | SDs | sampling (min) | rotation (min) |
|---|---|---|---|---|---|---|---|---|
| 1.10 A | exact PT | 1e+05 | 1e-3 | 3 | 0.396 (0.376-0.420) | 105k | 28 | 7 |
| 1.10 A | exact PT | 1e+05 | 1e-4 | 3 | 0.366 (0.351-0.393) | 199k | 57 | 16 |
| 1.10 A | exact PT | 1e+06 | 1e-3 | 3 | 0.163 (0.157-0.169) | 186k | 28 | 12 |
| 1.10 A | exact PT | 1e+06 | 1e-4 | 3 | 0.133 (0.124-0.142) | 322k | 52 | 26 |
| 1.10 A | residual norm | 1e+05 | 1e-3 | 3 | 0.304 (0.276-0.339) | 184k | 39 | 19 |
| 1.10 A | residual norm | 1e+05 | 1e-4 | 3 | 0.281 (0.263-0.309) | 356k | 85 | 49 |
| 1.10 A | residual norm | 1e+06 | 1e-3 | 3 | 0.128 (0.122-0.136) | 272k | 28 | 28 |
| 1.10 A | residual norm | 1e+06 | 1e-4 | 3 | 0.101 (0.094-0.107) | 507k | 45 | 68 |
| 1.10 A | exact PT, flat draws | 1e+05 | 1e-3 | 1 | 0.034 (0.034-0.034) | 545k | 32 | 10 |
| 1.10 A | exact PT, flat draws | 1e+06 | 1e-3 | 1 | 0.034 (0.034-0.034) | 545k | 27 | 10 |
| 1.50 A | exact PT | 1e+05 | 1e-3 | 3 | 0.479 (0.431-0.504) | 206k | 69 | 17 |
| 1.50 A | exact PT | 1e+05 | 1e-4 | 3 | 0.461 (0.409-0.487) | 291k | 91 | 23 |
| 1.50 A | exact PT | 1e+06 | 1e-3 | 3 | 0.243 (0.228-0.257) | 301k | 57 | 23 |
| 1.50 A | exact PT | 1e+06 | 1e-4 | 3 | 0.212 (0.198-0.238) | 409k | 81 | 52 |
| 1.50 A | residual norm | 1e+05 | 1e-3 | 3 | 0.423 (0.408-0.445) | 314k | 79 | 38 |
| 1.50 A | residual norm | 1e+05 | 1e-4 | 3 | 0.389 (0.353-0.425) | 452k | 114 | 81 |
| 1.50 A | residual norm | 1e+06 | 1e-3 | 3 | 0.191 (0.182-0.201) | 409k | 62 | 66 |
| 1.50 A | residual norm | 1e+06 | 1e-4 | 3 | 0.159 (0.150-0.172) | 572k | 67 | 83 |
| 2.50 A | exact PT | 1e+05 | 1e-3 | 3 | 1.665 (1.522-1.773) | 248k | 129 | 18 |
| 2.50 A | exact PT | 1e+05 | 1e-4 | 3 | 1.651 (1.564-1.754) | 328k | 90 | 28 |
| 2.50 A | exact PT | 1e+06 | 1e-3 | 3 | 0.588 (0.477-0.758) | 352k | 129 | 32 |
| 2.50 A | exact PT | 1e+06 | 1e-4 | 3 | 0.560 (0.471-0.707) | 452k | 83 | 81 |
| 2.50 A | residual norm | 1e+05 | 1e-3 | 3 | 1.281 (1.154-1.448) | 385k | 192 | 57 |
| 2.50 A | residual norm | 1e+05 | 1e-4 | 3 | 1.324 (1.072-1.678) | 512k | 125 | 79 |
| 2.50 A | residual norm | 1e+06 | 1e-3 | 3 | 0.415 (0.347-0.485) | 508k | 123 | 83 |
| 2.50 A | residual norm | 1e+06 | 1e-4 | 3 | 0.370 (0.262-0.475) | 665k | 126 | 95 |
