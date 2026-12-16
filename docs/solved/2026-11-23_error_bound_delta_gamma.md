# A bound on the error at probability 1 − γ, and what it prescribes for ε2 and b (2026-11-23)

Status: computed 2026-11-23 under the plan `docs/solved/plan_2026-11-23_error_bound_delta_gamma.md`, declared before any number. One
amendment, made after the first 11 timing runs, is marked there (section 5a) and below. Uncommitted. Handoff:
`docs/handoff_2026-11-23_error_bound_with_probability_and_figure_update.md`, part A. No sampling run; classical recomputation of all
12,096 grid runs at 10o (about 50 CPU-min, 25 min on two processes: 0.16 s per N2 run, 0.5 s per [2Fe-2S] run) and the 89
highest-scored N2 (10e,14o) runs (about 20 s each).

Terms: a **configuration** C is a spatial occupation (spin completion makes it the unit that enters the bag). **e_C** is its
second-order cost: |c|²(H_DD − E) summed over its determinants. **π_C** is the probability that no draw of the run lands in C, from the
run's own states and shots. **E_adm** is the error from the sectors never admitted. **E_samp** is the error from the configurations of
admitted sectors never drawn. **Arm A** is exact (FCI). **Arm B** is what a run knows without FCI (its own ψ0). The **union bound** and
**Bernstein's bound** both bound the (1 − γ) quantile of E_samp.

## 0. Verdicts

| verdict | why | test (what would refute it) | result |
|---|---|---|---|
| **The bound holds (T2).** P(error after rotation > E_adm + Q_{1−γ}) ≤ γ. | The per-round draw law is exact: the rebuilt states reproduce every recorded draw (12,096 of 12,096 runs). The rotation never raised the energy (12,096 of 12,096). | The fraction of runs above the bound must not exceed γ. | **Holds for arm A**, both bounds: at most 1.5 % of runs above, at γ = 0.35 and 0.1, over all 12,096 runs. **Holds for arm B with Bernstein** (at most 4.4 %). **Arm B with the union bound fails at γ = 0.1** for the lowest-scored policy: N2 2.50 Å, 14.3 % (core), 12.7 % (all runs); [2Fe-2S], 13.9 % (all runs, mostly the middle floor at b = 1000). There EN-PT2 underestimates the undrawable configurations' cost (0.73× the exact). |
| **Admission is linear in ε2 on [2Fe-2S] (T1):** E_adm = c ε2 with c = 70 Ha⁻¹ (exact) or 62 Ha⁻¹ (the run's certificate). | The sectors left outside each hold D_res just below ε2; their cost is D_res/Δ at second order. | The certificate/exact ratio must lie in [0.5, 2]. c must vary by at most 2× over the three ε2 levels. | **Passes.** Certificate/exact: 0.88–0.89 ([2Fe-2S]), 1.02–1.05 (N2). c at ε2 = 1e-8, 1e-7, 1e-6: 64, 61, 88 Ha⁻¹ (largest/smallest 1.45). On N2, E_adm ≤ 1.2e-6 Ha (c ≤ 1.2 Ha⁻¹): admission is no lever there. It is not linear at 1.10 Å (E_adm ∝ ε2^1.77); at 1.50 Å it is measurable at 1e-6 only. |
| **Second order holds (T2a).** | EN-PT2 / projection costs at second order. | The realized Σ e_C over missed configurations, over the exact E_samp, must have a geometric mean in [0.5, 2]. | **Passes:** 0.97–1.22 (N2), 1.08 and 1.41 ([2Fe-2S], highest and lowest). Against err_after − E_adm: 1.01–1.71 (N2), 1.24 and 2.10 ([2Fe-2S]); the excess is what the rotation removes. |
| **The union bound is tight to 1.5–3.1× except on [2Fe-2S] with the highest-scored policy (46×) (T3).** Bernstein is looser everywhere. | On [2Fe-2S] highest-scored the run's loop reacts to misses: a state that still misses a costly configuration keeps its score and its shots, and the run does not stop while large lowerings remain. So π_C computed from the realized shots overstates the misses of costly configurations: 236 predicted misses of configurations ≥ 1e-5 Ha, 0 observed. | If the draw law were wrong, misses within one round, given that round's states and shots, would be miscalibrated too. | **The law is right; the cause is the dependence between rounds.** Within single rounds, configurations ≥ 1e-5 Ha: 807 misses observed, 762 expected (1.06). Cheap ones: 1.05. |
| **Arm B prescribes what arm A does (T4).** | Its certificate and costs are within 0.7–1.2× of the exact ones (above). | The same (ε2, b) in ≥ 75 % of the 32 cells, and every prescribed setting meets δ in ≥ 1 − γ of its seeds. | **Passes:** 31 of 32 cells (union), 32 of 32 (Bernstein). All 52 prescribed settings met δ in 7 of 7 seeds. Conservative: one grid decade of b too many on N2 and [2Fe-2S] with the highest-scored policy at 1.6 mHa; at 0.16 mHa on [2Fe-2S], about 2e5 prescribed where b = 100 already met δ. |
| **The lowest-scored policy at the high floor cannot reach 0.16 mHa at any b.** | Admitted states whose score stays below the floor never get a shot, so their configurations can never be drawn. | Most of the undrawable cost must lie in admitted states with zero shots. | **Holds.** At b = 1000: 44–60 admitted states never funded, holding a median 80–100 % of the undrawable cost (minimum 64 %). That cost is 1.5–2.2e-4 Ha (N2) and 6.4e-4 Ha ([2Fe-2S]), largest seed. |
| **Out of sample at N2 (10e,14o), the bound predicts the misses but prescribes 2–7× too much b (T5).** | The 14o runs leave configurations of the same kind undrawn; the bound covers them (0 of 68 highest-scored runs above it) at 2.4× the error. | Declared: at 2.50 Å b* > 1e4 in ≥ 5 of 6 seeds (the runs missed 1.6 mHa), and at 1.10 and 1.50 Å b* ≤ 1e4 in ≥ 5 of 6 (the runs met it). | **(a) passes, (b) fails: "too loose to prescribe"**: 2.50 Å b* = 3e5–3e6 in 6 of 6; 1.10 Å b* = 2.2e4–3.7e4 and 1.50 Å 4.6e4–6.7e4 where b = 1e4 met δ in 6 of 6 (union, arm B; arm A and Bernstein alike). Section 4. |

## 1. The function

For system s, a shot policy (exact PT, ε1 = 1e-6 Ha; lowest-scored at the high floor), a wanted error δ and a failure probability γ:

    δ_adm(ε2) = c_s ε2^{p_s}                        the admission term (Ha)
    δ_samp    = δ − δ_adm(ε2)                       what sampling may cost
    b_min(ε2) = the smallest b with Q_{1−γ}(b) ≤ δ_samp
                (Q: the union bound on the (1 − γ) quantile of E_samp, from the run's own states and shots)
    (ε2*, b*) = the largest ε2 with δ_adm < δ and a b_min, and that b_min
    infeasible when the configurations no state can draw cost more than δ_samp: Σ_{π_C = 1} e_C > δ_samp

**Closed form of the union bound.** K is the set of configurations that must be drawn: all of them except a tail of cost ≤ δ_samp,
the hardest to draw left in the tail first. M = |K|. κ_C = −ln π_C / b is the exposure of C per unit b. Then

    b_min ≤ ln(M/γ) / min_{C∈K} κ_C

| system | c (1/Ha), exact | c (1/Ha), certificate | p | undrawable cost at the largest b (Ha): highest / lowest-scored |
|---|---|---|---|---|
| N2 1.10 Å | E_adm = 4.9e4 ε2^1.77 | 8.3e4 ε2^1.81 | 1.77 / 1.81 | 0 / 2.2e-4 |
| N2 1.50 Å | ≤ 0.23 (only ε2 = 1e-6 measurable) | ≤ 0.24 | 1 | 9e-8 / 2.1e-4 |
| N2 2.50 Å | 0.26 (0.21–0.31) | 0.26 | 1 | 0 / 2.1e-4 |
| [2Fe-2S] | 70 (61–88) | 62 (55–72) | 1 | 0 / 6.4e-4 |

## 2. Prescriptions (arm B, union bound; ε1 = 1e-6 Ha, exact PT)

Each cell gives the grid (ε2, b) the function returns. b* is the continuous value scaled from the runs at that b (worst of 7 seeds).
"Met" is the smallest grid b at which 7 of 7 grid runs at ε2 = 1e-6 met δ (in sample). Every prescribed setting met δ in 7 of 7 seeds.

| system, policy | δ = 1.6 mHa, γ = 0.35 | δ = 1.6 mHa, γ = 0.1 | met (1.6 mHa) | δ = 0.16 mHa, γ = 0.35 | δ = 0.16 mHa, γ = 0.1 | met (0.16 mHa) |
|---|---|---|---|---|---|---|
| N2 1.10 Å, highest | 1e-6, 1e4 (b* 2.5e3) | 1e-6, 1e4 (3.4e3) | 1e3 | above the grid: b* 1.8e5 | b* 2.3e5 | 1e5 |
| N2 1.10 Å, lowest | 1e-6, 100 (31) | 1e-6, 100 (43) | 100 | infeasible | infeasible | none |
| N2 1.50 Å, highest | 1e-6, 1e4 (5.1e3) | 1e-6, 1e4 (6.4e3) | 1e3 | b* 1.9e5 | b* 2.3e5 | 1e5 |
| N2 1.50 Å, lowest | 1e-6, 1e3 (140) | 1e-6, 1e3 (181) | 1e3 | infeasible | infeasible | none |
| N2 2.50 Å, highest | 1e-6, 1e3 (1.3e3)¹ | 1e-6, 1e4 (2.3e3) | 100 | b* 2.7e6 | b* 3.5e6 | none ≤ 1e5 |
| N2 2.50 Å, lowest | 1e-6, 100 (19) | 1e-6, 100 (25) | 100 | infeasible | infeasible | none |
| [2Fe-2S], highest | 1e-6, 1e3 (610) | 1e-6, 1e3 (752) | 100 | b* 2.1e5 (ε2 1e-6) | b* 2.8e5 | 100 |
| [2Fe-2S], lowest | 1e-6, 100 (20) | 1e-6, 100 (26) | 1 | infeasible | infeasible | none |

¹ Arm A gives 1e4 here: the one cell where the arms disagree.

At 1.6 mHa the largest ε2 (1e-6) is always allowed: the admission term is 1e-6 Ha (N2) to 6e-5 Ha ([2Fe-2S]). Bernstein's bound
prescribes 1e5 on N2 1.10/1.50 Å and [2Fe-2S] with the highest-scored policy; the tables are in the read-out
(`readout_prescriptions.csv`).

**Fixed-trajectory model (T4).** b* scaled from the runs at the smallest grid b, against the grid's own b_min:
- N2 1.10 Å, highest-scored: 5.1e3 from b = 100, against 1e4 on the grid and 2.5e3 scaled from b = 1e4.
- [2Fe-2S], highest-scored: 270–410 from b = 100, against 610–1000 from b = 1e3.

So the extrapolation holds to within 2–4×. Where the smallest-b runs leave configurations undrawable (most lowest-scored cells), it
cannot extrapolate at all (b* = ∞).

## 3. The tests in detail

**T2 (b) and T3, core set** (84 runs per row: 4 b × 3 ε2 × 7 seeds). Two numbers per cell: the fraction of runs above
P_γ = E_adm + Q_{1−γ}, and the geometric mean of P_γ / err_after. Arm B. Arm A, union, γ = 0.35: geometric means 1.4–3.7 (N2 and
[2Fe-2S] lowest-scored) and 48 ([2Fe-2S] highest-scored). Its fractions above are 0 except N2 1.10 Å lowest-scored, union, γ = 0.35
(0.036).

| system, policy | union (amended), γ = 0.35 | union, γ = 0.1 | union, declared cost order, γ = 0.35 | Bernstein, γ = 0.35 | Bernstein, γ = 0.1 |
|---|---|---|---|---|---|
| N2 1.10 Å, highest | 0, 2.3 | 0, 2.7 | 0, 5.7 | 0, 8.0 | 0, 15.5 |
| N2 1.10 Å, lowest | 0, 1.5 | 0, 1.8 | 0, 3.2 | 0, 4.8 | 0, 9.0 |
| N2 1.50 Å, highest | 0, 3.1 | 0, 3.9 | 0, 10.1 | 0, 7.6 | 0, 14.6 |
| N2 1.50 Å, lowest | 0, 1.6 | 0, 1.8 | 0, 7.2 | 0, 3.4 | 0, 5.7 |
| N2 2.50 Å, highest | 0, 1.7 | 0, 1.9 | 0, 5.0 | 0, 7.1 | 0, 12.5 |
| N2 2.50 Å, lowest | 0.143, 1.6 | **0.143**, 1.6 | 0, 4.5 | 0.036, 2.2 | 0.036, 3.0 |
| [2Fe-2S], highest | 0, 46 | 0, 67 | 0, 250 | 0, 143 | 0, 281 |
| [2Fe-2S], lowest | 0.048, 2.3 | 0.048, 2.6 | 0, 3.8 | 0, 4.1 | 0, 7.0 |

**Bold**: above γ, so refuted by the declared rule. Configurations whose exceedances are improbable under Binomial(7, γ): 3 (N2 2.50 Å
lowest-scored, union, γ = 0.1), none elsewhere. Seven seeds verify a miss rate only down to 1 − 0.05^{1/7} = 0.35 at 95 %. γ = 0.1 is
therefore checked against the bound's own prediction, not established.

**Amendment (plan 5a).** The declared union bound takes the costly set in cost order; one costly configuration with a large π_C ends it.
It is valid but 3–5× looser than the ratio order (the column above).

**Per-round calibration of the draw law** ([2Fe-2S], highest-scored, the 84 core runs; `per_round_calibration.py`). Expected and
observed misses of the configurations not yet in the bag, round by round:

| cost class | (configuration, round) pairs | expected misses | observed | observed / expected |
|---|---|---|---|---|
| e < 1e-6 Ha | 297,887 | 208,770 | 219,286 | 1.05 |
| 1e-6 ≤ e < 1e-5 Ha | 9,148 | 1,990 | 2,136 | 1.07 |
| e ≥ 1e-5 Ha | 3,618 | 762 | 807 | 1.06 |

Over whole runs, the same configurations: e ≥ 1e-5 Ha, 236 misses expected and 0 observed; 1e-6 to 1e-5 Ha, 486 expected and 43
observed. On N2 the whole-run counts are 0.75–1.03 of expected in every cost class.

## 4. T5, out of sample at N2 (10e,14o)

All 89 highest-scored 14o runs (every scorer and setting of `studies/n2_14o_window0-13_rounds_and_shots_decided_during_the_run.toml`):
- every run's states rebuilt and its draws reproduced;
- the rotation lowered the energy in 89 of 89;
- certificate/exact E_adm = 1.016 (geometric mean; E_adm from 1e-6 to 3.4e-5 Ha);
- arm A ran too: its two solves took about 10 s per run, so it fit the declared 2 minutes.

Over the 68 exact-PT runs no error lies above either bound at γ = 0.35 or 0.1, in either arm. The bound over the error, geometric mean:
2.4 (union, γ = 0.35), 2.7 (γ = 0.1), 2.4–3.8 (Bernstein).

The test runs: A2 (b = 1e4, ε1 = 1e-5, ε2 = 1e-6, 6 seeds per geometry), δ = 1.6 mHa, γ = 0.35, δ_adm each run's own certificate (0.03 mHa).
b* is the b the bound needs, scaled from the run at 1e4 (arm B):

| geometry | error after rotation (mHa), 6 seeds | met 1.6 mHa | union bound at b = 1e4 (mHa) | b*, union | b*, Bernstein |
|---|---|---|---|---|---|
| 1.10 Å | 0.86–1.15 | 6 of 6 | 1.9–2.4 | 2.2e4–3.7e4 | 4.3e4–6.6e4 |
| 1.50 Å | 0.95–1.26 | 6 of 6 | 2.9–3.4 | 4.6e4–6.7e4 | 4.6e4–1.3e5 |
| 2.50 Å | 2.62–3.83 | 0 of 6 | 6.2–8.2 | 4.6e5–3.3e6 | 3.3e5–8.1e5 |

(a) The 2.50 Å miss is predicted in 6 of 6 seeds, as a b above 1e4 (not as infeasible: no undrawable configuration costs more than δ
there). (b) At 1.10 and 1.50 Å the bound asks for 2–7× the b that met δ. By the declared rule T5 **fails: too loose to prescribe**.
The bound is right about which geometry needs more shots, and conservative by a factor 2–7 in b where the shots suffice.

## 5. Limits and what follows

- **The bound conditions on the run's trajectory.** For the adaptive policies this makes it conservative (section 3). A bound that uses
  only the shots a round knows in advance (a per-round, predictable form) would remove most of the [2Fe-2S] looseness. It is not built.
- **Seeds.** 7 seeds verify γ ≥ 0.35. More seeds are a written proposal only (no runs):
  - γ = 0.1 needs 29 seeds: about 6.5 CPU-h for exact PT and the highest-scored policy on 12 cells per system;
  - γ = 0.05 needs 59 seeds: about 15 CPU-h.
- **ε1 is not in the function.** The function holds ε1 = 1e-6 Ha. The √ε1 lines of the ε1 figures compare ε1 (Ha) with an error (Ha)
  through a square root, which has no unit meaning. Owner, 11-23: they stay, "just a heuristic".
- **The frame-basis bound covers the error after the rotation** (12,096 of 12,096 runs lowered). The rotation's share of the error is
  not modelled.

## 6. For the owner

- **Replace the √ε lines with the bound's lines?** Owner, 11-23: replace, draw both lines (after one figure both ways:
  `docs/solved/figures_2026-11-23_error_bound/epsilon_2_decision_both_ways_fe2s2.png`). Done in sqdlab: the ε2 figures of the five
  new-loop reports draw the admission term of each level (the geometric mean of its runs' own certificates) and the bound
  E_adm + Q_{0.65} of each point (the run's own estimate, union bound), from `csv/error_bound_runs.csv`
  (`error_bound_runs.report_bounds`). The figure line of the admission term is the measured term per level, not the fit c ε2^p of
  section 1: a figure's levels may mix admission scorers, and at 14o only two runs sit at ε2 = 1e-7.
- Which (ε2, b) to use at a δ, from section 2: the policy and the default are the owner's.

## 7. Reproduce

    PYTHONPATH=. .venv/bin/python -m sqdlab.error_bound_runs studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml --output <dir> --select all
    PYTHONPATH=. .venv/bin/python -m sqdlab.error_bound_runs studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml --output <dir> --select all
    PYTHONPATH=. .venv/bin/python -m sqdlab.error_bound_runs studies/n2_10o_rounds_and_shots_decided_during_the_run_grid.toml studies/fe2s2_10o_rounds_and_shots_decided_during_the_run_grid.toml --output <dir> --readout

This session's `<dir>` (scratchpad, not kept):
`/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/44723426-f1c1-4aa0-b0f0-8404ceead938/scratchpad/error_bound/grid`.
It holds `readout.md` and its CSVs, `readout_miss_calibration*.csv`, and the per-round test `../per_round_calibration.py`. Code:
`sqdlab/error_bound.py` (kernel), `sqdlab/error_bound_runs.py` (per run, read-out), `sqdlab/ucsf_states.py` (the states built at
admission, bug ledger O-41). Tests: `test_suite/test_sqdlab_error_bound.py` (11; the full suite 996 passed, 3 skipped, before the 11th).
