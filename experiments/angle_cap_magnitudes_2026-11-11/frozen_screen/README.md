# Frozen-run screen of EN-CSF angle-cap rules (2026-11-11)

Why the reruns in `../run_angle_cap_magnitudes.sh` use π/5, π/6 and π/3 (bug ledger O-36).

**What is frozen.** One recorded run per system: fully adaptive arm (D_res > 1e-6, ψ₀ angles, exact PT), R = 3, 1e7 shots,
replicate 2. Fe2S2 (10e,10o) is the end-to-end study's run. N2 (10e,10o) 1.50 and 2.50 Å are the no-seniority-cap follow-up runs
(`experiments/but_why_2026-10-29/followup_2026-10-30/n2_10o_no_seniority_cap.toml`). The run's admitted sectors, per-state shots and
round-to-round ψ₀ are kept, so the raw rebuilt angles are the run's own. Only the rule that turns raw angles into gate angles changes,
on the states rebuilt in rounds 2 and 3. Round 1's fixed-reference states stay as run (their cache holds no angles). This is not a
run: admission, allocation and ψ₀ would respond to the new states. Energies are before the orbital rotation, in a solve space of every
SD of each drawn configuration. The machinery is `experiments/but_why_2026-10-29/interpretation_2026-10-30/random_cap_screen.py`.

**Files.**
- `cap_rule_screen.py [owner_set | random_set]`: energies per rule and draw (`cap_rule_screen*.csv`) and angle statistics
  (`cap_rule_angles*.csv`). Without an argument it runs every rule. Subspace solves the earlier screens lacked are cached in `cache/`.
- `zero_cases_under_rules.py`: the 399 (round, candidate, configuration) cases with p < 1e-20 at π/4 in Fe2S2, and the probability
  each rule gives them (`zero_cases_under_rules.csv`).

**Fe2S2 (10e,10o), energy error (mHa), mean and range over draws.** The floor on all admitted sectors is 0.212 mHa.

| Rule | draws | 1e7 shots | 1e5 shots | zero configurations, of 9,850 (p < 1e-20) | near-zero configurations (p < 1e-4) |
|---|---|---|---|---|---|
| clip π/6 | 4 | 0.216 | 0.253 (0.249-0.256) | 53 | 356 |
| clip π/5 | 4 | 0.212 | 0.269 (0.243-0.313) | 49 | 413 |
| clip π/4 (as run) | 4 | 0.460 (0.458-0.461) | 0.499 (0.483-0.513) | 399 | 994 |
| clip π/3 | 4 | 0.214 (0.212-0.218) | 0.269 (0.254-0.287) | 24 | 1,827 |
| random cap per angle, U(0.6, 1.0) × π/4 | 10 | 0.215 (0.213-0.216) | 0.307 (0.265-0.366) | 0 | 373-417 |
| random cap per angle, U(0.6, 1.2) × π/4 | 10 | 0.222 (0.212-0.243) | 0.339 (0.284-0.396) | 0 | 496 |
| random cap per angle, U(π/6, π/3) | 10 | 0.220 (0.212-0.230) | 0.335 (0.295-0.372) | 0 | 654-753 |

The first screen (`cap_rule_screen.csv`, every rule) also has clip π/8 and 0.9 × π/4, no cap, a tanh soft cap (π/4) tanh(θ/(π/4)) and
a per-state rescale. All of them are worse than the fixed clips at 1e5, and no cap is worse at 1e7 too.

**Why random caps lose at 1e5.** π/4's zeros come back weaker under them. The median probability of the 399 cases is 0.006 for
U(π/6, π/3) and 0.011-0.015 for U(0.6, 1.0) × π/4, against 0.047 at π/6. Two cancelling routes differ by a product of cot θ_k over the
gates where they differ. With every gate at one angle other than π/4 that product is far from 1; with caps scattered around π/4 it is
often close to 1. The fixed clips keep 33 exact zeros (routes with the same numbers of no-move and move gates, equal at any shared
angle), which cost nothing measurable here.

**N2 (10e,10o), 1e7 shots, energy error (mHa), mean over draws.**

| Rule | 1.50 Å | 2.50 Å |
|---|---|---|
| clip π/6 | 0.143 | 0.262 |
| clip π/5 | 0.154 | 0.272 |
| clip π/4 (as run) | 0.140 | 0.412 |
| clip π/3 | 0.160 | 0.267 |
| random U(π/6, π/3) | 0.153 | 0.295 |

One replicate, four draws per fixed rule; differences below about 0.03 mHa are within the draws.
