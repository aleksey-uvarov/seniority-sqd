# Plan: rules for b, ε1 and ε2, declared before the new N2 (10e,14o) seeds are read (2026-11-22)

Status: **declared 2026-11-22, before any run of replicates 2-6 at N2 (10e,14o) was read** (they were running:
`experiments/number_of_rounds_from_the_energy_lowering_per_round_2026-11-19/n2_14o_more_seeds_2026-11-22/`). Nothing in this page may change after
those seeds are read (owner's rule); a change made after would be marked as such and its verdict kept beside the declared one. Results go to
`docs/unsolved/2026-11-2x_final_verdicts_of_the_new_loop.md`, section "Rules". The owner picks the defaults from them; none is set in the code.

## 1. What the rules must settle

The owner (2026-11-22): "relate the epsilons with the intended accuracy we're targeting, and the B parameter with the dimension of our vectors …
make this explicit." For a target accuracy δ (Ha; 1.6 mHa is chemical accuracy) each rule gives a setting, and each rule is a prediction that
can fail:

| knob (unit) | the part of the error it controls | prediction (the rule) | the setting it gives |
|---|---|---|---|
| ε1 (Ha) | the lowering of E0 still to come when the run stops | L(ε1) ≈ κ_s · ε1 | ε1 = δ1 / κ_s |
| ε2 (Ha²) | the lowering the sectors never admitted would give | E_out ≈ S_out / Δ_s, and E_out(ε2) ≈ c_s · ε2 | ε2 = δ2 / c_s |
| b (shots) | the probability mass of a funded state not yet drawn | m_s(S) = Σ_i p_i (1 − p_i)^S | the S with m(S) = η, b = S / (rounds) |

δ1 and δ2 are the shares of δ left to the stop and to the admission (for example δ/10 each); the owner chooses them.

## 2. The three rules

**ε1, the energy-lowering threshold (Ha).** If the lowering per round decays with ratio r, the lowering still to come after the first round
below ε1 is at most ε1 · r / (1 − r); κ = r / (1 − r) has no unit.
- *Measured* (the prefix property: a run at a larger ε1 replays the rounds of the run at a smaller ε1 with the same seed and settings, 8,064 of
  8,064 grid pairs): L(ε1) = E0 at the stop of the run at ε1 − E0 at the stop of the same run at the smallest ε1 (1e-6 Ha), from
  `round_metrics` (E0 per round), before any rotation. It is a lower bound of the full remaining lowering (the run at 1e-6 also stops); at
  ε1 = 1e-4 and 1e-5 the truncation is about κ · 1e-6.
- *Fit (10o grid, in sample):* κ_s = the geometric mean of L / ε1 over the runs at ε1 = 1e-4 and 1e-5, per system, (a) at the setting the 14o
  runs use (highest-scored state gets b, b = 1e4, exact PT, ε2 = 1e-6 Ha²), 7 seeds × 2 levels; (b) over every configuration. The tolerance
  T_s = the 90th percentile of (L / ε1) / κ_s over the runs of (a). A run-time form, L ≈ ΔE_stop · r̂ / (1 − r̂) with r̂ the geometric mean of
  the last three ratios of successive lowerings, is reported beside it, not tested.
- *Test (N2 14o, out of sample):* replicates 2-6, arms B1 (ε1 = 1e-4) and A2 (1e-5) as prefixes of B2 (1e-6), 3 geometries × 5 seeds × 2
  levels = 30 values of L / (κ ε1), κ and T from N2 10o at the same geometry, setting (a). One-sided (an overprediction gives a smaller ε1 than
  needed, never a miss): **the rule fails if more than 6 of the 30 values exceed T** (10 % expected; P(more than 6 | 30, 0.1) = 0.026). The
  geometric mean of the ratio per geometry is reported.

**ε2, the sector admission threshold (Ha²).** A sector left outside with residual D_res (Ha²) would lower the energy by about D_res / Δ, Δ an
energy denominator (Ha). Every sector left outside has D_res < ε2.
- *Measured:* S_out = `summed_dres_left_outside` of the last round (Ha², `round_summary`); E_out(ε2) = the geometric mean over the seeds of
  the error before rotation at ε2 minus that at ε2 = 1e-8 Ha², paired by seed and every other setting, at each policy's largest b and
  ε1 = 1e-6 Ha (the runs least limited by shots and by the stop).
- *Fit (10o grid, in sample):* Δ_s = S_out / E_out and c_s = E_out / ε2 (1/Ha), per system, from ε2 = 1e-6 and 1e-7. Where E_out is not
  positive (the error does not fall with ε2: shots limit it, the N2 reading of D7), c_s is not identified and the rule says so.
- *Test (N2 14o):* replicates 2-6 all run at ε2 = 1e-6, so there is no second ε2 level out of sample. Consistency only: the predicted floor
  S_out / Δ_N2 cannot exceed the error before rotation of the same run; **the rule fails if it does in more than 1 of the 15 B2 runs**.
  Replicate 1's C1 and C2 (ε2 = 1e-7) were read before this page (D10), so they are reported, not used as a test.

**b, the shots per round to the state the policy names (shots).** The sampler draws a funded state's determinants by p_i = |c_i|² of the
state (`flat_sampling_within_each_state = false`). After S draws the expected unseen mass is m(S) = Σ_i p_i (1 − p_i)^S and the expected
number of distinct determinants drawn is k(S) = Σ_i [1 − (1 − p_i)^S]. For n equal p_i, m(S) ≈ exp(−S / n): S = n ln(1/η) leaves mass η,
so the dimension of the state sets the shots; a peaked state needs fewer for most of its mass and more for its tail.
- *Model of p_i:* the exact ground state (`cache/fci` of each report; 10o and 14o) restricted to the state's sector (its determinants: those
  whose singly occupied orbitals are the sector's open-shell orbitals) and normalized. The sampled states are EN-CSF approximations of it; the
  test says whether the model is good enough to set b.
- *Measured:* per state and run, its total shots S and determinants seen k (`ucsf_states_*.csv`: `shots_total`, `dets_seen`, `ndets`).
- *Fit (10o grid, in sample):* the geometric mean over funded states of k_measured / k(S) per system; and b(η) for η = 1e-1, 1e-2, 1e-3 from the
  model, set beside the D4 picks (highest-scored: b = 100 on N2, 1e5 on [2Fe-2S]; lowest-scored: 1 to 10).
- *Test (N2 14o, out of sample):* the funded states of the 15 B2 runs of replicates 2-6. **The rule fails at a geometry if the geometric mean
  over its funded states of k_measured / k(S) lies outside [0.5, 2]**, or if the 10o in-sample value at the same geometry lies outside it
  (then the model does not describe the sampled states and b cannot be read from it).

## 3. What is not claimed

- No rule ties ε1 to ε2 (the plan of 2026-11-19 says so too); the split of δ between them is the owner's.
- The ε2 rule has no clean out-of-sample test at 14 orbitals (one ε2 level among the new seeds); its fit rests on the 10o grid.
- The b rule is about coverage of each state, not about the error directly; whether coverage limits the error is read in the verdict page
  ("why a configuration misses chemical accuracy", cause 3).
