# Plan: a bound on the error at probability 1 − γ, giving ε2 and b for a wanted error δ (2026-11-23)

Status: **declared 2026-11-23, before any number of this investigation was computed.** Only the run files' structure was read before it
(which files a grid run writes, the columns of round_history and round_summary, the keys of round_psi0 and final_state, which caches
exist). Nothing below may change after the numbers; a change made after is marked as such, with the declared rule's verdict kept beside it.
Handoff: `docs/handoff_2026-11-23_error_bound_with_probability_and_figure_update.md` (part A). Results:
`docs/solved/2026-11-23_error_bound_delta_gamma.md`. The owner chooses the policy, the defaults and the figure lines; this plan sets none.

## 1. Decisions (owner, 2026-11-23)

1. **Target.** Per system and shot policy, a function (δ, γ) → (largest ε2, smallest b) with P(error after rotation ≤ δ) ≥ 1 − γ.
2. **Form.** To second order the error is E_adm + E_samp: E_adm from the sectors never admitted (no randomness given the run's ψ0), E_samp
   from the determinants of admitted sectors never drawn (γ enters only here). Two bounds on the (1 − γ) quantile of E_samp, both reported:
   the union bound and Bernstein's. A costly determinant with zero draw probability in every round makes the target infeasible.
3. **Split of δ: measured admission.** δ_adm = the run's E_adm (its certificate); δ_samp = δ − δ_adm sets b; ε2 ≤ δ_adm / c, c = E_adm / ε2
   fitted per system.
4. **Inputs, two arms.** Arm A (exact, 10o): costs from the FCI vector, draw laws from the prepared states rebuilt from main.py's caches,
   E_adm by re-diagonalization. Arm B (what a run knows without FCI): costs by EN-PT2 against the run's own ψ0, E_adm by the certificate
   Σ D_res/Δ_S; draw laws as in arm A. Arm B also at 14o; arm A at 14o only if its cost fits (section 6).
5. **Seeds: the existing ones only** (7 per 10o configuration; 14o A2 and D3 6, B1 and B2 6/6/5). No sampling run.
6. **Policies: both** (highest-scored state gets b; lowest-scored funded state gets b), exact PT first, every b and ε2, the smallest ε1.

## 2. Definitions (fixed now)

A **run** is one grid configuration and seed. Its **final bag** B is the determinant list of its `final_state_*.npz` (after the last spin
completion), E_B its `energy_before_rotation`; the reported error is err_after = E_after − E_FCI (`factorial_runs.err_after`), and
err_before = E_B − E_FCI.

A **sector** is an open-shell pattern (the singly occupied orbitals, α XOR β) among the run's seniorities: it holds every determinant with that
pattern (main.py's states list their sector's whole determinant set; N2 and [2Fe-2S] at 10o have 512 sectors). **Admitted** sectors A: active in
at least one round of round_history; **excluded** X: every other sector of the run. Spin completion adds determinants of a drawn determinant's
spatial configuration, which lie in the same sector, so the unit of inclusion is the **configuration** C.

**Costs.** For a configuration C, e_C = Σ_{D∈C} e_D (Ha) with
- arm A: e_D = |c_D|² (H_DD − E_FCI), c_D the FCI amplitude: the second-order energy rise when D is left out (the projected FCI state off D
  rises by c_D² (H_DD − E)/(1 − c_D²); the re-optimized subspace rises by less). It is a second-order term, **not** the exact rise;
- arm B: the same form with the run's final ψ0 (coefficients_before_rotation, E_B): e_D = |c_D|² (H_DD − E_B) for D ∈ B, and for D ∉ B the
  EN-PT2 term σ_D² / (H_DD − E_B), σ = H ψ0 over the whole space (the first-order amplitude σ_D / (E_B − H_DD) in the same form). An intruder
  (H_DD < E_B outside B) takes |H_DD − E_B| and is counted.

**Admission, exact (arm A).** E_adm = E0(B) − E0(B ∪ X), both by one solver (PySCF matrix-free, a spin penalty for S = 0 as the runs' spin
targeting, tolerance 1e-10 Ha); E0(B) must reproduce E_B within the run's eigensolver tolerance (1e-8 Ha) or the run is listed and dropped.
The realized sampling part is then E_samp^exact = E0(B ∪ X) − E_FCI, and E_adm + E_samp^exact = err_before exactly.

**Admission, certificate (arm B).** E_adm^cert = Σ_{S∈X} D_res(S) / Δ_S with D_res(S) = Σ_{d∈S} σ_d² against the final ψ0 and Δ_S the
D_res-weighted harmonic mean of H_dd − E_B over S (so D_res/Δ_S is the EN-PT2 energy of S's determinants). Check, not a test: D_res recomputed
against the ψ0 a round scored against must equal the recorded `admission_support_residual_norm` (relative 1e-6); a mismatch stops the arm.

**Draw law.** Round r draws N_{r,j} shots from each funded state j (round_history `shots_round_total`) with probability p_j(d) = |φ_j(d)|²,
φ_j the state as the run built it (seed states from the UCSF cache entry, every other state from the rebuild cache under the fingerprint of its
admission round's bag and ψ0; bug ledger O-41 is fixed in sqdlab for this). A configuration is missed by the whole run with probability
π_C = Π_{r,j} (1 − P_{C,j})^{N_{r,j}}, P_{C,j} = Σ_{d∈C} p_j(d). Check: every configuration of B has π_C < 1 (no determinant enters without a
draw); a violation stops the arm. A run whose states cannot be rebuilt is listed, never replaced by another law.

**Quantile bounds on E_samp = Σ_C e_C 1[C missed]** over the configurations of admitted sectors, L = ln(1/γ):
- union: Q_U(γ) = min_t { Σ_{e_C ≤ t} e_C : Σ_{e_C > t} π_C ≤ γ } (P(E_samp > Q_U) ≤ P(some costlier configuration missed) ≤ γ; no
  independence needed). Closed form for a prescription: b ≥ ln(M/γ) / κ_min, M the costly configurations, κ_C = Σ_r (N_r/b) q_{C,r} the
  exposure per unit b (q_{C,r} = round r's per-shot probability of C), κ_min the smallest over the M;
- Bernstein: Q_B(γ) = μ + √(2 v L) + (2/3) e_max L, μ = Σ e_C π_C, v = Σ e_C² π_C (1 − π_C), e_max the largest e_C with 0 < π_C < 1. It needs
  the miss indicators to be negatively associated: they are, for disjoint configuration sets under multinomial draws, independent across
  states and rounds given the states and shots (Dubhashi and Ranjan 1998).
- Both are conditional on the run's trajectory (its states and shots, which earlier draws chose). Stated as a limitation; T2 measures it.
- Configurations with π_C = 1 are certainly missed: Σ_{π_C=1} e_C > δ_samp means **infeasible** (no b reaches δ).

**Prediction of a run's error at γ:** P_γ = E_adm + Q(γ) (arm A: exact E_adm; arm B: the certificate), against err_after.

**Scaling to another b.** Under both policies every N_{r,j} is proportional to b given the trajectory, so π_C(b') = π_C^(b'/b). b* = the
smallest b' with Q(b') ≤ δ_samp (bisection in log b'); the trajectory is held fixed, which T4 tests.

## 3. The function (prescription), per system, policy, δ and γ

Inputs: the exact-PT runs at ε1 = 1e-6 Ha (lowest-scored: the high floor, 1e-5 Ha).
1. c_s = the geometric mean over runs of E_adm / ε2 (arm A exact; arm B certificate), per system.
2. For each ε2 ∈ {1e-6, 1e-7, 1e-8} Ha²: δ_adm = c_s ε2; if δ_adm ≥ δ, that ε2 is too large. δ_samp = δ − δ_adm.
3. b_min(ε2) = the smallest grid b at which **every** seed's Q(γ) ≤ δ_samp (union and Bernstein separately); "infeasible" if a seed's
   π_C = 1 mass exceeds δ_samp at every b; "> grid" if no grid b suffices. Beside it the worst seed's b* from the runs at that b.
4. The function's value: the largest ε2 with a b_min, and that b_min; the table lists all three ε2 with b_min and the arithmetic mean of the
   shots used, so the trade-off is visible. Which pair to use is the owner's.

## 4. Tests (each: why · test · what refutes it). Verdict rules fixed now.

**T1, admission.** Why: δ_adm is read from the certificate; if it misestimates E_adm, ε2 is mis-set. Test: per run, E_adm^cert / E_adm^exact;
per system, c at each ε2 level. Runs with E_adm^exact < 1e-8 Ha (100× the solver precision) enter only as counts.
- Refuted if the geometric mean of cert/exact per system is outside [0.5, 2].
- c is "constant" if the largest / smallest of the three per-level geometric means is ≤ 2 (levels with ≥ 3 runs above 1e-8 Ha); otherwise a
  power law E_adm = c ε2^p is fitted (least squares in log-log) and reported.
- On N2, if E_adm^exact < 1e-8 Ha in most runs, c is reported as an upper bound.

**T2, sampling.** Why: the bound stands on second order and on the draw model. Test (a): per run, Σ_{missed C} e_C (arm A) against
E_samp^exact; also against err_after − E_adm^exact (the rotation's share). Refuted if the geometric mean ratio per system and policy is outside
[0.5, 2]. Test (b), calibration: per configuration (n = 7 seeds), k = the seeds with err_after ≤ P_γ, for union and Bernstein, γ = 0.35 and
0.1. Refuted per system × policy × bound × γ if the pooled fraction of runs above P_γ exceeds γ. Configurations whose exceedances are
improbable under Binomial(7, γ) at 5 % (γ = 0.35: ≥ 6 of 7; γ = 0.1: ≥ 3 of 7) are listed. Limit stated: with all n seeds inside δ the miss
rate is bounded only by 1 − 0.05^{1/n} at 95 % (0.35 for 7 seeds, 0.39 for 6).

**T3, tightness.** Why: a valid bound that is 100× loose prescribes 100× the shots. Test: the geometric mean of P_γ / err_after per system,
policy and γ, union against Bernstein. Reading: the smaller is tighter; "useful" if ≤ 10. No refutation (descriptive).

**T4, arm B against arm A (in sample).** Why: arm B is what a run can do without FCI. Test: the prescriptions of section 3 for δ = 1.6 and
0.16 mHa, γ = 0.35 and 0.1 (4 systems × 2 policies × 4 = 32 cells per bound). Pass if both arms give the same (ε2, b_min) in ≥ 75 % of
cells; and at each prescribed setting the grid runs meet δ in k/7 ≥ 1 − γ of the seeds (γ = 0.35: ≥ 5 of 7; γ = 0.1: 7 of 7), else the cell
fails. Also: does b* scaled from the run at one grid b predict the grid b_min (the fixed-trajectory model)? Reported per cell.

**T5, out of sample at 14o.** Why: the prescription must say in advance when a b is too small. Test: arm B on the N2 (10e,14o) runs at
b = 1e4 (A2, exact PT, highest-scored, ε2 = 1e-6 Ha², 6 seeds per geometry), δ = 1.6 mHa, γ = 0.35 (the Bernstein and the union bound
separately). Pass if (a) at 2.50 Å (measured 2.6-4.2 mHa) b* > 1e4 or infeasible in ≥ 5 of 6 seeds, and (b) at 1.10 and 1.50 Å b* ≤ 1e4 in
≥ 5 of 6 seeds each where the runs met δ (no false alarm). (a) without (b): "fails: too loose to prescribe".

## 5. Order of work

1. This page.
2. sqdlab: rebuild the states of runs built at admission (O-41) in `sqdlab/ucsf_states.py`; the kernel `sqdlab/error_bound.py` (no I/O:
   costs, miss probabilities, the two quantiles, the certificate, b*); the I/O `sqdlab/error_bound_runs.py` (per-run rows, a cache, the
   read-out). Toy tests: both bounds on a known law, the certificate on two sectors. The full suite.
3. Time ten runs of arm A. Then the core set: exact PT, ε1 = 1e-6, every b and ε2, highest-scored and lowest-scored at the high floor:
   2 × 4 × 3 × 7 × 4 systems = 672 runs. Extend to the other scorers, floors and ε1 only if all 12,096 runs fit about 3 CPU-h; otherwise say
   what was left out. At most 2 heavy processes; outputs in the session's scratchpad.
4. T1-T4 at 10o; the prescriptions; arm B at 14o and T5 (arm A at 14o only if a run costs ≤ 2 min).
5. Results page; one figure both ways (the √ε lines against the bound's lines) for the owner.

## 5a. Amendments after the first numbers (marked; the declared form is reported beside each)

- **2026-11-23, after timing 11 runs (5 N2 2.50 Å, 6 [2Fe-2S]): the union bound's costly set K.** The declared form takes K as a prefix in
  cost order. On [2Fe-2S] one costly configuration with π_C ≈ 0.1-0.3 ends K, and every cheaper configuration, however surely drawn, is
  counted: 3.6 mHa at b = 1e5 against a realized E_samp of 4e-7 Ha. Any K gives a valid union bound, so K is now filled in the order
  e_C / π_C (largest first) for the quantile, and for the shots factor the tail is filled with the configurations hardest to draw (smallest
  −ln π_C, the undrawable first) while they fit δ_samp. Infeasibility is then exactly the declared rule (the undrawable configurations
  alone cost more than δ_samp). The declared cost-order numbers are kept in the run table (`union_declared_cost_order_*`) and quoted in T3.
- **Scope extended (allowed by section 5, step 3):** every run of both grids (12,096), since arm A plus B costs about 0.15 s (N2) and 0.5 s
  ([2Fe-2S]) per run once a system's state builder is warm. The tests and prescriptions stay on the core set as declared; the other
  scorers, floors and ε1 are reported as extensions.

## 6. Limits declared now

- 7 seeds verify γ ≥ 0.35 at best (above). γ = 0.1 is checked against the bound's own prediction, not established. More seeds are a
  written proposal (29 seeds for γ = 0.1, about 6.5 CPU-h; 59 for 0.05, about 15 CPU-h), not run.
- The bound covers the error before rotation; it covers err_after only where E_after ≤ E_B, which is counted.
- The trajectory is held fixed (section 2); the b scaling extrapolates within one run's states.
