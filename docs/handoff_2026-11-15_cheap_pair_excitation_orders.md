# Handoff: cheap orders for a UCSF's pair excitations, and dropping the CSF-span screen

Written 2026-11-15 for a fresh session (the owner's choice). Git-ignored, like every `docs/handoff_*.md`. The paste-ready prompt
is §11; pasting it approves the worktree in §8.

## 0. Status (update in place)

| item | value |
|---|---|
| Start | main `ee3f0f52`. The main checkout holds another session's uncommitted `sqdlab/` and `studies/` edits; a worktree from HEAD does not see them, which is fine here. |
| Branch / worktree | created 2026-11-15 02:15: `cheap-pair-excitation-orders` / `../seniority-sqd-cheap-pair-excitation-orders` |
| Data | main folder `experiments/cheap_pair_excitation_orders_2026-11-15/` (DECLARED_DESIGN.md there, with the owner's §9 answers), symlinked into the worktree |
| Phase 1 (port, references) | done 02:50: knob ported into main's `compute_pair_selection`; every §4 rule implemented (`ucsf_pair_excitation_orders.py`); R0 bit-identical on 4 stored cells; R0-exact-fast = R0's order on N2 10o (512/512 ×3 geometries ×2 caps), Fe2S2 510/512 (two near-ties R0's own solver decides) |
| Phase 2 (offline orders) | 10o all rules; 14o screened R0-exact-fast / R3b / random ×5; 14o unscreened R0-exact-fast. R3b passes, diag gap / Fermi / random / R3b-ψ₀ fail. Not run: 14o diag / Fermi, unscreened R3b / random |
| Phase 3 (end to end) | 10o done (both caps); 14o π/4 1e5-1e7 done for R3b (screened, passes) and R0-exact-fast (unscreened, screen can go); 14o random null still running 08:30; 14o 1e8 and π/5 not run. Report: worktree `docs/unsolved/2026-11-15_cheap_pair_excitation_orders.md` (`403a30df`, branch, not pushed) |

## 1. Goal

Find a cheap way to order each UCSF's pair excitations that gives the same results as today's order, and run the pipeline without
the CSF-span screen. Today's order is bug ledger O-32: hours per 14o pool, infeasible at Fe2S2 (22e,16o) or without the screen.
Run the numerics: offline state comparisons first, then end to end.

## 2. The problem (exact definitions)

**The pool.** One CSF Φ_b per open-shell label b (the set of singly occupied orbitals in the CSF window). The labels are those
with |b| = s ≤ s_max that survive the CSF-span screen (14o only). Φ_b is the first genealogically coupled singlet on b, with the
(N−s)/2 pairs in the lowest orbitals not in b (`main.py:175`, `generate_CASCI_space(..., l_pair_ex=False,
l_single_spin_coupling=True)`). K = |pool| = Σ_s C(n, s).

**Today's order (R0, `select_ia_pairs_parallel.py`).**
- H_P = [⟨Φ_b|Ĥ|Φ_c⟩] (K × K), with lowest eigenpair (E₀, ψ_GS).
- For sector b and pair i→a (i a pair orbital of Φ_b, a empty), Φ_b^{ia} is Φ_b with that pair moved: same label, outside the
  pool, orthogonal to it.
- Δ_b(ia) = λ_min [[H_P, h], [hᵀ, ε]] − E₀, with h_c = ⟨Φ_c|Ĥ|Φ_b^{ia}⟩ and ε = ⟨Φ_b^{ia}|Ĥ|Φ_b^{ia}⟩.
- Pairs are sorted by Δ, largest lowering first, ties within `IMPROVE_TIE_HA` by pair index. All pairs are kept: `Ethrsh = 0`
  and every pair lies in the window.
- Equivalently, Δ solves λ − ε = Σ_m |⟨χ_m|h⟩|² / (λ − E_m) over every eigenpair of H_P.
- The UCSF is Π exp(θ_k G_k) Φ_b in that order. The angles are capped at π/4 on main.

**Notation:** n orbitals and N electrons in the window; p_s = (N−s)/2 pairs; e_s = n − s − p_s empty orbitals; P_s = p_s·e_s pair
moves; d_s = C(s, s/2) determinants per CSF; M = C(n−s, p_s) CSFs in a sector's pair space; c = single and double excitations per
determinant.

**Cost:**
- H_P: K²/2 elements of d·d′ Slater–Condon terms (Python).
- R0's loop: K·P̄ bordered problems, each with K new elements and a dense (K+1)² solve. That is O(K²·P̄·d̄²) + O(K³·P̄·iters), with
  O(K²) memory.
- UCSF assembly: today a dense `expm` per pair, O(P·M³) per sector. The seniority-0 sector dominates (14o: M = 2,002, P = 45,
  ~13 min).

## 3. What is known (verify before relying on it)

All of it is on branch `candidate-proposals` (worktree `../seniority-sqd-candidate-proposals`). Report:
`docs/unsolved/2026-10-26_ucsf_pair_order_rules_for_on_demand_sectors.md`, including its "Review 2026-11-13". Data and scripts:
main folder `experiments/ucsf_pair_order_rules_2026-10-26/`.

**Code on that branch (`df21872f`):**
- `--ucsf_pair_excitation_order` with the values `global_energy_lowering` (R0, default, bit-identical), `pair_pool_amplitude` (R1)
  and `sector_angle_magnitude` (R2);
- the rule enters the UCSF cache key only when it is not the default;
- `test_suite/test_ucsf_pair_excitation_order.py`.

**Scripts:** `offline_ucsf_comparison.py`, `identity_check/`, `posthoc_r3/r3_pair_orders*.py` (offline R3a/R3b),
`posthoc_angle_cap/ucsf_reassembly.py`, an end-to-end runner and `analysis/`.

**Results (that branch predates main's π/4 cap on every angle):**
- The determinant lists are the same under every order; only the amplitudes change.
- Under R1, R2 and R3a, UCSF overlaps with R0 drop to 0.03 (N2) and 8e-10 (Fe2S2). The cap lifts the minimum but not the count of
  labels below 0.99.
- End to end (333 runs), R1 and R2 change energies mostly at the size of seed noise. One systematic failure: R1 cut a heavy
  closed-shell determinant's probability from 0.054 to 3.5e-5 (N2 2.50 Å, 1e5: 9.66 vs 2.12 mHa).
- **R3b** (two-state lowering of Φ_b^{ia} against ψ_GS, i.e. the m = 0 term of the secular equation):
  - the same order as R0 in 99.6-100 % of CSFs, with UCSF overlap ≥ 0.9964 everywhere except one Fe2S2 near-tie (0.82);
  - 2-3 s per 10o pool and 117 s at 14o 2.50 Å, against 313-604 s and 6,600-9,440 s (6 workers);
  - offline only.
- The proposal policy never changed results.
- **Under flat draws (`--flat_sampling_within_each_state`, main) the order does not matter at all.**
  - Every UCSF lists its label's complete M_S = 0 determinant set (checked on all 13 headline caches).
  - D_res and exact PT without amplitude access never read amplitudes.

  So any end-to-end test of orders must use |c|² draws.
- A "bit-flip distance" between Φ_b^{ia} and Φ_b is always 4 spin orbitals for every pair, so it cannot rank pairs. The useful
  version is the orbital distance of the move from the Fermi level (below).

**The CSF-span screen** (`--csf_span_weight_threshold 1e-12`, 14o only; `csf_span_screen.py`):
- It keeps 1,432-1,753 of the 8,100 labels (window 0-13, 10 electrons, no seniority cap), with screened floors
  0.045 / 0.047 / 0.229 mHa (1.10 / 1.50 / 2.50 Å; seniority ≤ 8 data).
- Without it, K = 8,100. R0's cost grows ~(8,100 / 1,600)² ≈ 26× (elements) to ~130× (solves), i.e. days. Two things must go
  before the screen can (owner, 2026-11-15):
  1. the per-pair K-sized eigenproblems;
  2. H_P built with K²/2 Python `Helm_between_CSFs` calls: ~3.3e7 at K = 8,100, hours on one core.

  R3b still needs ψ_GS, so ψ_GS must come from sparse or matrix-free products: CᵀH_detC via PyCI, or the full-space sigma (4.0M
  determinants at 14o).
- **What still grows without the screen** (roughly linearly, measure it):
  - admission scoring of more candidates (PyCI, cheap);
  - exact PT on any extra admitted states;
  - **the per-round psi_0 angle rebuild**, which in the headline arm rebuilds every candidate connected to psi_0 each round
    (`utils_sample_reallocation_optimized.py:497-506`; donors "round candidates"). Today 165-260 s per 14o run, ~5× more
    candidates without the screen (estimate). `--en_csf_angle_donor_source round_admitted_candidates` rebuilds only admitted
    states, but it changes the angle donors, so it is the owner's call.
- The screen's own solve (27-268 s per geometry; ~23 GB estimated at 22e16o) disappears.
- 10o and Fe2S2 10o never used the screen.

## 4. Order rules to test (declare the final list in DECLARED_DESIGN.md before any run)

| rule | order (largest first unless stated; ties by pair index) | needs |
|---|---|---|
| R0 | today's bordered lowering | all CSFs, H_P, K-sized solves per pair |
| R0-exact-fast | the same Δ from the secular equation: one `eigh` of H_P, then for each pair h via the sparse determinant Hamiltonian (`h = Cᵀ H_det c_extra`, PyCI) and its root | all CSFs, one K³ eigendecomposition (8,100: about a minute, 0.5 GB). **Must reproduce R0's order bit for bit** where R0 exists (10o, screened 14o) before it serves as the reference without the screen. |
| R3b | two-state lowering against ψ_GS | ψ_GS (one sparse solve) and one product H_det(Cψ_GS) |
| diagonal-energy gap | ascending ⟨Φ_b^{ia}\|Ĥ\|Φ_b^{ia}⟩ − ⟨Φ_b\|Ĥ\|Φ_b⟩: the frame-consistent EN-type gap, R3b's denominator without its coupling | one CSF diagonal per pair |
| Fermi distance (HF frame only) | ascending (i_F − i) + (a − a_F) in orbital index, where i_F is the highest pair orbital and a_F the lowest empty orbital of Φ_b. Meaningful only when the FCIDUMP order is an energy order (N2 HF frame), so not Fe2S2 CASSCF or rotated frames. | nothing |

Dropped (owner, 2026-11-15): the orbital-energy gap ε_a − ε_i. Orbital energies exist only in the canonical HF frame: Fe2S2 uses
`--orbene_source diag_h1` (bare h_pp) in the CASSCF frame, and rotated frames have none.
| random | uniform random order per sector, 5 seeds | nothing (a null distribution for overlaps and energies) |
| (optional) R3b-ψ₀ | two-state lowering against the round's ψ₀ instead of ψ_GS | only on demand; needs a round-1 reference |

R1 and R2 (old branch) can be rerun under main's cap for context if cheap.

## 5. Measurements

**Offline**, per pool, against R0 (or R0-exact-fast without the screen):
- order agreement per CSF (identical-order fraction, Kendall τ);
- UCSF overlap |⟨U_rule|U_R0⟩|² (min, median, count below 0.99) and the total-variation distance of |U|²;
- for random, the distribution over seeds;
- wall time and peak memory (`top -o mem`).

Pools:
- N2 (10e,10o) at 1.10 / 1.50 / 2.50 Å, HF frame, no seniority cap;
- Fe2S2 (10e,10o) CASSCF frame;
- N2 (10e,14o) window 0-13 at the three geometries, **with and without the screen**.

Settings are main's current: π/4 cap (`--en_csf_angle_cap_magnitude` default; O-36's default is undecided) and the headline's
angle source.

**End to end, |c|² draws only:**
- the headline arm: spin-targeted, D_res > 1e-6 admission, psi_0-referenced EN-CSF angles, exact PT without amplitude access,
  R = 3 (and 5 if the owner wants);
- 3 replicates (the studies' seeds);
- 10o at 1e4-1e7; 14o at 1e5-1e7 (1e8 optional);
- 14o with and without the screen.
- Report: paired error ratios per condition, the k/3 replicates where a rule beats R0, the admitted-label Jaccard, ⟨S²⟩, warm-up
  and run time.

## 6. Decision rule (option (a) of §9 decision 4; the owner picks (a), (b), (c) or several)

A rule replaces R0 if:
- offline, overlaps are ≥ 0.99 in every label with median ≥ 0.999, or the misses are near-ties shown not to move energies;
- end to end, in every cell the median paired ratio over 3 replicates is in [0.95, 1.05], with no systematic sign (k/3 not 0/3 or
  3/3 everywhere), and the admitted-label Jaccard is ≥ 0.9.

Among passing rules, take the cheapest. The screen goes if the unscreened runs match or beat the screened ones at equal shots.

## 7. Phases

1. **Port and reference.**
   - Worktree from main.
   - Port the knob from `df21872f`, with conflicts in `main.py`; keep R0 bit-identical (rerun one recorded 10o headline cell).
   - Add the new rule values.
   - Build R0-exact-fast and verify it against R0's exported orders (10o three geometries, Fe2S2, screened 14o).
2. **Offline orders**, on all pools (§5).
3. **End to end** for the rules that pass offline, plus the random rule as a null, and the screen on/off at 14o.

## 8. Where and how

**New worktree from main:**

```sh
git worktree add -b cheap-pair-excitation-orders ../seniority-sqd-cheap-pair-excitation-orders ee3f0f52
cd ../seniority-sqd-cheap-pair-excitation-orders && ln -s ../seniority-sqd/.venv .venv
mkdir -p ../seniority-sqd/experiments/cheap_pair_excitation_orders_2026-11-15
ln -s ../../seniority-sqd/experiments/cheap_pair_excitation_orders_2026-11-15 experiments/
```

**Inputs:**
- reuse the headline studies' FCIDUMPs, seeds and settings (`studies/{n2_10o,n2_14o_window0-13,fe2s2_10o}_end_to_end.toml`);
- the existing R0 UCSF caches under main's convention live in the main folder's `experiments/*_end_to_end*/ucsf_cache`. Read
  them only; APFS-clone them (`cp -c`) before any writing run.

**Budget:**
- 10o: minutes.
- Screened 14o: the cheap-rule warm-ups take ~15 min each, dominated by the seniority-0 assembly.
- Unscreened 14o: warm-up unknown; measure one geometry first.
- 14o runs: 2-3 at once (3-5 GB each).

## 9. Decisions: ask the owner, and allow testing several options

Ask every decision below before any run, with AskUserQuestion, multi-select, at most 4 questions per call. **Choosing several
options for a decision means testing each one as its own arm.** Do not propose a default and do not rank the options; the owner
judges them. Then:
1. estimate the end-to-end grid's cost from stored timings (§8 and the run records);
2. if it does not fit one night (~8-10 h at 2-3 14o processes), show the owner which arms to trim before starting.

| # | decision | reasonable options (pick one or several) | what each implies |
|---|---|---|---|
| 1 | angle cap (O-36 undecided) | π/4 (main today) · π/5 · π/6 | π/4 has the exact-cancellation zeros (O-36). π/5 and π/6 remove the Fe2S2 floor (row 50). Smaller caps should make the order matter less. A new cap means new UCSF caches; at 14o, R0 with a new cap is a 2-2.6 h warm-up per geometry. |
| 2 | rounds | R = 3 · R = 5 · both | The headline figures draw both. R = 5 costs 5-10× R = 3 at 14o. |
| 3 | 14o shot budgets | 1e5-1e7 · 1e5-1e8 | 1e8 is where 2.50 Å reaches chemical accuracy. It costs ~2 h per R = 5 cell (memory). |
| 4 | decision rule | (a) §6 as written · (b) energy only: the median paired ratio over 3 replicates in [0.95, 1.05] with no systematic sign, ignoring state overlaps · (c) state only: offline overlaps ≥ 0.99 | (b) asks only whether results change; (c) asks whether the UCSFs are the same. |
| 5 | psi_0-referenced R3b (R3b-ψ₀) | out of scope · offline only, on the exported round states (`--export_subspace_ground_states`) · offline and end to end | It is the variant that needs no pool solve at all, so it fits on-demand building. |
| 6 | commits | none · commit on `cheap-pair-excitation-orders` (no push) | |
| 7 | per-round psi_0 rebuild without the screen | every candidate (headline donors) · admitted only (`round_admitted_candidates`) · both | Every candidate costs ~5× more per round without the screen. Admitted-only changes the angle donors. |
| 8 | CSF-span screen at 14o | without only · with and without | "With" pairs with the stored R0 records; "without" has no R0 end to end. |
| 9 | random-order null | 3 seeds · 5 seeds | per (pool, run) |

**Stored R0 end-to-end records**, pairable after one bit-identical rerun with the ported code: headline arm (psi_0 angles,
D_res > 1e-6, exact PT without amplitude access, 3 replicates):
- π/4 for N2 10o, N2 14o (screened) and Fe2S2 10o at R = 3 and 5 (check which budgets and seeds exist);
- π/5, π/6 and π/3 for N2 10o and Fe2S2 10o only (`studies/{n2,fe2s2}_10o_angle_cap_magnitudes.toml`, row 50).

Every other combination needs new R0 runs; at 14o that means hours of warm-up. Without the screen at 14o there is no R0 end to
end at all, so the rules are compared with each other and with the screened R0.

## 10. Rules (owner, from memory)

- Never use `uv run`; use `.venv/bin/python`.
- Spin targeting always on.
- Expensive analyses behind off-by-default flags.
- Long, descriptive knob names.
- Run data in the main folder.
- Never edit tracked code in the main checkout while a run is live.
- Laptop: 5-6 cheap processes or 2-3 at 14o; `caffeinate -is -w <pid>`; check `pmset -g batt` and tell the owner before long runs
  on battery.
- Per-condition values, not pooled ranges; units in every table header; ratios written as numerator / denominator.
- Short answers: the recommendation first.
- No commits, pushes or merges without asking.

## 11. Paste-ready prompt

```text
Read docs/handoff_2026-11-15_cheap_pair_excitation_orders.md (main folder) and what it cites, then AGENTS.md. First ask me every
§9 decision (AskUserQuestion, multi-select; several options = test each as an arm; no defaults, no ranking). Estimate the
resulting grid's cost from stored timings, and if it does not fit one night, show me what to trim. After my answers I am going to
sleep: work unattended and do not wait for me again. You may create the worktree it proposes (branch
cheap-pair-excitation-orders from main ee3f0f52, venv and data-directory symlinks).

1. Port --ucsf_pair_excitation_order from candidate-proposals df21872f, keeping the default bit-identical.
2. Implement the §4 rules, R0-exact-fast first, verified against R0.
3. Write DECLARED_DESIGN.md in the data directory.
4. Run Phase 2 (offline, all pools, including 14o without the CSF-span screen).
5. Do a full code review and fix its findings.
6. If the Phase 2 gates pass (R0-exact-fast reproduces R0; at least one cheap rule passes offline), launch Phase 3 end to end
   overnight without asking: the passing rules plus the random null, paired against the stored R0 headline records, and 14o
   with and without the screen. Use caffeinate, a memory guard, and at most 2-3 14o processes; check pmset -g batt first.
7. Stop only on a hard scientific blocker. Commit only if I chose that in §9.

In the morning, report what ran, what passed, and what is still running.
```
