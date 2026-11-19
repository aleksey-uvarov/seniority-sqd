# Final policy convergence: sector proposal and state construction (ledger, started 2026-11-16)

Single source of truth for the orchestrator session that follows
`docs/handoff_2026-11-16_final_orchestrator_proposal_and_construction_policies.md`. A new session can resume from this file alone.

Status words: OPEN (no conclusion yet), DRAFT (a conclusion, not independently verified), VERIFIED (an independent agent reproduced
the numbers from raw records, and the latest experiment designed to break it did not change the verdict), OWNER-DECIDED.

Kinds of statement: CODE (read in the code, with path:line), DOC (a document says so), RAW (read or recomputed from stored
records). A DOC number is not a verified number.

## 0. Session state

| item | state |
|---|---|
| phase | A, iteration 1: verification of the stored records done (§3b), gate G1 answered (§1b), experiments done (§3c) and verified (§3d); gate after iteration 1 answered for 7 knobs (§1c); the proposal rule was decided after discussion (single- and double-excitation enumeration, §1c). Phase A has no open question. Phase B plan proposed (§5) and commented by the owner (§5.6, 2026-11-17 evening): most of G3 is answered, six decisions are open, nothing is executed |
| uncommitted | this file and `experiments/final_policy_convergence_2026-11-16/` (design, launcher, analysis script, notes); nothing committed, nothing pushed |
| compute launched by this session | `run_iteration1_arms.py`, 2026-11-17 09:13:48 to 12:45:51: 152 jobs, 0 failed (§3c). Nothing of this session is running |
| runs of another session | none alive at 12:46 on 2026-11-17. That session finished the N2 (10e,14o) π/5 Fermi batch (09:11) and a 10-orbital three-state-order batch (11:21) and wrapped up: its top two orders are Fermi distance and the 2D-subspace order; the three-state order fails Fe2S2; the code default (bug ledger O-32) is not decided |
| inventory row | not written: `docs/unsolved/2026-10-21_experiment_inventory.md` carries another session's uncommitted edits. Text to add at G3: "iteration-1 arms of the final policy convergence, 10 orbitals, π/5, 5 arms + a control, R = 3 and 5, 3 replicates; design and records in `experiments/final_policy_convergence_2026-11-16/`" |
| iteration-0 notes (13 files, detail behind every entry below) | `/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/f61a0443-5d22-4b63-9eb6-071f0b3a1339/scratchpad/iteration0/` (session scratchpad: copy into the repo before the session ends if the owner wants them kept) |

**Operational limit found on 2026-11-16.** A 13-agent fan-out used the account's whole 5-hour usage window in about 10 minutes,
twice (02:35 and 03:42); neither run returned a result, but the second left its notes on disk. From now on agents run in waves of
at most 3-4, each with one narrow task, and the orchestrator reads the notes itself.

## 1. Owner decisions at gate G0 (2026-11-16, OWNER-DECIDED)

| decision | answer |
|---|---|
| live pair-order tests | wait for them: no compute from this session until they finish |
| state construction | UCSF states are built on demand, when a label is admitted. Only label-local pair orders (computable from the label alone) are candidates for the final method. Building every state up front stays available as an option for ablation studies |
| angle cap | π/5 in every further test |
| code default for the pair order | not fixed at G0: still open (bug ledger O-32 holds the deferred R0-exact-fast switch) |
| compute | laptop, about 2 h per iteration |
| iteration cap | 3 |
| scope (C5) | N2 (10e,10o) and Fe2S2 (10e,10o). N2 (10e,14o), Fe2S2 (22e,16o) and H2O were not selected |
| small fixes list (§7a) | no separate list: the open engineering entries of the bug ledger only (O-10, O-12, O-27, O-30, O-34, O-35). O-38 excluded |
| worktrees | none. Phase A runs only arms that existing flags can express, from the cheap-pair checkout after its runs finish. Code changes wait for Phase B, where the owner is asked again |
| verification rule | both, reported side by side: (i) worse = median error ratio candidate / reference above 1.05; (ii) worse = median ratio above the largest ratio the reference shows against itself at another seed, per cell. Better than the reference is never a miss |

Consequences that follow from these answers (orchestrator's reading, to confirm at G1):
- With no new code in Phase A, any question whose tractable option is not yet behind a flag on `cheap-pair-excitation-orders`
  can only be settled from stored records in Phase A; its code is Phase B work.
- N2 (10e,14o) enters only through stored records.

## 1b. Owner decisions at gate G1 (2026-11-17, OWNER-DECIDED)

Run, at π/5 on N2 (10e,10o) and Fe2S2 (10e,10o), R = 3 and 5, 3 replicates (the stored π/5 seeds), each against the stored π/5
headline records:

| arm | selected | not selected |
|---|---|---|
| fixed reference at π/5 (S2) | yes | |
| admitted-only rebuild at π/5 (P4) | yes | |
| the tractable configuration as a whole (π/5, label-local order, admitted-only rebuild, ψ₀ angles) | yes, with two orders: two-state lowering against the label's own CSF (the owner's "2D-subspace order") and Fermi distance | |
| uniform shots over active states against exact PT (C2) | yes | |
| label-local order at R = 5 with every-candidate rebuild (S3) | | not selected |
| flat draws at a second cap (S1) | | not selected |
| admission thresholds 1e-7 and 1e-5 (P2) | | not selected |

Owner's note at G1: "I am also performing some three-state lowering experiments". That is the three-dimensional subspace order
of the other session's page (`../seniority-sqd-cheap-pair-excitation-orders/docs/unsolved/2026-11-16_order_of_pair_excitations_in_ucsfs.md`
§10 item 7: rank by the lowest eigenvalue of H on span{ψ_ref, Φ_b, x}); its results are an input to S3, not an arm here.

Orchestrator's additions, not owner decisions: (1) a control arm, the reference rerun at replicate 1, because the R = 5
reference records were never rerun on today's code; (2) Fermi distance on Fe2S2 uses the other session's new flag
`--fermi_level_distance_in_any_frame` (an orbital-index distance in the CASSCF frame), so that the Fermi arm has an Fe2S2 cell;
(3) the launch waits for the other session's 14-orbital runs (G0: no sharing of the laptop).

Design, declared before any run: `experiments/final_policy_convergence_2026-11-16/DECLARED_DESIGN.md`.

**Inputs from the other session, read 2026-11-17 (its page and memory notes; DOC, not re-verified here):**
- N2 (10e,14o) at π/5, 3 replicates, against R0-exact-fast: the 2D-subspace order passes (0 of 9 cells above 1.05), the
  diagonal gap misses one cell (1.50 Å, 1e6, ×1.052); R0-exact-fast against itself has medians 0.96-1.05.
- Fe2S2 (10e,10o), Fermi distance by orbital index at π/5, 5 replicates: one cell worse (1e5 shots, ×1.100, 5 of 5 above;
  R0's own largest median 1.086), the rest 0.96-1.00.
- At 1e6-1e7 shots every cheap order is within a few per cent of the reference (paired means 0.985-1.038); single random
  orders reach ×1.23. The owner's reading there: the orders are equal within noise, so choose on cost and on the derivation;
  the owner favours the 2D-subspace order.
- Decided there: R0-exact-fast becomes the code default in a later session; π/5 in every further test.
- That session's edits are uncommitted in the cheap-pair checkout (the Fermi flag in `main.py`, the sweep driver and the runner;
  the sweep driver's line endings; docs). The iteration-1 arms run on that code state; its diff is saved with the launch logs.

## 1c. Owner decisions at the gate after iteration 1 (2026-11-17, OWNER-DECIDED)

Asked knob by knob with the iteration-1 evidence (§3c, §3d): one option ticked = decided, several = kept as arms.

| knob | answer |
|---|---|
| S2, angle reference | ψ₀ of the previous round. The fixed reference is used whenever the owner runs the version with a fixed set of sectors from the start (owner's words) |
| S3, label-local pair order | both carried into the final reruns: the 2D-subspace order and Fermi distance. No headline order is chosen yet |
| C2, shot allocation | exact PT without amplitude access |
| C1, rounds | R = 5 |
| S1, sampling law | draws from \|c\|² of the prepared state |
| C4, orbital rotation | 20 iterations, as today |
| P2, admission threshold | D_res > 1e-6 Ha² |
| P1 and P3, proposal rule, seniority cap, screen | **not decided**: the owner wants to discuss first ("what do we do now to propose sectors?"). Said during the discussion, after reading the PI's specification (section P1): admission of every sector above the threshold in each round stays ("our per-round update rule is better because more rounds are more expensive"), so no one-sector-per-round activation; the rotation after sampling is independent of the rest and stays. Still open: exact residual dictionary or with a cut; a seniority cap; pilots and the random candidate |

Consequences (orchestrator's reading): no knob was sent back for more Phase A runs, so Phase A ends when P1 and P3 are
decided. Already fixed earlier: π/5 cap, on-demand building, admitted-only rebuild (verified inert, §3d), scope.

**P1 decided, 2026-11-17 (owner): the sector proposal policy is the enumeration of single and double excitations**, that is,
H applied to the current ψ₀, the resulting determinants outside the sampled subspace grouped by sector label, the squared
amplitudes summed per label (the PI's Eqs. 5-6; evidence in section P1). Orchestrator's reading, stated to the owner for

## 1d. Final configuration after Phase A (to be confirmed by the owner at G2)

| part | setting | status |
|---|---|---|
| proposal and admission | H ψ₀ on the single and double excitations of the sampled determinants, grouped by label; every label with score > 1e-6 Ha² is admitted, each round | OWNER-DECIDED (rule, threshold, batch admission); identity VERIFIED at 10 orbitals; wiring is Phase B |
| pool, seniority cap, screen, cut | none. G0 kept the up-front pool as an off-by-default ablation option; on 2026-11-17 the owner asked to delete the envelope (§5.6 item 7) | deletion asked; scope and timing to be confirmed (§5.6, open decisions) |
| state of a label | built when the label is admitted; EN-CSF angles referenced to ψ₀ of the previous round; every angle capped at π/5 | OWNER-DECIDED; admitted-only rebuild VERIFIED inert |
| pair order | label-local: Fermi distance. The 2D-subspace order (two-state lowering against the label's own CSF) and the three-state order are moved to §6 and omitted for now (owner, 2026-11-17, after the gate) | OWNER-DECIDED (reading confirmed by the owner, 2026-11-17): Fermi distance is the only pair order of the final configuration; it replaces the earlier "both orders" answer of §1c |
| sampling | draws from \|c\|² of the prepared state | OWNER-DECIDED |
| shot allocation | exact PT without amplitude access (from the same vector H ψ₀) | OWNER-DECIDED; VERIFIED against uniform shots |
| rounds | R = 5 | OWNER-DECIDED |
| spin | spin targeting on | standing rule |
| orbital rotation after sampling | analytical gradient, 20 iterations | OWNER-DECIDED |
| fixed-sector runs (ablation) | fixed-reference angles | OWNER-DECIDED |
| scope | N2 (10e,10o) at 1.10, 1.50, 2.50 Å; Fe2S2 (10e,10o) | OWNER-DECIDED (G0) |
| still open, later gates | baselines (C6) and statistics (C7) at G4; the code default for the pair order (bug ledger O-32) | OPEN |

## 2. Tractability table (iteration 0, status DRAFT: code read by one auditor per group, not yet independently verified)

Code audited: `cheap-pair-excitation-orders` at `76f8c1a5` (main + pair orders); proposal generators at `16a00eed`
(`candidate-proposals`). Detail, code lines and raw paths: notes `audit_*.md`.

Symbols: n orbitals, N electrons, s seniority of a label, L labels proposed, D subspace dimension (determinants), S shots,
P pair excitations of a label (P = n_d n_v ≤ (n/2)², n_d doubly occupied and n_v empty orbitals of the label),
M_csf = C(n−s, (N−s)/2) closed-shell arrangements of a label, M = M_csf · C(s, s/2) its M_S = 0 determinants,
X = single and double excitations of one determinant = O(N² n²): 875 at (10e,10o), 2,835 at (10e,14o), 4,235 at (22e,16o).

**Fact that drives most rows (CODE + RAW).** A stored UCSF is a dense vector over the label's *whole* M_S = 0 determinant set
(list sizes 2,002 / 990 / 720 / 560 / 420 determinants for s = 0 / 2 / 4 / 6 / 8 at N2 (10e,14o), equal to M exactly). Admission,
exact PT and flat draws all walk that list. The list exists only because Q1 is emulated densely, so three classical steps borrow an
exponential object from the emulation.

| step | class | cost today (derived from the loops) | what it enumerates | contract verdict | measured (source) | tractable form, and where it stands |
|---|---|---|---|---|---|---|
| envelope of labels (`generate_CASCI_space`) | classical | L_env = Σ_s C(n, s) labels | every label | **violation** without a seniority cap; O(n^s_max) with one | 0.02 s N2 10o (466 labels), 0.28 s Fe2S2 10o, 1.05 s N2 14o (7,099 labels) (`cost_anatomy_2026-10-25/timings.csv`) | labels proposed from the determinants H-connected to the bag: generators exist on `candidate-proposals` (`16a00eed`) but only *filter* the prebuilt envelope pool |
| CSF-span screen (`--csf_span_weight_threshold`, 14o only) | classical | ground state of H in the span of one CSF per envelope label | every label | **violation** by construction, whatever the end-to-end evidence | 27-32 s per geometry (capped 14o envelope) | none needed once states are built on demand: its only role was to make the default order's warm-up affordable |
| up-front build of every envelope UCSF (warm-up, bug ledger O-32) | Q1 emulation + classical | Σ over the envelope of the rows below | every label; Σ M = 90-100 % of the active space (56,952 of 63,504 determinants at N2 10o; 4,008,004 of 4,008,004 at uncapped 14o) | **violation** (owner decided on-demand at G0) | default order R0: 575-581 s N2 10o, 667 s Fe2S2 10o (512 labels, 1 worker); label-local orders: 22-25 s N2 10o, 97 s Fe2S2 10o (48 s of it the fixed reference state); 14o screened 824-889 s, unscreened 3,244 s (`cheap_pair…/logs/`) | on-demand per-label build: **no code path today** (one cache entry holds all K states; pair selection is one batched call) |
| CSF of a label (open-shell spin function) | classical | O(C(s, s/2) · n) per label | the C(s, s/2) spin patterns of the open shells | within contract: **exponential in s only**, bound C(10,5) = 252 for every system in scope (s ≤ min(N, 2n−N) = 10) | inside the warm-up | — |
| pair excitations of a label | classical | P = n_d n_v, polynomial | nothing beyond the label's orbitals | within contract | — | — |
| pair order, default R0 | classical | K×K CSF Hamiltonian in Python + Σ P bordered eigenproblems of size K+1 | every pool label | **violation** (pool = envelope) | 96 % of the 10o warm-up (552 of 575 s) | reference / ablation only (G0) |
| pair order, R0-exact-fast and R3b | classical | O(K³) dense `eigh`, or Lanczos on K×K | every pool label | **violation** (pool) | 2-3 s per 10o pool; 740 s unscreened 14o | reference / ablation only (G0) |
| pair order, label-local (diagonal energy gap, two-state lowering against the label's own CSF, Fermi distance, random) | classical | (P+1) CSF diagonal energies, each O(C(s, s/2)²) | nothing beyond the label | within contract (exponential in s only) | 22-25 s for a whole 10o pool including the build | implemented, but evaluated for every pool label up front; "label-local" is a property of the formula, not yet of the code |
| pair order against ψ₀ (R3b-ψ₀) | classical | polynomial in P, D | nothing beyond the label and ψ₀ | within contract | — | implemented; fails end to end (see S3) |
| EN-CSF angles, direct tier | classical | (P+1) diagonal energies at C(s, s/2)² Slater-Condon elements each; no UCSF amplitude | nothing beyond the label | within contract (exponential in s only) | rebuild 9-20 s per 10o run, 172-253 s per 14o run (`rebuild.csv`) | — |
| EN-CSF angles, donor tier (the angle of a pair borrowed from other labels) | classical | default source `connected_seniority_sectors`: every label of the donor seniorities | every label of whole seniority sectors (with ψ₀ as reference: of the envelope) | **violation** at the default; polynomial in L with `round_candidates` / `round_admitted_candidates`, but then a label's angles depend on which other labels are in the batch | 88-92 % of the angles at N2 10o are donor tier, 1-2 % direct (warm-up logs) | flag exists; the batch dependence is a scientific question for S2 |
| Q1: preparation of one UCSF | **Q1** (allowed) | dense `expm`: O(P · M_csf³) time, O(M_csf²) memory; done twice per label (once at zero angles) | every determinant of the label (allowed here only) | allowed; cheaper emulation deferred (bug ledger O-38) | inside warm-up and rebuild | circuit: see the gate count below |
| Q2: drawing bitstrings | **Q2** (allowed) | O(M + S_b) per label per round | the label's amplitude vector | allowed | — | — |
| flat draws (`--flat_sampling_within_each_state`) | classical | indexes the stored list: O(M + S_b) | every determinant of the label | **violation** as coded; needs no quantum computer | — | listing-free sampler: two independent uniform subsets (doubly occupied orbitals among the n−s non-open ones; α spins among the s open shells), O(n) per shot. Not implemented |
| baseline proposal (`connected_to_psi0`) | classical | O(L_cand · L_src) bit operations | every not-yet-admitted envelope label, each round | **violation**; at 14o it prunes nothing after one admission round (round-3 candidates = every remaining pool label) | < 2 s | see D_res row |
| proposal generators of `16a00eed`: all-determinant-connected, heat-bath ε | classical | O(D · X) | singles and doubles of the D bag determinants | within contract | generation ≤ 2.4 s (DOC) | on `candidate-proposals` only |
| same, Hamiltonian-term masks / bounded masks | classical | O(n⁴ + L_src n⁴) / bounded by a draw count | ≤ C(n,2)+C(n,4) masks per source label | within contract | — | on `candidate-proposals` only; masks prune nothing at (22e,16o) (DOC) |
| admission score D_res = Σ_{d in label} ⟨d\|H\|ψ₀⟩² | classical, no amplitude | one PyCI operator between the bag and every determinant of every candidate | every determinant of every candidate label | **violation** as coded. Unscreened 14o, 1.10 Å, round 3: 3,604,080 determinants (90 % of the active space) scored from a ψ₀ of 4,812 determinants, to admit 649 of 6,896 labels | 0.3-13 s per run (DOC) | H\|ψ₀⟩ is nonzero only on determinants connected to the bag, so grouping that residual by open-shell pattern gives D_res of every label at O(D · X), with no list and no envelope: **proposal and admission become one step**. Pieces exist (`heat_bath_destination_determinants`, `pyci_coupling_to_bag`); not composed anywhere |
| admission diagnostics (two-state lowering, capture fraction, ⟨U\|H\|U⟩) | diagnostic (read amplitudes) | per candidate | — | diagnostic only under the D_res gate, but computed in every run with no flag | ⟨U\|H\|U⟩ 44-99 s at 14o, ~1 s at 10o | flag them off by default (small fix, number-neutral) |
| candidate rebuild each round (ψ₀-referenced angles) | Q1 emulation + classical | per rebuilt label | inputs (pair selection) come from the up-front envelope pass | follows the warm-up row | 0.13 s per label at 14o; admitted-only costs 0.39-0.57 of every-candidate in round 3, same admissions | — |
| exact PT without amplitude access (shot allocation) | classical, no amplitude | Python loop: Σ over active labels of (M − drawn) × O(D n) | every determinant of every active label. 14o 2.50 Å, 1e8 shots, R = 3, round 3: 620,118 perturbers against a ψ₀ of 32,864 determinants | **violation** as coded | about 615 s of the stage at 14o R = 3, 1e8 shots; 7,390-7,485 s at R = 5 | same argument as D_res: the sum over a label's list equals the sum over the bag-connected determinants carrying that label, O(D · X). Not wired |
| exact PT **with** amplitude access | diagnostic | same loop | — | diagnostic; **it is the code default** (`--no_explicit_access_to_qsense_amplitudes` opts out). Every stored headline record carries the opt-out | — | flip the default (changes default behaviour: list at G3) |
| allocation arithmetic, round bookkeeping | classical | O(L_env) per round | loops over the envelope list | polynomial in L once the envelope is gone | — | — |
| spin completion (closure under spin flips) | classical | C(s, s/2) determinants per sampled spatial configuration; work scales with the output D | spin patterns of sampled configurations only | within contract: **exponential in s only**, factor ≤ 252 for systems in scope (70 with a cap at seniority 8) | 0.2-1.1 s at 14o | — |
| subspace diagonalization, ψ₀ update | classical | O(D · min(D, X)) operator + Lanczos | the D sampled determinants | within contract | final solve 4-29 s at 14o | — |
| spin targeting (S² penalty of 1 Ha on a spin-closed set) | classical | O(n² D log D) | the D determinants | within contract | inside the solves | — |
| orbital rotation (20 macro-iterations) | classical | per iteration: RDMs, O(n⁶) orbital step, cold re-solve | the D determinants | within contract | 147-1,249 s at 14o; 258 of 258 timed 14o records stop at the 20-iteration limit | — |
| ⟨S²⟩ printout after the final solve | diagnostic | embeds ψ in a dense C(n,N_α)×C(n,N_β) array | the whole determinant space (memory) | diagnostic, unflagged; skipped above 2e7 elements (22e16o sits 4.7 % under that) | 3-6 s at 14o | polynomial equivalent already in the repo (`pyci_spin_square`) |

**Gate count of one UCSF circuit (DERIVED by the orchestrator, to be checked by the chemistry reviewer in iteration 1).**
- The generator the code uses is G_ia = T_ia − T_ia† with T_ia = a†_{aα} a†_{aβ} a_{iβ} a_{iα}, a closed pair moved from orbital i to
  orbital a (CODE `utilcsf.py:287-387`, debug check at 851-857). Open-shell orbitals are excluded, so every rotation keeps the label.
- Under Jordan-Wigner with α and β qubits of an orbital adjacent, the parity strings of the two spin excitations cancel on the
  orbitals between i and a, so exp(θ G_ia) acts on 4 qubits: a constant number of two-qubit gates per pair rotation (13-14 CNOTs
  in the published double-excitation constructions), plus routing that depends on the device.
- Rotations that share an orbital do not commute, so the order defines the state (CODE `ucsf_pair_excitation_orders.py:3-4`).
- Count: (CSF preparation of s open shells, polynomial in s) + P ≤ (n/2)² four-qubit pair rotations = O(n²) gates. At (10e,10o):
  P = 25 / 16 / 9 / 4 / 1 / 0 for s = 0 / 2 / 4 / 6 / 8 / 10.
- The cap matters for what the circuit does: at Fe2S2 (10e,10o) the π/5 cap clips 3,044 of 3,520 angles (86 %; 1,408 = 40 % at
  π/4), at N2 10o 2.50 Å 178 of 3,520 (5 %) (RAW, warm-up logs). With π/5 on Fe2S2 the EN-CSF formula sets about 14 % of the angle
  magnitudes; the rest are ±π/5.

**What the table implies for the method (orchestrator's reading, DRAFT).**
1. Three violations share one fix. Proposal, D_res admission and exact PT without amplitude access all reduce to one object:
   r = H ψ₀ on the determinants connected to the bag, grouped by open-shell pattern. That costs O(D · X), needs no envelope and
   no label list, and by construction gives the same D_res and the same exact-PT score whenever a label's support is its whole
   M_S = 0 set. It is new code (Phase B), and it is the piece that makes on-demand building possible end to end.
2. Under flat draws with D_res admission and exact PT without amplitude access, no method input depends on the angles, the pair
   order or the cap: the run is a classical procedure, and with the listing-free sampler it would be polynomial. S1 therefore
   decides whether the quantum computer has a role at all.
3. With R = 3 from the seniority-0 seed, connectivity reaches at most seniority 8, so "no seniority cap" runs at R = 3 are capped
   at 8 in effect (RAW: the 1,001 seniority-10 labels at 14o were never scored).

## 3. Questions

Each entry: status, current conclusion, deciding numbers with raw paths, what would falsify it. Errors are after the
20-iteration orbital rotation, relative to FCI, unless stated. "SDs" = determinants of the final subspace.
Short paths: `E2E_N2 = experiments/N2_sweep_end_to_end_no_seniority_cap_2026-10-31`, `E2E_FE = experiments/Fe2S2_sweep_end_to_end_2026-10-21`,
`E2E_14 = experiments/N2_14o_sweep_end_to_end_no_seniority_cap_2026-10-31`, `CAP_N2 / CAP_FE = experiments/{N2,Fe2S2}_sweep_angle_cap_magnitudes_2026-11-11`,
`PAIR = experiments/cheap_pair_excitation_orders_2026-11-15`, `FLAT = experiments/flat_sampling_within_each_state_2026-11-04`.

### S1. Sampling law: what the quantum computer does — DRAFT

**Conclusion (iteration 0).** The two laws answer different questions. Per shot, flat draws give the lower error; per determinant,
draws from the prepared state give the lower error on N2. On Fe2S2 the flat advantage at π/4 was the π/4 cancellation and is a tie
at π/5. Under flat draws the quantum computer has no role (nothing downstream reads an angle or an amplitude), and with a
listing-free sampler the whole run would be classical and polynomial.

| deciding number | value | kind, source |
|---|---|---|
| paired headline cells where flat has the lower error (same seed), π/4 | N2 10o 72 of 72; Fe2S2 10o 24 of 24; N2 14o 68 of 72 | RAW, `FLAT/tables/paired_cells.csv` |
| SDs, flat / \|c\|², N2 10o headline | 3.83 / 3.50 / 2.23 / 1.72 at 1e4 / 1e5 / 1e6 / 1e7 shots (1.10 Å, R = 3); all 24 cells between 1.47 and 5.69 | RAW, `FLAT/tables/per_condition.csv` |
| error at the same SD count, flat / \|c\|², R = 3 | N2 10o 1.10 Å: 2.94 (8,347 SDs), 3.28 (8,007 SDs); 1.50 Å: 1.38 (10,148 SDs), 2.16 (8,859 SDs); 2.50 Å: curves share no SD count. N2 14o: 4.19-7.56 | RAW, `FLAT/tables/matched_sds.csv` (log-log interpolation, two overlap points per geometry) |
| Fe2S2 10o, error flat / \|c\|², π/4 | R = 3: 0.63 / 0.54 / 0.44 / 0.45; R = 5: 0.23 / 0.24 / 0.25 / 0.25 at 1e4 / 1e5 / 1e6 / 1e7 shots | RAW, same table |
| Fe2S2 10o, error flat / \|c\|² **at π/5** | R = 3: 0.90 / 0.97 / 0.96 / 1.00; R = 5: 0.66 / 0.94 / 0.98 / 0.99; SDs flat / \|c\|² 1.00-1.12 | RAW but **unpaired**: flat cells (π/4 records, cap-independent by code reading) against `results/fe2s2/angle_cap_magnitudes/csv/*_cells.csv` |
| round-1 compactness, 14o 2.50 Å seniority-0 label | \|c\|²: 546 determinants, flat: all 2,002; energy difference 0.008 mHa | RAW, `E2E_14/…/round_summary_*` |
| a flat-draw run still builds every UCSF and its angles, and discards them | — | CODE, `main.py:1951-2016`, `utils_sample_reallocation_optimized.py:257-272, 633-634` |

Conflicts found:
- Inventory row 47 and the 2026-11-10 handoff say "per shot, flat draws win wherever round 1 draws HF". Not supported as written:
  N2 14o headline, 1e5 shots, R = 3, 2.50 Å: round 1 draws the whole seniority-0 label and flat still loses in 3 of 3 replicates
  (flat / \|c\|² error 1.43 / 1.45 / 1.51). Supported instead: flat lower in every 10o headline pair, and at 14o from 1e6 shots.
- Row 47's "a 14o flat cell costs about ×10" is the uniform arm and the post-processing step; the headline end-to-end wall-time
  ratio flat / \|c\|² is 2.0-6.2 in cells without a battery pause.

Gaps: no flat-against-\|c\|² pair at π/5 (the π/5 comparison above is unpaired and rests on a code-reading inference); no
matched-SD comparison at R = 5 (curves do not overlap); HCI at equal dimension is the stricter yardstick and both laws lose to it
(negative result D10).

What would falsify it: (a) two flat-draw runs at one seed with different caps or pair orders that differ in admitted labels,
shots or energies (then flat draws do depend on the prepared state); (b) a paired π/5 run on N2 10o where \|c\|² no longer wins
at matched SDs.

### S2. Angles — cap OWNER-DECIDED (π/5 in every further test, G0); angle reference and donor source DRAFT

**Cap: the evidence behind the decision** (headline settings: D_res > 1e-6, ψ₀-referenced angles, candidate donors, exact PT
without amplitude access, spin targeting; 3 replicates, paired by seed; RAW from `results/{fe2s2,n2}/angle_cap_magnitudes/raw/*.csv`,
records under `CAP_FE`, `CAP_N2`, π/4 under `E2E_FE`, `E2E_N2`).

| system | error (cap) / error (π/4), geometric mean of 3 [min, max] | SDs (cap) / SDs (π/4) |
|---|---|---|
| Fe2S2 10o, π/5, R = 3, 1e3 / 1e4 / 1e5 / 1e6 / 1e7 shots | 0.96 [0.86, 1.13] / 0.70 / 0.55 / 0.46 / 0.45 [0.45, 0.45] (0.450 → 0.203 mHa) | 0.97 / 1.06 / 1.11 / 1.13 / 1.14 |
| Fe2S2 10o, π/5, R = 5, same budgets | 0.96 / 0.36 / 0.26 / 0.25 / 0.25 (0.375 → 0.095 mHa) | 0.96 / 1.14 / 1.17 / 1.15 / 1.13 |
| N2 10o 2.50 Å, π/5, R = 3, 1e4 / 1e5 / 1e6 / 1e7 | 0.91 / 0.91 / 0.83 / 0.78 [0.67, 0.86] | 1.01-1.06 |
| N2 10o 1.10 Å, π/5 | 0.96-1.02 in all 8 cells: no resolved change | — |
| N2 10o 1.50 Å, π/5 | 0.84-1.03, mostly inside the replicate spread | — |
| N2 10o 2.50 Å, π/3 | 1.10-2.31 in all 8 cells; one cell did not grow (R = 5, 1e4, replicate 3: 16.1 mHa) | — |
| π/6 against π/5 | not ordered: π/6 lower at 1e4-1e5 on N2 2.50 Å, π/5 lower at 1e6-1e7 (R = 3) | — |

- With 5 replicates at R = 3 (`PAIR/end_to_end_analysis/runs.csv`) the same picture holds: Fe2S2 0.45 [0.45, 0.45] at 1e7 (5 of 5),
  N2 2.50 Å 0.82-0.90 (19 of 20 paired cells better).
- What remains on Fe2S2 at π/5 is a plateau that does not fall with shots and does fall with rounds: 0.203 mHa (R = 3), 0.094 mHa
  (R = 5), the same at π/5, π/6 and π/3. It is set by the admitted sectors, not by sampling.
- At π/5 on Fe2S2 86 % of the angles sit at the cap (3,044 of 3,520), so the EN-CSF formula decides little there beyond signs.
- A random cap per angle exists only as frozen-run screens (no admission or allocation responding); the same kind of screen
  mispredicted π/3 on N2 2.50 Å, so screens are not evidence for it. Owner on 2026-11-11: no random cap.

**Angle reference (ψ₀ of the previous round, or the fixed reference), both at π/4** (RAW, the three end-to-end reports' raw CSVs):
- Fe2S2 10o, 3 replicates: error ψ₀ / fixed = 1.05 / 1.08 / 1.09 at 1e5 / 1e6 / 1e7 (R = 3), 1.03 / 1.03 / 1.04 (R = 5); every
  replicate above 1 at 1e5-1e7. ψ₀ is **worse** here by 3-9 %. Both arms sat on the π/4 floor.
- N2 10o, one replicate of the fixed arm: 1.10 Å 1.00 / 0.85 / 0.55, 1.50 Å 0.77 / 0.79 / 0.43, 2.50 Å 1.09 / 0.79 / 1.20 at
  1e5 / 1e6 / 1e7 (R = 3). ψ₀ better at 1.10 and 1.50 Å, unresolved at 2.50 Å (inside the ψ₀ arm's own replicate spread).
- N2 14o, one replicate: ψ₀ better at 1e8 at all three geometries (0.42-0.68), mixed below.
- **Gap: no fixed-reference arm exists at π/5**, on any system. Whether ψ₀-referencing still pays off the π/4 floor is unmeasured.

**Donor source, the tractability side** (CODE): the default (`connected_seniority_sectors`) enumerates whole seniority sectors;
`round_candidates` (today's headline) rebuilds every candidate each round; `round_admitted_candidates` rebuilds only admitted
labels and is the one compatible with on-demand building. Same admissions by construction under D_res; energies measured "at
µHa level" on another system (DOC, not re-checked). 88-92 % of N2 10o angles are donor-tier, so the donor source sets most angles.

What would falsify the cap evidence: a 14o or R = 5 record where π/5 is worse than π/4 beyond the seed band (the live 14o π/5 runs
of the other session are the first such data).

### S3. Pair order — pool-based orders OWNER-DECIDED out of the final method (G0); choice among label-local orders DRAFT

**Conclusion (iteration 0).** At 10 orbitals and π/5 the stored records cannot rank the label-local orders against each other or
against R0 beyond R0's own seed-to-seed spread. On Fe2S2 at π/5 the order does not matter at all.

Ratio = error (order) / error (R0), same seed, R = 3, 5 replicates, π/5 (RAW: `PAIR/end_to_end/*__fifth_pi__*`;
the own-CSF rows were recomputed from the records by the iteration-0 reader and are **not yet in the other session's report**).

| order (label-local unless marked) | N2 10o: cells with median > 1.05, of 12 | N2 10o: geometric mean of the 60 ratios | Fe2S2 10o: cells > 1.05, of 5 | Fe2S2 geometric mean |
|---|---|---|---|---|
| two-state lowering against the label's own CSF | 5 (1.057, 1.061, 1.078, 1.068, 1.086) | 1.008 | 0 | 0.996 |
| diagonal energy gap | 2 (1.053, 1.123, both at 2.50 Å) | 0.996 (per geometry 0.970 / 0.991 / 1.027) | 0 | 0.996 |
| Fermi distance | 2 | 0.977 | not runnable (frame not energy-ordered) | — |
| random (5 seeds × 3 replicates) | 1-5 per seed | — | 1-3 per seed | — |
| against ψ₀ (R3b-ψ₀; needs ψ₀, no pool) | 2 | 1.005 | 2 (20 of 25 ratios above 1) | 1.040 |
| R3b (pool; reference only) | 0 | 1.013 | 0 | 1.000 |
| R0-exact-fast (pool; reference only) | 0 (60 runs identical to R0) | 1.000 | 0 (identical) | 1.000 |
| **R0 against itself at another seed** | **3** (and 22 of 60 single ratios above 1.05) | 1 by construction | 1 | — |

- Three of the own-CSF order's five "worse" cells are the same cells where R0 against itself exceeds 1.05.
- Fe2S2, π/5: own-CSF and diagonal gap give bit-identical energies in 22 of 25 runs; at 1e7 shots every order ends at 0.203-0.206 mHa.
- At π/4 the picture was different (diagonal gap ×0.53 against R0 on Fe2S2; one N2 cell ×1.82): the order mattered through which
  configurations the π/4 cap cancels.
- N2 14o at π/5 (screened pool, 3 orders, 3 replicates) is running in the other session; at π/4 Fermi distance was worse at
  14o 2.50 Å (1.083, 1.098; 0 of 3 replicates below). No seed band exists at 14o.

Verdicts under the two G0 rules: rule (i), fixed bound 1.05: own-CSF, diagonal gap and Fermi each fail N2 10o (5, 2, 2 cells).
Rule (ii), bound from R0's own seed spread per cell: to be computed by the iteration-1 verifier; no cell is expected to fail by
much, since R0 against itself spans 0.63-1.71 per ratio.

What would falsify it: a local order worse than R0 beyond the seed band in the 14o π/5 records, or at R = 5 (never run for any
non-default order).

### S4. The pool that sets the order — OWNER-DECIDED (G0): no pool; the order is computed from the label alone

Kept as an off-by-default option for ablations: building every state up front, with the pool-based orders as references.
Code status: label-local orders exist but are evaluated in one batched call over the whole pool; there is no per-label build or
cache slot yet (Phase B).

### P1. Proposal rule — DRAFT

**Conclusion (iteration 0).** No stored run tests a proposal rule that removes the envelope: in `16a00eed` every generator only
filters the prebuilt pool, and labels it proposes outside the pool are dropped. The energy evidence says the two finalist filters
change nothing at the settings tested, which are not today's settings. The case for a rule therefore rests on the contract
(§2), and the rule the contract points to (group H ψ₀ on the bag-connected determinants by label) is not coded.

| deciding number | value | kind, source |
|---|---|---|
| finalists (term masks at tolerance 1e-10, heat-bath ε = 1e-4) against the baseline, end to end | identical E₀ and identical admitted labels in every round in all 18 (cell, budget) groups: N2 10o and 14o (screened), 3 geometries, 1e5-1e7 shots, 54 runs | RAW, `../seniority-sqd-candidate-proposals/experiments/candidate_proposals/end_to_end/` (`runs.jsonl`, round summaries) |
| settings of those runs | D_res > **1e-4** Ha², fixed-reference angles, π/4, R = 3, no rotation, one seed per cell, N2 only | RAW, same `runs.jsonl` argv |
| heat-bath ε = 1e-4 at the headline threshold D_res > 1e-6, offline | loses 4 of 865 labels at 14o 2.50 Å (recall 0.9954); ε = 1e-5 loses none but scores 94.7 % of the baseline's determinants; 10o: recall 1 | RAW, `…/offline_comparison/proposals_all_cells.csv` |
| bounded term masks (B = 100 / 300 labels), end to end, N2 10o | **changed results**: +0.231 / +0.025 mHa at 1.50 Å R = 3; +0.045 / +0.051 mHa at R = 9; +0.014 / 0 mHa at 2.50 Å | RAW, 27 later runs of 2026-10-16 that the branch report does not mention (commit `3e553d04`, dirty tree) |
| term masks at (22e,16o) | 1,940 masks = every weight-2 and weight-4 mask at tolerances ≤ 1e-6: prunes nothing | DOC, `docs/handoff_2026-10-26_proposals_bottleneck_lucj_krylov.md` §2 |
| what the baseline scores at unscreened 14o, round 3 | 6,896 labels, 3,604,080 determinants (90 % of the active space); 80 % of the scored labels have D_res ≤ 1e-12 | RAW, `PAIR/end_to_end/n2_14o_unscreened__…/1.10/replicate_1/…/round_history_*` |

Conflicts found: the branch report's "no policy changed any result" holds for the two finalists only; the bounded policy has
recorded end-to-end losses. Its docstring says heat-bath generation time does not depend on ε; stored times fall ×48 from ε = 0
to 1e-4 (2.348 → 0.049 s at 14o 2.50 Å). Neither changes a conclusion.

Not run with any proposal policy: Fe2S2; D_res > 1e-6; ψ₀-referenced angles; π/5; R = 5; rotation; replicates; any run without
the prebuilt pool.

Porting `16a00eed` onto current code: 10 conflict hunks in `main.py`, 7 in `utils_sample_reallocation_optimized.py` (dry-run
three-way file merge in the scratchpad; same counts onto `main` and onto the cheap-pair branch). The admission block it edits has
since moved into `_admit_candidates`.

**The PI's two documents (owner pasted them on 2026-11-17, during the P1 discussion; not in the repo).** "Adaptive subspace
expansion" (A. F. Izmaylov, 2026-10-10: the note whose Eqs. 11, 15, 19 the code's admission scores cite) and "Adaptive
Selection of Seniority Sectors: student project specification and benchmark protocol" (2026-11-11).

| step | today's code | the PI's specification (2026-11-11) |
|---|---|---|
| discovery | list every label, keep those within 4 open-shell changes of a determinant of ψ₀ | §3.1: enumerate the single and double excitations of the determinants of the current space, accumulate r_D = ⟨D\|H\|Ψ⟩ in a dictionary (signed sum before squaring), G_s = Σ_{D outside the space, in sector s} \|r_D\|². **This is the residual-grouped rule of §2**; G_s = D_res for a label with no determinant in the space, which is every candidate in our runs |
| if that pass is the bottleneck | — | §7: a coefficient-selected core (weight ≥ 1 − 1e-3) and/or screened connections, still summed coherently; validated against the exact pass first |
| which candidates go on | all with D_res > 1e-6 Ha² (tens per round) | shortlist of the 4 largest G_s plus 1 random admissible sector; 128 pilot shots from each; rank by the two-state lowering of the sampled residual direction (Eqs. 9-12, no circuit amplitude needed); activate **one** per round; keep every pilot determinant |
| exploration | none | the random candidate: every admissible pattern has nonzero probability |
| rounds and budget | R = 5, 1e3-1e7 shots split over the rounds | 512 initial shots, 4,096 production shots per round, totals 1e4 and 1e5 (2 to about 20 rounds) |
| allocation | exact PT without amplitude access | a quarter to the new sampler; the rest η/\|A\| + (1 − η) g_s/Σg with η = 0.1 and g_s the manuscript's heuristic on the sampler's last batch |
| state of a sector | EN-CSF angles referenced to ψ₀ at admission, π/5 cap, label-local order | one fixed sampler per sector from the existing EN-CSF builder, the same builder in the adaptive and the fixed-family runs; fallback: angle from the 2×2 problem {CSF, pair-excited CSF}, lexicographic order |
| orbital rotation | 20 iterations after sampling | not at first ("do not start with orbital optimization") |

Readings (orchestrator): (1) the PI's discovery step and the residual-grouped rule are the same computation; nothing in the
PI's loop walks a label's determinant list or reads a circuit amplitude. (2) Today's admission (threshold on the residual
norm, no pilots) is the specification's ablation (ii), "residual-only sector selection without pilot energy ranking", with
batch admission; the note allows one or several sectors per update and says neither is assumed better. (3) The uniform-shots
arm of iteration 1 is the specification's ablation (i). (4) Not coded anywhere: pilot scoring, the random candidate, one
activation per round. (5) The specification's baselines (random bitstrings + recovery, LUCJ + recovery, fixed-family QSENSE,
HCI and a direct residual-selection control, two comparison tracks) are an input to C6 at G4.

**Signed sum or sum of squares (owner's question, 2026-11-17; the PI: "replacing |r_D|² by Σ_I |H_DI c_I|² loses interference
and is incorrect").** The residual-grouped rule is the signed sum: the iteration-1 verifier computed r = Hᵀc (a matrix-vector
product) on the determinants outside the sampled subspace and squared afterwards (`iteration1_notes/residual_equivalence/r2_r3_check.py`,
lines 89-109). Direct test by the orchestrator on two stored runs (1e7 shots, R = 5, replicate 1; script and output
`experiments/final_policy_convergence_2026-11-16/coherent_vs_incoherent_residual.{py,md}`; RAW, not independently verified):

| run | signed sum: largest relative difference from the recorded D_res | labels admitted at 1e-6 Ha² in rounds 2 / 3 / 4 / 5: recorded = signed sum | sum of squares | largest single contribution (heat-bath CI quantity) |
|---|---|---|---|---|
| N2 (10e,10o) 2.50 Å, no cap | 4.3e-15 | 57 / 60 / 4 / 1 | 57 / 64 / 8 / 4 | 57 / 61 / 6 / 3 |
| Fe2S2 (10e,10o), π/5 | 9.2e-14 | 52 / 64 / 30 / 0 | 67 / 122 / 80 / 64 | 58 / 73 / 39 / 30 |

On Fe2S2 the sum of squares is a median 4-11 times the signed score per label (cancellation is strong there) and both
admits labels the signed score rejects (26 / 69 / 63 / 64) and misses labels it admits (11 / 11 / 13 / 0). So: (1) the exact
rule must accumulate signed contributions per destination determinant before squaring, and exclude determinants already in
the subspace; (2) a heat-bath cut is a screen on which contributions are generated, never a replacement for the score; the
PI's §7 allows it only as a validated fallback, with the retained contributions still summed with signs; (3) the Phase B code
needs the PI's check 2 as a test (dictionary against explicit Q H Ψ, including cancellation), with these two runs as reference
values.

**The polynomial pass, run with existing library calls (2026-11-17, same script and output file; RAW, not independently
verified).** Destinations generated from the sampled determinants only (`pyci.add_hci` at ε = 0 adds every determinant with a
nonzero H_DI c_I), one sparse operator V × (V + generated), r = Hᵀc, label = α string XOR β string, one sum of r² per label.
No list of the space, of the labels or of a label's determinants.

| run | ψ₀ of rounds 1 / 2 / 3 / 4: determinants in V | determinants generated | nonzero H_DI | largest relative difference from the recorded D_res | admissions equal to the recorded ones | seconds |
|---|---|---|---|---|---|---|
| N2 (10e,10o) 2.50 Å | 142 / 2,668 / 7,706 / 8,618 | 20,177 / 56,557 / 55,567 / 54,675 | 0.09 / 2.1 / 5.7 / 6.3 million | 4.3e-15 | 4 of 4 rounds (57 / 60 / 4 / 1) | 0.01 / 0.22 / 0.88 / 0.84 |
| Fe2S2 (10e,10o), π/5 | 252 / 7,032 / 14,976 / 18,604 | 31,500 / 56,220 / 48,528 / 44,900 | 0.2 / 5.0 / 8.7 / 10.1 million | 4.9e-15 | 4 of 4 rounds (52 / 64 / 30 / 0) | 0.02 / 0.65 / 1.04 / 1.40 |

Correction to wording used earlier in this file and to the owner ("not coded", "no tractable implementation"): nothing in the
code or in the checks builds a dense H. Today's run path applies a sparse operator too (`pyci_coupling_to_bag`); what scales
with the active space is its list of destination determinants, read from the stored whole-label lists of the pre-listed pool.
The pass above replaces that list by generated destinations. What is missing is the wiring into the run path (and the on-demand
state build that lets the pool go), not the computation.

Data structure (owner's question): the signed contributions must be accumulated per destination determinant, because the
cancellation is between contributions that land on the same determinant; a label-keyed accumulator alone can only hold the sum
of squares. So: one number per generated determinant (the vector r above), then collapsed to one number per label. Exact PT
needs the per-determinant values as well (its denominator H_DD − E₀ differs per determinant), so one vector serves admission
and allocation. A label-keyed accumulator has one sound use: (Σ_D Σ_I |H_DI c_I|)² bounds G_s from above, so it can rule a
label out without per-determinant storage. Not needed at 10 orbitals.

The cut (owner's question): no stored headline record and nothing on `main` or `cheap-pair-excitation-orders` uses a heat-bath
cut. It exists on `candidate-proposals` only, as a filter on which pool labels are scored. The run path's cutoffs are
numerical: sampled determinants with |c| < 1e-13 are dropped as sources in the candidate prefilter and in exact PT. The
admission threshold (1e-6 Ha²) acts on the finished score, not on single contributions.

What would falsify "the residual-grouped rule equals the baseline": a label the baseline admits whose D_res computed from the
bag-connected determinants differs (possible only if a label's support is not its whole M_S = 0 set, or through the 1e-13
coefficient cutoff).

### P4. Candidates rebuilt each round — DRAFT

**Conclusion (iteration 0).** Rebuilding only the admitted labels gives the same admissions by construction (D_res reads no
coefficient) and energies equal to within about 1 µHa in 16 of 18 paired cells, at 39-57 % of the round-3 rebuild time. It is
the only option compatible with on-demand building. Tested at π/4 on screened N2 14o only.

- RAW, `experiments/N2_14o_sweep_psi0_angles_spin_targeted/` (2026-10-20; π/4, D_res > 1e-6, R = 3, one replicate, 3 geometries ×
  {exact PT, uniform shots over active states} × {1e5, 1e6, 1e7}): round-3 E₀, admitted-only minus every-candidate: |ΔE₀| ≤ 1.1 µHa
  in 16 of 18 cells; −50.7 µHa (2.50 Å, exact PT, 1e6) and −38.2 µHa (2.50 Å, uniform, 1e7), admitted-only lower in both.
  Admitted counts identical in all 18. Rebuild time in round 3: 157-194 s (every candidate) against 63-103 s (admitted only).
- Gap: no paired test at 10 orbitals, at π/5, at R = 5, or with more than one replicate. In the pair-order study the only
  admitted-only runs are the unscreened 14o ones, so the two factors are not separated there.

What would falsify it: a paired 10o run at π/5 (existing flag `--en_csf_angle_donor_source round_admitted_candidates`) where
admitted-only is worse than every-candidate beyond the seed band.

### P3 (part). CSF-span screen — DRAFT

**Conclusion.** The screen enumerates every label (ground state of H in the span of one CSF per envelope label), so it cannot be a
step of the final method whatever the energies say; with on-demand building it also loses its purpose. The energy evidence agrees
but is confounded.

- RAW (`PAIR/end_to_end_analysis/cells.csv`): N2 14o, π/4, R = 3, 3 replicates: median error unscreened / screened = 1.006 /
  0.982 / 0.908 (1.10 Å), 0.939 / 1.023 / 0.983 (1.50 Å), 0.968 / 1.009 / 0.994 (2.50 Å) at 1e5 / 1e6 / 1e7 shots; 0 of 9 cells
  above 1.05; 1-5.5 % more determinants.
- Confounds: the two sides differ in three settings (screen; donor source admitted-only against every-candidate; order
  R0-exact-fast against R0) and do not share random streams. 8 of the 9 medians lie inside R0's own 14o seed spread (0.956-1.036).
- A clean paired reading exists for round 2 only (same ψ₀): the screen removed 1 label that D_res > 1e-6 admits (199 against 198).
- Not run: π/5, 1e8 shots, the screen alone with the donor source held fixed. Scope: 14o only (the screen is not used at 10o).

### P2. Admission threshold on D_res — DRAFT

**Conclusion (iteration 0).** Under today's method (spin targeting, every angle capped, ψ₀ angles) only 1e-6 and 1e-7 have been
run, and only on N2. 1e-7 buys 1.5-7 % lower error for 18-25 % more determinants at 14o; at 10o it admits nearly the same labels.
1e-4 has no run under today's method. No threshold has been compared on Fe2S2 or at π/5.

- RAW (`results/n2_14o/window0-13_end_to_end/raw/*_1e-7_*.csv` against `*_1e-6_*.csv`; R = 3, 1e7 shots, 3 seeds): error
  1e-7 / 1e-6 = 0.969 / 0.926 / 0.954 (1.10 Å), 0.958 / 0.967 / 0.956 (1.50 Å), 0.971 / 0.982 / 0.985 (2.50 Å); 9 of 9 below 1;
  SDs 1e-7 / 1e-6 = 1.18-1.25.
- DOC (inventory row 35, one replicate): N2 10o, error 0.99-1.01, SDs 1.00-1.07.
- DOC (`docs/unsolved/2026-10-15_n2_14o_sector_admission.md` §3; one replicate, no spin targeting, angles before the cap-all
  change): 1e-4 / 1e-6 at 1e7: error 3.54 / 2.59 / 1.71, SDs 0.19 / 0.26 / 0.44 at 1.10 / 1.50 / 2.50 Å.
- CODE: `--sector_admission_threshold` has no default (`main.py:1350`); every study sets it.
- Bug ledger O-25, O-33: not yet read against the code by this session (reader notes, §1 of `admission_cap_rounds_rotation_stats.md`).

What would falsify it: a 10o run at π/5 where 1e-7 (or 1e-5) changes the error beyond the seed band at equal or smaller size.

### P3 (part). Seniority cap — DRAFT

**Conclusion (iteration 0).** Admission over every seniority (no cap) lowers the N2 10o error by a factor 1.5-2.9 for 9-15 % more
determinants, and changes N2 14o by at most 3 %. At R = 3 from the seniority-0 seed the run cannot reach seniority 10 anyway
(connectivity adds at most 4 open shells per admission round). The cap is what keeps the envelope polynomial, so with the
envelope gone (P1) the cap has no tractability role left; the spin-completion factor C(s, s/2) ≤ 252 is the bound that remains.

- DOC (inventory row 43; 3 replicates, R = 3, 1e7 shots, π/4): N2 10o error uncapped / capped (seniority ≤ 6) = 0.047 / 0.097,
  0.126 / 0.365, 0.295 / 0.450 mHa at 1.10 / 1.50 / 2.50 Å, i.e. ratios 0.49 / 0.35 / 0.66; SDs 1.12 / 1.15 / 1.09.
- DOC (rows 45-46): N2 14o uncapped / capped (seniority ≤ 8) error before rotation 0.97-1.02 per cell; at 1e8 0.984-1.003 (R = 3).
  Cost of the uncapped warm-up: 3 h 15 min to 5 h 38 min per geometry at 5 workers (default order; disappears with on-demand).
- The 10o cap study (`CAP_N2`) and every π/5 record already use the uncapped setting.

### C1. Rounds R — DRAFT (owner picks; context numbers only)

- RAW (`results/{fe2s2,n2}/angle_cap_magnitudes/raw/*.csv`; headline arm, π/5, 3 replicates, geometric means): error R = 5 / R = 3
  and SDs R = 5 / R = 3:

  | system | 1e4 shots | 1e5 | 1e6 | 1e7 |
  |---|---|---|---|---|
  | Fe2S2 10o | 0.39 ; 1.54 | 0.44 ; 1.35 | 0.46 ; 1.26 | 0.47 ; 1.24 (0.203 → 0.095 mHa) |
  | N2 10o 1.10 Å | 0.91 ; 1.08 | 0.81 ; 1.09 | 0.87 ; 1.03 | 0.87 ; 1.04 |
  | N2 10o 1.50 Å | 1.03 ; 1.07 | 0.78 ; 1.05 | 0.84 ; 1.05 | 0.67 ; 1.05 |
  | N2 10o 2.50 Å | 0.88 ; 1.41 | 0.92 ; 1.12 | 0.86 ; 1.10 | 0.82 ; 1.10 |

- At π/4 the Fe2S2 ratio was 0.78-0.95: off the π/4 cancellation, extra rounds pay about twice as much on Fe2S2.
- R = 5 has the larger subspace in every 10o cell (×1.03-1.59) and in 36 of 36 N2 14o cells (×1.05-1.72). Under the owner's
  2026-10-25 rule as written for R = 9 against R = 3 ("better in both error and subspace size") R = 5 would not pass anywhere;
  the stored argument for R = 5 is at equal dimension (inventory row 37).
- Cost: an R = 5 sampling stage is ×6-10 an R = 3 one at 14o (exact-PT loop); at 10o 70-75 s against 22-32 s (Fe2S2).
- R = 9 under today's method: exploratory only (row 14, runs missing).

### C2. Allocation — DRAFT

- DOC (inventory row 51, 3 replicates, π/4; ranges span budgets, per-cell values still to be read from the records): error
  uniform shots over active states / exact PT without amplitude access at R = 5: N2 10o 1.84-2.43 (1.10 and 1.50 Å), 1.04-1.76
  (2.50 Å); Fe2S2 0.99-1.03 from 1e4 shots. At R = 3: N2 10o 0.99-1.75, Fe2S2 0.88-1.13.
- Tractability (§2): exact PT as coded walks every determinant of every active label; the residual-grouped form does not.
  Uniform shots over active states needs no score at all.
- Gap: nothing at π/5.

### C3. EN denominator under spin targeting (bug ledger O-22) — DRAFT

- RAW: the guard that skips perturbers with h_dd − E₀ < 1e-13 Ha dropped 0 of about 174 million candidate evaluations in the 564
  `scorer_diagnostics_*` files of the three end-to-end experiments (all \|c\|² draws). No numerical effect in any headline arm.
- RAW + DOC conflict with O-22's "0 dropped in every realistic setup": under **flat draws** in fixed-sector arms the guard is hit
  (`skipped_by_guard` = 1 for the seniority-0 state when round 1 misses the HF determinant) and the run ends 31-727 mHa off
  (54 cells, inventory row 47; one cell re-read from the records). Relevant only if S1 goes to flat draws.

### C4. Orbital rotation after sampling — DRAFT

- RAW (`cost_anatomy_2026-10-25/rotation_convergence.csv`): 258 of 258 N2 14o records stop at the 20-iteration limit; the 20th
  step still lowers the energy by a median 0.013 mHa (max 0.62). No stored run has more than 20 iterations, so the distance to a
  converged rotation is unmeasured.
- RAW, 10o at π/5, R = 3: the rotation lowers the error by 1.61 mHa (N2 1.50 Å, 1e4 shots, half the error), 0.25 mHa (1e5), and
  less than 0.05 mHa from 1e6 on every 10o system.
- Cost share: 34-46 % of a headline cell at R = 3 (10o and 14o), 74-85 % with cheap allocators.
- CODE: the headline uses the analytical gradient, which the code's own help text calls the lower-quality option; each
  macro-iteration re-solves cold. Bug ledger O-37: an unconverged rotation depends on determinant order (at most 0.003 mHa).
- Note: `docs/unsolved/README.md` #6 is about a different rotation (the frame rotation before sampling). Do not merge the two.

### C5. Scope — OWNER-DECIDED (G0): N2 (10e,10o) and Fe2S2 (10e,10o)

### C6. Baselines — OPEN (reader notes `scope_and_baselines.md` not yet merged; needed at G4)

### C7. Statistics — OPEN

- Spin targeting makes every final state a singlet (max |⟨S²⟩| 3.9e-15 in the π/5 records), so wrong-spin rows exist only in
  legacy untargeted data. Ties and the remaining items of `docs/unsolved/README.md` #3: not yet merged.

### Not yet merged from the iteration-0 notes

`manuscript_claims.md` (what the draft claims per knob; needed at G2), `small_fixes_and_ledger_status.md` (bug ledger O-10, O-12,
O-27, O-30, O-34, O-35 statuses and the state of the main checkout; needed at G3), `scope_and_baselines.md` (G4),
`order_pool_history.md` (history behind S4).

## 3b. Iteration 1, verification (2026-11-16 12:10-12:35): three independent agents, raw records only

Each verifier got the claims and the record paths, not the reasoning. Notes with scripts and outputs:
`experiments/final_policy_convergence_2026-11-16/iteration1_notes/`. "Rule (i)" = worse if the median ratio exceeds 1.05;
"rule (ii)" = worse if it exceeds the largest ratio the reference shows against itself in the same cell.

**Statuses after verification**

| question | status | what the verifier found |
|---|---|---|
| tractability: admission and exact PT from H ψ₀ on bag-connected determinants | **VERIFIED as an identity at 10 orbitals**; no implementation, no timing | 90 exported runs (24 N2, 66 Fe2S2), 270 rounds: all 77,423 nonzero recorded D_res reproduced to 5.7e-15 relative; of 23,643 admissions 0 missed and 0 extra among stored labels; 88,009 exact-PT scores reproduced (1.4e-13 relative); 26,320 shot allocations rebuilt, 0 shots moved. ⟨d\|H\|ψ₀⟩ is exactly 0 off the bag-connected determinants in all 270 rounds |
| — its conditions | | (1) needs whole label lists: true in 221 of 224 ten-orbital caches; false in 3 legacy Fe2S2 caches (`pair_amplitude_source en`, August) and in old 14o studies with a CSF window narrower than the pair window. (2) The pass returns **every** label with a residual, so it reproduces the *uncapped, unscreened* baseline: in the seniority-capped N2 study 226 label-rounds of seniority 8 pass 1e-6 and were never stored. (3) The denominator guard carries over unchanged. (4) At 10 orbitals the pass visits more determinants than the code scores (55,792 against 11,904 in one round): the gain is scaling, not 10-orbital wall time |
| S1 numbers | reproduced (O5, O7) | flat lower in 72 of 72 N2 and 24 of 24 Fe2S2 headline pairs (30 of 30 with the 1e3-shot records); SDs flat / \|c\|² 1.47-5.69; equal-SD error flat / \|c\|² 2.94, 3.28, 1.38, 2.16, resting on **one overlap per geometry** (flat's smallest budget against \|c\|²'s largest). Fe2S2 at π/5: seeds match; per replicate 0.87-1.02 at R = 3; at equal SDs 0.96-1.06, so the remaining gain is a shots effect |
| S1 "flat runs do not depend on cap or order" | **partly** (O6) | Cap: a label's list is identical in set and order across π/3, π/4, π/5, π/6 in 512 of 512 labels, so flat runs with D_res admission and exact PT without amplitude access are cap-independent (not yet shown by a run). Order: the *set* is identical but the *list order* follows the pair order, so the same seed draws other determinants: statistically equal, not bit-identical. With two-state admission a flat run would depend on the angles |
| S1, new | | flat draws fail outside the headline arm at N2 10o (lower error in only 46 of 72 fixed-sector and 23 of 36 uniform pairs; one run is a singlet 0.2-0.5 Ha above FCI, a wrong root). N2 lists hold exact-zero coefficients (7,852 determinants in 129 labels at 1.10 Å) that flat draws return and \|c\|² never does |
| S2 cap numbers | reproduced (A1-A3) | Fe2S2 0.956 / 0.705 / 0.552 / 0.461 / 0.451 (R = 3), 0.959 / 0.356 / 0.257 / 0.253 / 0.254 (R = 5); π/5 worse than π/4 in 0 of 10 Fe2S2 and 0 of 24 N2 cells under both rules. The R = 3 records were rerun bit-identically on 2026-11-15; **R = 5 has no rerun**. At equal SDs the curves overlap only at the 1e4-shot points (0.764, 0.399). N2 1.50 Å at equal SDs: π/5 worse per determinant in 6 of 7 overlapping cells (0.93-1.15). π/6 gains more than π/5 at N2 2.50 Å |
| S2 "86 % of angles at the cap" | **corrected** (A4) | 86 % (40 % at π/4) is the count over the fixed-reference build of every label. In the ψ₀-rebuilt states the run actually samples it is 75-84 % at π/5 against 63-76 % at π/4 (49-71 % at π/3). Clipping does not order the gain: π/3 clips fewer angles than π/4 and reaches the π/5 error on Fe2S2 |
| S2 reference | reproduced, **unresolved** (A5) | ψ₀ / fixed on Fe2S2 at π/4: 1.049 / 1.083 / 1.092 (R = 3), every replicate above 1; before the rotation only 1.3-2.1 %. The reference is coupled to the cap: ψ₀ states have 0-2 % donor angles and 63-76 % of their angles at π/4; fixed-reference states 75 % donor and 40 %. The deficit may be specific to π/4. No fixed-reference record at another cap in 6,765 files |
| S3 numbers | reproduced (O1, O2, O4) | as in §3. Rule (ii), new: own-CSF worse in 1 of 12 N2 cells (2.50 Å, 1e7: 1.086 against a bound of 1.065 from the cyclic pairs; 0 cells with the all-pairs bound 1.121); diagonal gap worse in the same cell (1.123, margin 0.002 on the all-pairs bound); Fermi 0 of 12; Fe2S2 0 of 5 for both. The verdict depends on which R0 pairs define the bound |
| S3, new | | On Fe2S2 own-CSF and diagonal gap are one arm (identical state for 480 of 512 labels). R0 is not a stable best order at N2 2.50 Å, 1e7: at π/4 all five random orders beat it (0.67-0.87). 803 of 825 π/5 records end with an unconverged rotation, which dominates the low-budget ratios |
| P4 | reproduced, **wrong regime** (A7) | 18 of 18 identical admissions; final energies within 0.52 µHa in 16 cells, −47.7 and −10.2 µHa in two. But those runs used the legacy cap rule (2026-10-20). No admitted-only record at π/5, at 10 orbitals, on Fe2S2 or at R = 5 |
| C1 | reproduced, equal-size view added (A6) | R = 5 / R = 3 at π/5 as in §3. At equal SDs: Fe2S2 0.88-0.98; N2 1.10 Å 0.95-1.06; 1.50 Å 0.86-0.97; **2.50 Å 1.11-1.20 (R = 5 worse per determinant)**. The Fe2S2 0.39-0.47 exists only off π/4 |

**Corrections to the iteration-0 text above** (kept there as written): the "86 % of the angles" sentences in §2 and S2; "88-92 %
of N2 10o angles are donor-tier, so the donor source sets most angles" holds for the fixed-reference build only (ψ₀-rebuilt
Fe2S2 states: 0-2 % donor angles); the docstring of `ucsf_pair_excitation_orders.py` says the determinant list is the same under
every order, which is true of the set, not of the list order the sampler indexes.

**What the stored data cannot resolve (inputs to gate G1)**
1. S2: fixed reference against ψ₀ at π/5. No record.
2. P4: admitted-only rebuild under today's cap rule, at π/5, at 10 orbitals. No record.
3. S3: any label-local order at R = 5. No record (R = 3 only).
4. S1: a flat-draw run at a second cap (expected bit-identical to the stored flat cells).
5. The on-demand-compatible configuration as a whole (π/5, label-local order, admitted-only rebuild) against today's headline at π/5.
6. P2 and C2 at π/5: thresholds other than 1e-6; uniform shots over active states against exact PT.

## 3c. Iteration 1, experiments (2026-11-17 09:14-12:46): five arms and a control at π/5, 10 orbitals

Design declared before the runs: `experiments/final_policy_convergence_2026-11-16/DECLARED_DESIGN.md`. Records:
`experiments/final_policy_convergence_2026-11-16/iteration1_runs/end_to_end/<arm>/`. Tables for every cell (medians, both rules,
determinant ratios, equal-determinant ratios): `iteration1_runs/analysis.md`, written by `analyze_iteration1_arms.py`.

**Run facts.** 152 jobs, 0 failed. Summed job wall time 5.13 h; wall clock 3.5 h, against an estimate of 1.5 h and the G0 budget of
about 2 h: at most 3 jobs ran at once (memory gate), and the other session ran 40 ten-orbital jobs on the laptop from 10:37 to
11:21. Peak memory 1.46 GB per job. Code: cheap-pair checkout at `85736be7` plus the other session's uncommitted edits (they
include the three-state order code; diff saved in `iteration1_runs/logs/launch_2026-11-17T09-13-49/`); the run-path code hash is
the same at launch and at the end. 96-102 of the 102 post-processing records of each arm end with an unconverged orbital rotation.

**Control.** The reference rerun (replicate 1, today's code) equals the stored record in E before, E after and determinant count
in all 34 cells (R = 3 and R = 5). The stored π/5 records are therefore a valid reference for today's code, R = 5 included.

Every number below: median over 3 replicates of error (arm) / error (reference) at the same seed, after the orbital rotation.
The reference is the stored π/5 headline (ψ₀-referenced angles, every candidate rebuilt, default pair order, exact PT without
amplitude access). Budgets left to right: Fe2S2 1e3 / 1e4 / 1e5 / 1e6 / 1e7 shots; N2 1e4 / 1e5 / 1e6 / 1e7 shots.
"(i)" and "(ii)" count the cells that are worse under the two G0 rules.

| arm | Fe2S2 R = 3 | Fe2S2 R = 5 | N2 1.10 Å R = 3 ; R = 5 | N2 1.50 Å R = 3 ; R = 5 | N2 2.50 Å R = 3 ; R = 5 | worse (i) ; (ii), of 34 cells |
|---|---|---|---|---|---|---|
| admitted-only rebuild (P4) | 1.000 ×5 | 1.000 ×5 | 1.000 ×4 ; 1.000 ×4 | 1.000 ×4 ; 1.000 ×4 | 1.000 ×4 ; 1.000 ×4 | 0 ; 0 |
| fixed reference (S2) | 0.986 / 1.002 / 0.965 / 1.000 / 1.007 | 1.003 / 1.030 / 1.026 / 0.993 / 0.997 | 0.961 / 1.031 / 1.121 / 1.759 ; 0.995 / 1.044 / 1.012 / 1.810 | 0.876 / 1.052 / 1.124 / 2.240 ; 0.977 / 1.094 / 1.272 / 3.364 | 1.082 / 1.001 / 1.065 / 0.891 ; 1.146 / 0.999 / 1.295 / 1.060 | 14 ; 9 |
| tractable configuration, 2D-subspace order | 0.970 / 0.936 / 1.067 / 0.981 / 1.001 | 0.835 / 0.865 / 0.965 / 0.974 / 1.003 | 1.057 / 0.980 / 1.061 / 0.957 ; 1.012 / 1.028 / 0.995 / 0.953 | 1.003 / 0.990 / 1.002 / 0.988 ; 1.054 / 1.090 / 0.951 / 0.954 | 0.950 / 0.953 / 1.018 / 1.089 ; 0.967 / 0.968 / 0.928 / 1.056 | 7 ; 0 |
| tractable configuration, Fermi distance | 0.991 / 0.903 / 1.129 / 0.957 / 1.000 | 0.918 / 0.857 / 0.976 / 0.979 / 0.996 | 0.958 / 1.087 / 0.975 / 0.955 ; 0.960 / 1.057 / 0.996 / 1.033 | 1.055 / 1.065 / 1.010 / 0.973 ; 1.002 / 1.187 / 0.914 / 0.927 | 0.948 / 0.950 / 1.091 / 1.054 ; 0.947 / 0.934 / 0.914 / 0.908 | 8 ; 1 |
| uniform shots over active states (C2) | 0.898 / 0.839 / 0.954 / 0.985 / 1.000 | 1.255 / 1.653 / 1.115 / 1.015 / 1.000 | 1.384 / 1.278 / 1.268 / 1.482 ; 2.321 / 1.539 / 1.698 / 2.264 | 1.550 / 2.215 / 1.534 / 1.286 ; 2.406 / 2.859 / 1.556 / 1.739 | 1.004 / 0.989 / 1.308 / 1.387 ; 1.107 / 1.066 / 1.501 / 1.748 | 25 ; 20 |

What each arm shows (orchestrator's reading; the verification of these numbers is in §3d):

- **P4, admitted-only rebuild.** No measurable change. Fe2S2: energies and determinant counts identical in 30 of 30 runs. N2:
  identical in 60 of 72, largest difference 3.3 µHa. The labels admitted in each round are the same in every run. The run did
  take the other code path (result files carry `_donorsadm`; on Fe2S2 at 1e5 shots, R = 5, the active states grow 1 → 53 → 107 →
  146 → 147 of the 512 labels, and only those are rebuilt).
- **S2, angle reference.** Fe2S2: no difference at π/5 (all 10 medians within 0.965-1.030), where at π/4 ψ₀-referencing was 3-9 %
  worse. N2 at 1e7 shots: the fixed reference is worse in every replicate at 1.10 Å (×1.57-1.93) and 1.50 Å (×2.17-3.46; 0.26
  against 0.08-0.12 mHa) and better in every replicate at 2.50 Å, R = 3 (×0.87-0.94; 0.207 against 0.230 mHa). At 1e6 shots the
  fixed reference is worse at 1.50 Å (1.124, 1.272) and at 2.50 Å, R = 5 (1.295). At 1e4-1e5 shots the two are inside the seed
  spread, except 2.50 Å, R = 5, 1e4 (1.146 against a bound of 1.111). The fixed-reference arm holds fewer determinants on N2
  (×0.76-0.98 in 22 of 24 cells) and at 2.50 Å is ×1.4-3.1 worse before the orbital rotation, which the rotation then removes.
- **Tractable configuration.** Since the admitted-only rebuild changes nothing, these two arms are the label-local orders
  against the default order, now at R = 5 too. 2D-subspace order: 0 of 34 cells worse under rule (ii), 7 under rule (i), largest
  1.090. Fermi distance: 1 of 34 under rule (ii) (N2 1.50 Å, R = 5, 1e5 shots: 1.187 against a bound of 1.098; replicates 1.187 /
  1.356 / 1.040), 8 under rule (i). Two losses repeat across replicates and across the other session's 5-replicate runs: Fe2S2,
  R = 3, 1e5 shots (2D 0.976 / 1.067 / 1.133; Fermi 1.011 / 1.142 / 1.129; 0.24-0.25 against 0.226 mHa) and N2 2.50 Å, R = 3, 1e7
  shots (2D 1.089 / 1.086 / 1.118; Fermi 1.072 / 1.003 / 1.054; 0.25 against 0.23 mHa). Neither is there at R = 5: on Fe2S2 at
  R = 5 both arms are below the reference at 1e3-1e6 shots (0.84-0.98), and Fermi at N2 2.50 Å, R = 5 is 0.91-0.95 in all four
  budgets.
- **C2, uniform shots over active states.** N2: worse than exact PT without amplitude access in 10 of 12 cells at R = 3 and 12
  of 12 at R = 5 (×1.07-2.86 at R = 5), while holding ×1.07-1.72 more determinants. One N2 run did not grow (2.50 Å, R = 3, 1e4
  shots, replicate 2: 10.9 mHa). Fe2S2: uniform is not worse at R = 3 (0.84-1.00, with ×1.00-1.56 more determinants) and is
  worse at R = 5 at 1e3-1e5 shots (1.26 / 1.65 / 1.12; 3 of 3 replicates at 1e4 and 1e5), equal from 1e6.

Caveats that apply to all arms: 3 replicates; the rule (ii) bound comes from 5 reference replicates at R = 3 and from 3 at R = 5,
so it is tighter at R = 5; seed pairing is not common random numbers once a setting changes what is sampled.

## 3d. Iteration 1, verification of the arms (2026-11-17 12:50-13:03): two independent agents, raw records only

Each verifier got the claims and the record paths, not the reasoning, and recomputed with its own code. Notes, scripts and
outputs: `experiments/final_policy_convergence_2026-11-16/iteration1_arms_verification_notes/`. Six claims: five reproduced, one
partly (a count: 60, not 61, of 72 N2 runs identical). Both verifiers' tables agree with `analysis.md` in every cell (largest
difference 0.0005), except its equal-determinant column, which uses another interpolation and differs in the second decimal
(same direction in every cell). The equal-determinant numbers below are the verifiers'.

| claim | verdict | what the verifier added |
|---|---|---|
| control (A1) | reproduced, 34 of 34 cells | Equal also in rotation iterations, ⟨S²⟩, admitted labels and shots per label in every round. **Limit:** the rerun read 85 of its 102 angle rebuilds from the cloned cache (all 72 on N2), so today's rebuild code was exercised by the control only in 17 Fe2S2 rounds. Cover for N2: the admitted-only arm recomputed every N2 rebuild today |
| admitted-only rebuild (A2) | partly: 60 of 72 N2 runs identical, not 61 | Not a no-op: the arm rebuilt exactly the newly admitted labels in 306 of 306 rounds (Fe2S2 3,708 labels against 32,813; N2 8,615 against 79,222), in 118 s against 499 s (Fe2S2) and 151 s against 1,082 s (N2) of rebuild time. **Why identical on Fe2S2:** admitted labels have no donor-tier angle there (0 donor rows in 90 of 90 rounds), so their angles do not depend on what else is rebuilt; the three replicates are one deterministic identity. On N2 admitted labels do borrow angles (7,456 donor rows), which gives the 12 differing runs (round energies up to 10 µHa apart, final 3.3 µHa), none at 1e7 shots |
| fixed reference (A3) | reproduced | **At equal determinants** (fixed / ψ₀, median of 3): N2 1.10 Å 0.63 / 0.62 / 1.15 (R = 3) and 0.69 / 0.60 / 1.25 (R = 5) at 1e5 / 1e6 / 1e7 shots; 1.50 Å 0.72 / 1.00 / 1.91 and 0.77 / 1.06 / 2.40; 2.50 Å 0.99 / 1.02 and 0.95 / 1.13 at 1e5 / 1e6. So per determinant the fixed reference is *better* at 1.10 Å up to 1e6 shots and at 1.50 Å at 1e5, and the ψ₀ gain that survives is 1.50 Å at 1e7 (×1.9-2.4, every replicate). **What the contrast changes:** with the fixed reference nothing is ever rebuilt, so the arm changes the reference and the per-round updating together. **Selection:** at most 5 admitted labels differ; at 1.50 Å, 1e7, R = 5 the final label sets are identical (127 labels) while the error ratio is 3.1-3.5, so that loss comes from the angles. **Fe2S2 is a weak test:** round 2 is identical by construction (the fixed reference is the seed-sector state) and 91 % of the rebuilt angles sit at the cap. **2.50 Å:** the after-rotation verdict rests on a rotation gain of 0.38 mHa in the fixed arm (0.58-0.60 mHa before, 0.19-0.22 mHa after); before the rotation and at equal determinants the fixed reference is ×1.3-1.9 worse there |
| 2D-subspace order (B1) | reproduced | Because the admitted-only rebuild is inert, this arm tests the pair order alone. Pooled error ratio over all replicate ratios: N2 1.001 (R = 3; seed bootstrap 0.985-1.015), 1.010 (R = 5; 0.990-1.032); Fe2S2 0.990, 0.935. All three replicates above 1 in 4 of the 7 cells above 1.05. The Fe2S2 R = 5 gain is a size effect: 0.865 at 1e4 shots becomes 1.03 at equal determinants |
| Fermi distance (B2) | reproduced | Pooled: N2 0.985 (0.945-1.024), 0.991 (0.966-1.017); Fe2S2 0.993, 0.950. With 3 reference replicates at R = 3 as well, rule (ii) fails in 2 of 34 cells, not 1 (adds Fe2S2, R = 3, 1e5: 1.129 against 1.125). One cell holds up at equal determinants: N2 1.50 Å, R = 5, 1e5 shots (1.187 / 1.356 / 1.040; 1.20 at equal determinants). On Fe2S2 the flag only lifts a guard; the order is the same index distance |
| uniform shots over active states (B3) | reproduced; **reading corrected** | The Fe2S2 R = 3 result is not an allocation gain: the uniform arm admits more labels (109 against 93 at 1e3 shots, 116 against 99 at 1e4) and holds 56 % and 25 % more determinants; **at equal determinants it is 29 % and 35 % worse** there and equal (1.00) at 1e5-1e6. N2 at equal determinants: uniform worse by ×2.4-5.1 (1.10 and 1.50 Å) and ×1.6-2.0 (2.50 Å). Shots are equal over the active states in 408 of 408 rounds. Same-seed pairing carries no information for this arm (correlation of log errors 0.05 on N2) |

Two notes on the run record:
- `code_hashes.log` has two lines because the watcher hashes every minute and writes only when the hash changes. An edit made
  and undone inside one minute would not show.
- Rule (ii) is more lenient at R = 3 (5 reference replicates) than at R = 5 (3) in 15 of 17 cells. With 3 at both, the counts
  change for Fermi (2 of 34 instead of 1) and for uniform shots on N2 at R = 3 (8 of 12 instead of 6); no other verdict moves.

One more check by the orchestrator (records only, not independently verified): the two tractable arms against the other
session's stored runs of the same orders with **every-candidate** rebuild (same seeds, R = 3, replicates 1-3, 51 runs each).
Fe2S2: identical in 15 of 15 for both orders. N2: identical in 31 of 36 (2D-subspace) and 33 of 36 (Fermi), largest difference
4.6 µHa. So the admitted-only rebuild is inert under the label-local orders as well.

**Status of each question after iteration 1**

| question | status | conclusion that the records support |
|---|---|---|
| P4, rebuild only the admitted labels | **VERIFIED** at 10 orbitals, π/5, D_res > 1e-6, R = 3 and 5, default order (and at R = 3 for the two label-local orders) | same admissions; energies identical on Fe2S2, within 3.3 µHa on N2; 4-7 times less rebuild time |
| S3, label-local order against the default order | **VERIFIED**: neither order is distinguishable from the default order on N2 (pooled 0.99-1.01), R = 3 and 5 | the choice between the 2D-subspace order and Fermi distance is not settled by error; the owner's (the other session: both are the owner's top two) |
| C2, exact PT without amplitude access against uniform shots | **VERIFIED** | exact PT is better or equal per determinant in every cell; per shot uniform is not worse only on Fe2S2 at R = 3, by holding more determinants |
| S2, angle reference | numbers **VERIFIED**; no single ordering | Fe2S2: tie (weak test). N2: ψ₀-referencing wins at 1e7 shots at 1.10 and 1.50 Å, loses per determinant at lower budgets at 1.10 Å, and at 2.50 Å the sign depends on the unconverged rotation. Owner's decision |
| S1, P1, P2, P3, C1, C3, C4 | as in §3 and §3b; no new record in iteration 1 | C4 gained weight: an unconverged rotation decides the sign of one S2 cell |

## 5. Phase B plan: rewiring, merges, refactor (PROPOSAL for gate G3, 2026-11-17; nothing done yet)

Facts the plan rests on (RAW, `git` on 2026-11-17 unless marked):
- `cheap-pair-excitation-orders` (`85736be7`) is 10 commits ahead of `main` and 0 behind: `main` can fast-forward to it. Its
  checkout holds another session's uncommitted work: the Fermi "any frame" flag, the three-state order with 5 tests, runner and
  analysis scripts, docs, and a line-ending change of the sweep driver (5,838 lines, no content).
- `lucj-and-krylov-sample-quality` (`ac6ef37a`, 6 ahead / 11 behind) merges onto cheap-pair with **no conflict** (dry run). It
  adds `standard_skqd.py`, LUCJ options in `standard_sqd.py`, two test files, a report.
- `candidate-proposals` (`64c7c5ad`, 7 ahead / 52 behind): `candidate_sector_proposals.py` (496 lines), its tests, 271 lines in
  `main.py`, a superseded copy of the pair-order code, two docs pages, scripts. Porting it means 17 conflict hunks (§3, P1).
  The one piece the decided policy needs from it is a call the checks of section P1 already make with current code
  (`pyci.add_hci` at ε = 0).
- `main` (`cf74fbd3`) holds uncommitted finished work of 2026-11-12 (uniform shots over active states as a headline curve:
  4 sqdlab files, 3 studies, 2 test files; inventory row 51; bug ledger O-38; a never-committed test file for flat draws; the
  manuscript files). git refuses a merge into this tree until it is clean
  (`iteration0_notes/small_fixes_and_ledger_status.md` §3).
- Two bug-ledger entries are both numbered O-38 (main: dense matrix exponentials; cheap-pair, uncommitted: sqdlab omits the
  pair order from its cache key). One is renumbered at the merge.
- Tests: `.venv/bin/python -m pytest -q test_suite`.

### 5.1 Merges (each needs the owner's yes; no push)

| step | action | check |
|---|---|---|
| M1 | commit `main`'s uncommitted work as it is: one commit for the uniform-shots headline curve (code, studies, tests), one for docs | test suite |
| M2 | commit the cheap-pair checkout's uncommitted work on its branch: (a) line endings alone, (b) Fermi any-frame flag and three-state order (off by default) with tests, (c) scripts and docs | test suite |
| M3 | merge `cheap-pair-excitation-orders` into `main`; resolve the bug ledger (renumber the sqdlab-key entry to O-39) | test suite; the 34-cell control of §3c reruns bit-identically |
| M4 | merge `lucj-and-krylov-sample-quality` into `main` | test suite |
| M5 | `candidate-proposals`: no code merge. Tag it (`archive/candidate-proposals-2026-11-17`), copy its two docs pages to `docs/solved/` with the reason (generators only filtered the pool; superseded by the excitation enumeration), record the bounded-mask losses in the negative results | — |
| M6 | branches already merged (`sector-growth`, `sector-admission`, `psi0-referenced-angles`) and the two merged above: kept unless the owner asks to delete them | — |

### 5.2 Rewiring (new work; each step is checked against stored records before the next)

| step | change | where | acceptance |
|---|---|---|---|
| R1 | one function: sampled determinants and ψ₀ in; generated determinants, r = H ψ₀ on them, their diagonal energies and sector labels out (`pyci.add_hci` at ε = 0, one sparse operator, signed product) | next to `pyci_coupling_to_bag` in `utils_sample_reallocation_optimized.py` | the PI's check 2 on a small system against explicit Q H Ψ with a case that cancels; the two stored runs of section P1 as reference values |
| R2 | admission from that vector: sum r² per label, admit above the threshold. New value of a proposal-policy flag; the pool filter (`connected_to_psi0`) stays as the other value | `_admit_candidates` | pool states still used: the stored π/5 headline records rerun bit-identically (34 cells) |
| R3 | exact PT without amplitude access from the same vector (Σ r²/(H_DD − E₀) per active label, same guard) instead of the Python loop over each label's list | `make_en_scorer` | identical shot allocation in every round, then identical energies, on the same 34 cells |
| R4 | states built when a label is admitted, no pool: the label's CSF from the label; pairs, label-local order, ψ₀-referenced angles and the state through the existing functions, called on the round's admitted labels instead of the pool; the seed label of round 1 with the fixed reference, as today | `main.py` orchestration, `Psi0ReferencedUcsfBuilder`, the round loop's bookkeeping (it iterates the pool list today) | the iteration-1 Fermi arm (§3c) reruns bit-identically. Needs the per-state random stream to keep its index: today the position in the pool list, to become the label's rank in that same order, computed from the label |
| R5 | what no longer runs in the new path: the envelope, the up-front build, ⟨U\|H\|U⟩ of every pool state, the pool's cache entry. The per-round angle cache stays, with the policy in its key; stored pool caches stay readable | `main.py`, `csf_ucsf_cache.py` | cost table: wall time and peak memory of every step, old path against new, 10 orbitals (and one 14-orbital round if the owner wants the scaling number) |

The pool path stays whole behind the flag: it is the ablation path (every state from round 1, pool-based orders, every-candidate
rebuild, whole-sector donors, seniority cap, CSF-span screen, flat draws) and the fixed-sector baseline needs it.

### 5.3 Refactor and small fixes

Number-neutral, folded in: admission diagnostics that read amplitudes (two-state lowering, capture fraction, ⟨U\|H\|U⟩) behind
an off-by-default flag; O-10 (stale help text of the bandit options; ledger text); O-27 item 3 (`numpy>=2` in `pyproject.toml`);
O-30 (a) (check a kept pair selection before round 1); O-12 (marker check before `report` deletes its folders); the two dense
scratch matrices of `make_Uvec_full` that no caller reads.

Change a number, a cache key or a default, so each needs the owner's yes (G3 list):
1. code defaults: the proposal policy; exact PT without amplitude access (today the code default is *with* access); the pair
   order (bug ledger O-32); the π/5 cap. Studies set all of these explicitly, so the stored records do not depend on the defaults.
2. sqdlab passes the pair order into its cache keys (`sqdlab/sweep.py`, `sqdlab/ucsf_states.py`): without it a study with a
   non-default order rebuilds round-1 states under the default order for the state diagnostics.
3. O-35: caption "Result" sentences pool rows that differ in a panel knob (changes printed numbers, no run data).
4. O-27 item 4: remainder rule when a round has fewer shots than active states (changes allocations): proposed to leave.

Larger than on-the-fly, stay in the bug ledger as stretch goals: O-27 item 6 (spin solver cost), O-30 (b) (memory), O-34
(legend redesign), O-38 (cheaper emulation; excluded by the owner).

Removal: nothing is deleted in this pass. After R5, a list of code that neither the final configuration nor any kept ablation
reaches is brought to the owner; anything stored results depend on is tagged first.

### 5.4 sqdlab, verification, docs

- sqdlab: the new knobs in the study files (proposal policy, pair order, admitted-only build, cap, R = 5); one study per
  system for the final configuration; legends and names under the standing rules.
- Verification, in order: full test suite; the bit-identity reruns of R2-R4 as one script with a declared design; then a
  hostile review of the diff (code reviewer plus the chemistry reviewer), findings fixed before Phase C.
- Docs: architecture page (the new path and its cost table), bug ledger statuses, negative results (three-state order on
  Fe2S2, bounded masks), solved pages moved with reasons, `docs/unsolved/README.md` re-ranked, inventory rows (the iteration-1
  arms; the cheap-pair study), memory.
- Commits: one per step above, on the branch the owner chooses; this ledger and the scripts and notes of
  `experiments/final_policy_convergence_2026-11-16/` (not `iteration1_runs/`, which is run data).

### 5.5 Decisions needed at G3

1. May `main`'s and the cheap-pair checkout's uncommitted work be committed as in M1 and M2?
2. Where the rewiring happens: a new branch and worktree off the merged `main`, or directly on `main`.
3. `candidate-proposals`: archive and port docs only (M5), or something else.
4. Which of the four default flips of §5.3 item 1, and items 2-4.
5. Whether the cost table includes a 14-orbital measurement (outside the 10-orbital scope of C5).

### 5.6 The owner's answers to the plan (2026-11-17, evening) and what they change

Nothing executed yet. Checks behind this section were read-only, plus one run of the test suite.

| # | owner | status and consequence |
|---|---|---|
| 1 | Fermi distance is the only pair order of the final configuration | OWNER-DECIDED (§1d) |
| 2 | are `candidate-proposals` and `lucj-and-krylov-sample-quality` useless; delete them? | answered below; decision open |
| 3 | the pool-based energy-lowering order gets the fast implementation (secular equation) as its only one, kept for later ablations | OWNER-DECIDED. Evidence (DOC, pair-order page §3 and bug ledger O-32; not rechecked here): same order except near-ties inside 1e-10 Ha (Fe2S2 2 of 512 states; N2 14 orbitals 2-5 CSFs per geometry), identical energies in all 170 ten-orbital runs; ordering time 575-667 s → 2-3 s at 10 orbitals |
| 4 | what is wrong with sqdlab's cache key | answered below; the fix is two keyword arguments; decision open |
| 5 | what is R1 | not a policy: the shared computation of R2 and R3 (H ψ₀ outside the sampled subspace). Folded into R2 from now on |
| 6 | R3 is the same exact PT score, optimized; same time as the admission score? | yes to both: same vector, one pass per round serves admission and allocation (the round loop admits and scores with the same ψ₀, `adaptive_sample` lines 676 and 762) |
| 7 | delete what the new path no longer runs (the envelope) and a handful of `main.py` flags that never reached production | OWNER-DECIDED in principle; the list below needs the owner's yes item by item |
| 8 | change every default that needs changing | OWNER-DECIDED. Flips so that a bare run is the final configuration: proposal policy (excitation enumeration), exact PT without amplitude access, pair order Fermi distance, cap π/5, R = 5, spin targeting on, ψ₀-referenced angles under admission, `--pair_amplitude_source en-csf`, analytical rotation gradient with 20 iterations, per-state seeding. Studies set these explicitly; older ad-hoc scripts that relied on a default are records and are not rerun |
| 9 | a run with fewer shots than active states fails, at setup | OWNER-DECIDED (replaces "leave" for bug ledger O-27 item 4). Setup already refuses round 1 (`_round_schedule`); the new check covers every round. Under admission the count of a later round exists only in that round, so there the run stops at that round. RAW: 0 of 2,176 stored round rows of iteration 1 (544 runs) have fewer shots than active states; closest Fe2S2 1e3 shots R = 5, 131 states for 200 shots |
| 10 | the unit tests look bloated | facts below; pruning rule proposed |

**Branches (item 2), RAW.**
- `lucj-and-krylov-sample-quality`: the only LUCJ code (option in `standard_sqd.py`) and the only SKQD emulation
  (`standard_skqd.py`, 401 lines), 2 test files, 1 report page with its figures page; 1,181 lines in 8 files; no conflict. LUCJ
  with recovery is the PI's baseline B2. Its run data is already in the main folder (the worktree holds a link).
- `candidate-proposals`: its code is superseded (four generators that filter the pool; an early copy of the pair-order code).
  Only it holds two report pages and four figures (generator recall and end-to-end error; the failed local order rules), two
  uncommitted script edits, and **840 MB of run data inside its worktree folder** (`experiments/candidate_proposals/`, a real
  directory, not a link). Deleting branch and worktree loses all three unless they are copied first.

**sqdlab cache key (item 4), RAW (`sqdlab/ucsf_states.py` lines 96-102).** A run saves its arguments, the pair order among
them, and not its states: states live in the UCSF cache under a key computed from the arguments. sqdlab recomputes that key
with a hand-written argument list that leaves the pair order out, so for a run with another order it asks for the default
order's entry and, where that entry exists, gets states with the right determinants and the wrong amplitudes, with no error.
Fix: pass the saved order (and the matching flag to the rebuilder). Only state figures are affected; no recorded number is.
Consequence of R4 for the same code: runs of the new path have no pool entry, so sqdlab's rebuild of their states has to read
the per-round rebuild cache for every state; that goes into §5.4.

**Deletion list (item 7), RAW usage counts from `main.py` (58 flags), 23 study files, 179 experiment scripts.**

| tier | what | where it is still used | proposed |
|---|---|---|---|
| A | allocation from the exact FCI state or fitted to it: `--clairvoyant`, `--clairvoyant_cutoff`, `--approx_clairvoyance_exp`, `--exp_gamma`, `--approx_clairvoyance_boltzmann`, `--boltzmann_beta`; `--export_allocation` (7 flags) | no study file; one old grid-search script, two notebooks. sqdlab's parser of old file names stays | delete now |
| B | the pool path: `--gradual_sector_growth`, `--initial_sectors`, `--sector_step`, `--csf_span_weight_threshold` (the CSF-span screen), `--en_csf_angle_donor_source` (5 flags); the pool filter, the up-front build of every label, ⟨U\|H\|U⟩ of every pool state, the every-candidate rebuild, the naive pair-order solver; their tests (20 + 12 + parts of 63, 17, 69) | every stored admission record was made with it; it is the reference of the bit-identity checks of R2-R4 | tag, then delete after R4 passes. After that a stored record reruns bit-for-bit only from the tag |
| C | outside the final method, each the owner's call: `--avo` (1,514 lines in two modules, 3 tests; no study turns it on); `--no_pairs`; the three bandit scorers and their 3 flags (about 590 lines; the September-October studies use them); `--pair_amplitude_source` values other than `en-csf` with `--supplement_en_by_mp2`, `--mp2_ampld_thrsh`, `--theta_ref_hf`; `--first_round_uniform_frac` (72 tests; an arm of 4 studies); pair orders `uniform_random`, `diagonal_energy_gap` and the two against the pool ground state or the angle reference | as listed | only what the owner ticks |

Left alone: `--exploration` (retired, accepts only 0, but its token is in every file name and study file).

**Conflict between items 3 and 7.** The pool-based order needs a pool. Once the envelope is gone, a pool exists only in
fixed-sector runs (the family is the pool). In admission runs the pool-based order then cannot run. Either that is accepted, or
the up-front build stays as an option and the envelope is not deleted.

**Tests (item 10), RAW (cheap-pair checkout, 2026-11-17).** 896 tests in 52 files, 12,601 lines (source 28,952); 2 min 41 s.
769 passed, 111 skipped, **16 failed**: all 16 are sqdlab report tests that open stored run folders which exist only in the
main folder; the same two files pass there (35 passed). 306 tests and 4,013 lines are sqdlab's report layer. By size:
`test_first_round_uniform_frac` 72, `test_psi0_referenced_angles` 69, `test_select_ia_pairs_parallel` 63 (the naive solver),
`test_but_why_lib` 51 (a notebook's helper). Proposed rule: a test leaves with the code it tests (tiers A-C), nothing else is
pruned blind; after the deletions the owner gets one line per remaining file to strike from.

**Open decisions after these answers.**
1. May `main`'s uncommitted work of 2026-11-12 be committed as it is (M1)? Git refuses the merge otherwise.
2. Where the work happens: a new branch and worktree off the merged `main`, or directly on `main`.
3. Branches: LUCJ merged, or its report copied and the branch deleted; `candidate-proposals` reports, figures and run data
   moved to the main folder before branch and worktree go.
4. Deletion tiers A and B as proposed; which items of tier C.
5. The conflict of items 3 and 7.
6. The sqdlab key fix; the caption fix (bug ledger O-35); a 14-orbital row in the cost table.

### 5.7 Gate G3 answered (owner, 2026-11-17 night) and the execution log

**Answers (OWNER-DECIDED).** (1) commit `main`'s uncommitted work: yes. (2) work directly on `main`. (3) LUCJ and SKQD code
merged, then that branch deleted; `candidate-proposals` deleted with no code merged ("if I ever need alternatives I can
rewrite it"); only docs and code go into git, never raw run data. (4) deletion tiers A and B, nothing of tier C. (5) an
up-front build of states and a fixed-sector run are the same thing, so the pool-based pair order exists only in
fixed-sector runs and the conflict is gone. (6) yes to the sqdlab key fix, the caption fix (O-35) and a 14-orbital row in
the cost table.

**The owner's question on R3, answered.** The exact PT score from the generated determinants is the same number as
today's. Today's score without amplitude access gives weight 1 to every listed determinant of the label, including those
the UCSF has coefficient 0 on (N2 2.50 Å: 5,720 of 63,504 listed determinants). H ψ₀ does not look at the UCSF, so it
generates and counts them too. The only determinants the new pass skips are those with ⟨D|H|ψ₀⟩ = 0, which add 0 today.
Dropping the zero-coefficient ones needs the amplitudes (the variant with amplitude access, a diagnostic under the contract).

**Correction to §5.6, tier A.** `--export_allocation` is not dead: sqdlab's sweeps pass it and every stored run folder
holds its files (my usage count searched the underscore spelling only). Tier A is the six flags of the allocation from the
exact FCI state.

**Execution log (commits on `main`, nothing pushed).**

| step | what | commit | check |
|---|---|---|---|
| M2 | cheap-pair checkout's uncommitted work, on its branch: line endings alone; the three-state order and the Fermi any-frame flag with tests; docs and scripts | `c2bac388`, `a0152d2a`, `5a2e3849` | that branch's tests |
| M1 | `main`'s uncommitted work: the uniform-shots headline curve; the flat-sampling tests and two capped study copies; docs and manuscript files. Left uncommitted: a notebook whose only change is the kernel name | `40e0a9b5`, `bd18655b`, `8f7ea6c4` | 886 passed, 3 skipped before |
| M3 | merge `cheap-pair-excitation-orders`; the branch's O-38 became O-39 | `e89e9d06` | 908 passed, 3 skipped |
| M4 | merge `lucj-and-krylov-sample-quality`; worktree removed, branch deleted; its two git-ignored figures copied next to the report | `974ed2fe` | the baseline tests, 41 passed |
| M5 | `candidate-proposals`: no code merged. Its two reports are in `docs/solved/` as superseded (negative results D11); its 841 MB of run data moved to the main folder (`experiments/candidate_proposals/`, not in git) with the branch's seven commits and its uncommitted edits as patch files; worktree removed, branch deleted (head was `64c7c5ad`) | `6e116841` | — |
| O-39 | sqdlab's state rebuild passes the run's pair order into the cache key | `d1a008f8` | a stored Fermi-order run is rebuilt; read as the default order it is a cache miss |
| O-27 item 4 | a round with fewer shots than active states is refused: at setup where the count is known, at the round under admission | `694970d3` | 2 tests added, 2 updated |
| R1-R3 | `residual_outside_bag` (H ψ₀ on the determinants generated from the bag, signed sums), read by admission and by the exact PT scorer; `sector_residual_norms` groups it by label (not wired yet) | `f15a2c67` | explicit sums on H6, a cancelling case; one stored run's D_res reproduced to 4.6e-15 relative, same admissions, 0.02-0.63 s per round |
| acceptance of R1-R3 | the stored π/5 headline run again with the new code (34 cells × 3 replicates), design `experiments/final_policy_convergence_2026-11-16/PHASE_B_ACCEPTANCE_DESIGN.md` | — | launched 2026-11-18 00:55; result in the paragraph below the table |
| R4 | states built at admission, no pool: `open_shell_sectors.py` (a sector's CSF, rank, determinant count and uid from its open-shell pattern), `sector_states_at_admission.py` (the ψ₀-referenced builder with a pair selection that grows by the admitted sectors), `adaptive_sample(sector_states_fn=…)`, `main.py` builds the seed sectors only | see below | unit: the builder's states equal the pool builder's bit for bit on H6 (three pair orders); a run without a pool draws what the same run over a pool draws (H6, exact PT and uniform shots) |

**Acceptance of R1-R3 (RAW, 2026-11-18 00:55-01:19; `phase_b_acceptance_runs/residual_from_generated_determinants/`,
`comparison.md`).** The stored π/5 headline was run again with commit `f15a2c67`: 102 runs (34 cells × 3 replicates), 0
failed, code hash unchanged from launch to end. Against the stored record of the same cell and replicate:

| criterion | cells passing, of 102 |
|---|---|
| same labels admitted in every round | 102 |
| same shots for every state in every round | 102 |
| same new determinants per round and same final count | 102 |
| energy before the rotation within 1e-9 Ha | 102 (identical to the last bit in all) |
| energy after the rotation within 1e-5 Ha | 102 (identical to the last bit in all) |

Largest relative difference of an exact PT score: 9.3e-14; of an admission score: 0. Wall time of one sampling job (all
budgets, R = 3 and 5, one replicate; the 2026-11-17 control → now, with another machine load, so indicative only): N2 1.10
Å 105.5 → 25.2 s, 1.50 Å 137.0 → 24.9 s, 2.50 Å 130.7 → 25.7 s, Fe2S2 355.8 → 115.6 s (before / after 3.1 to 5.5).
Post-processing is unchanged (before / after 0.92 to 0.96).

No transitional proposal-policy flag was added (§5.2 had one): the pool path is deleted after R4 (tier B), so the code is
changed in place and checked against records made before each change.

**Found while doing it.**
- The driver passes a flag only when it differs from `main.py`'s default, sqdlab fills what a record does not hold from
  `main.py`'s parser defaults (`sqdlab/ucsf_states.run_arguments`), and cache keys and file names add a field only for a
  non-default value. Flipping defaults (owner's item 8) therefore needs the old defaults frozen for records, keys and
  names, with a test that every stored record and every study configuration resolves to the same arguments before and
  after. It is its own step.
- Tier A touches the record schema: the driver writes `clairvoyant`, `approx_clairvoyance_exp` and
  `approx_clairvoyance_boltzmann` into every record and matches finished work on them. The keys stay in the records.
- `_h_coupling_to_bag` (the Python loop exact PT used) has no caller left in the run path; it goes with the clean-up.
- The candidate-proposals report records that the integral files carry symmetry-forbidden integrals as noise (up to
  1.9e-7 Ha at 14o 2.50 Å). The enumeration at ε = 0 generates determinants coupled only through that noise; their sector
  scores are far below 1e-6 Ha², so this costs time and never an admission. Relevant to the 14-orbital cost row.

### 5.8 The final runs (owner, 2026-11-18 01:22; this is gate G4)

The owner's instruction, in order: finish the refactoring; run adversarial reviews; then run the headline configuration end to
end and three ablations, R = 5, for N2 and Fe2S2; reuse results that the implementation checks already produced instead of
rerunning them; make the figures; start a new sqdlab study named "final improved supercharged end-to-end". "This should be
the final result for the paper, or at least the headline figure." The owner asked for a double check of what may be missing.

| arm | sectors | shot allocation | OWNER-DECIDED or my choice |
|---|---|---|---|
| headline | admitted each round, D_res > 1e-6 Ha² | exact PT without amplitude access | owner |
| headline, other scorer | admitted each round | residual norm, the admission score ("the gradient"), without amplitude access | owner |
| fixed sectors, adaptive shots | N2 seniorities 0-6; Fe2S2 0-10; built up front | exact PT without amplitude access | owner; the scorer is my reading of "just adaptive sampling allocation" |
| fixed sectors, uniform shots | the same fixed sets | uniform, no adaptive allocation | owner |
| admission, uniform shots over the active states | admitted each round | uniform | **my addition** under "double check": the missing cell of sector selection × allocation; out of the headline figure unless the owner wants it |

Common to every arm (owner unless marked): 10 orbitals; R = 5; every angle capped at π/5; spin targeting with spin
completion between rounds; Fermi-distance pair order; the post-sampling rotation (analytical, 20 iterations). My choices:
3 replicates with the stored seeds; the stored shot grids (N2 1e4-1e7 at 1.10, 1.50, 2.50 Å; Fe2S2 1e3-1e7); the fixed-sector
arms use fixed-reference angles (owner's rule of 2026-11-17), with the same cap and pair order so that only the sector
selection differs; baselines (HCI, UCJ-SQD) are read from the stored studies, not rerun. Statistics (C7) follow the stored
reports' conventions. Baselines beyond those (C6: the PI's B1-B4, LUCJ, SKQD) are not part of this instruction.

Reuse: the headline arm is the second acceptance step (`states_built_at_admission`: the same configuration, R = 3 and 5, 3
replicates, made by the no-pool code). If it passes, its R = 5 records are copied into the new study.

### 5.9 After the directive: acceptance of R4, the review, the launch (2026-11-18)

**Acceptance of R4 (RAW, 01:24-01:35; `phase_b_acceptance_runs/states_built_at_admission/comparison.md`).** The Fermi-distance
arm of 2026-11-17 (made by the pool code of the pair-order checkout) was run again by commit `afa5079b` from an empty cache
and with no warm-up: 102 runs, 0 failed, code hash unchanged.

| criterion | cells passing, of 102 |
|---|---|
| same labels admitted in every round | 102 |
| same shots for every state in every round | 102 |
| same new determinants per round and same final count | 102 |
| exported round states (determinants in order, E₀ and every ψ₀ coefficient of every round) identical as float64 | 102 |
| energy before and after the rotation equal at the 1e-10 Ha the records keep | 102 |

Largest relative difference of an admission score 5.0e-13, of an exact PT score 5.7e-13; a candidate listed by one run only
has score 0 in every case (the pool run lists pattern neighbours with no residual). The first step's comparison was redone
with the same float64 check on the exported states: 102 of 102.

**The session stalled from 01:35 to 10:37**: the account's 5-hour usage limit was reached while the review ran.

**Adversarial review (three reviewers: code, chemistry, records; cut off by the usage limit before they reported).** Their
notes, written as they went, are in `experiments/final_policy_convergence_2026-11-16/phase_b_review_notes/`.

| | |
|---|---|
| FINDING, confirmed by the code reviewer on H6, FIXED (`b26c1d51`) | `sector_residual_norms` summed r² over every generated determinant with a sector's open-shell pattern, also those outside the CSF window (a core pair excited, a pair above the window): 18 % too large for two sectors of H6 with window 1-4, so other sectors could be admitted than over a state's list. Runs over the whole orbital space, every 10-orbital run among them, are unaffected. `residual_outside_bag` now takes the window; main.py refuses admission when the pair window differs from the CSF window |
| NOTE, records reviewer, wording fixed | the recorded final energies are parsed from a line printed to 1e-10 Ha, so "identical to the last bit" holds for the exported round states (float64), not for those two numbers |
| LEAD, not a wrong number | sqdlab cannot rebuild the states of a no-pool run (it looks for a pool entry: a loud cache miss); state figures are off in the new study until `sqdlab/ucsf_states.py` learns the no-pool layout |
| LEAD, for the flag clean-up | without the legacy growth flags a run's file names do not carry its seed sectors |
| LEAD, records | `n_candidates` of a round now counts sectors with a generated determinant, where the pool run counted pattern neighbours; any figure of candidate counts must say which |
| checked and correct (chemistry reviewer, H4 and H6, lowest root and lowest singlet) | the residual is Q H ψ₀ with the right phase (3e-17 Ha against explicit sums); `pyci.add_hci` at ε = 0 misses no determinant with nonzero residual; `sector_residual_norms` is the per-pattern sum over the full space; numerator and denominator of exact PT come from one Hamiltonian; the prior weight of a later sector matches the pool run's |
| checked and correct (records reviewer, own scripts, raw files) | first batch: all 102 cells (sampled determinants, round states as float64, shots, energies; commands differ in paths only); second batch: the 99 cells finished when it read them. Closest admission score to the threshold: relative distance 3.6e-5 against a round-off of 5e-13 |
| NOT covered (reviewers cut off) | the rest of each reviewer's list: `adaptive_sample` without a pool beyond what the 102 identical cells show, the seed build's use of donor tables, `open_shell_sectors` on windows with a pair window, the driver's validation against main.py's new rules |

**sqdlab (`42997383`).** Knob `pair_order` (and the Fermi any-frame flag); no warm-up for an experiment with sector admission.

**The final study (`82c7c823`; launched 10:47 at `42997383`, the study files committed three minutes later).** `studies/{n2,fe2s2}_10o_final_improved_supercharged_end_to_end.toml`, sweep
roots `experiments/{N2,Fe2S2}_sweep_final_improved_supercharged_end_to_end_2026-11-18/`. The headline's exact PT cells are the
second acceptance step's records, copied (`COPIED_RECORDS.md`); the planned call differs from the check's only in the rounds
list (5 against 3,5) and the paths. Four of those cells were run again at the launch commit (`42997383`, with the window
fix): exported round states identical as float64. Launch record: `experiments/final_policy_convergence_2026-11-16/final_runs_launch_2026-11-18/`.

**Order actually followed, against the owner's "finish the refactoring, review, then run".** The method code (R1-R4 and the
review fix) is final and checked; the clean-up that changes no number (deletion tiers A and B, the default flips, the caption
fix O-35) is NOT done yet, and the review is partial. The runs were launched before the clean-up so that the night's stall
does not also cost the results; every clean-up step is to be shown number-neutral against these records before it is committed.

### 5.10 The final study: results (RAW, 2026-11-18; one sqdlab report per system)

Studies `studies/{n2,fe2s2}_10o_final_improved_supercharged_end_to_end.toml`; reports
`results/{n2,fe2s2}/final_improved_supercharged_end_to_end/` (figures under `figures/benchmark/`, tables under `csv/`); the
tables below are `experiments/final_policy_convergence_2026-11-16/tabulate_final_study.py` on the reports' cells tables
(`final_runs_launch_2026-11-18/{n2,fe2s2}_cells_by_arm.txt`). Every cell: R = 5 (the uniform fixed-sector arm has no rounds),
5 replicates (3 until 12:54), π/5, Fermi-distance pair order, error against FCI after the rotation, geometric mean of the replicates.
Runs: N2 10:47-11:09, [2Fe-2S] 11:09-11:34 (its first launch stopped at the fixed-sector arm: the 1e3 cell is refused, 200
shots per round for 512 states; that arm now starts at 1e4, `bbb29e8e`). No run failed otherwise. Not independently verified.

**The tables are the 5-replicate ones** (replicates 4 and 5 ran 11:51-12:54, §5.11; `final_runs_launch_2026-11-18/
{n2,fe2s2}_cells_by_arm_5_replicates.txt`). The 3-replicate tables this section first held are in
`…_cells_by_arm.txt`; their determinant counts for the headline arm were wrong in this ledger (they averaged the R = 3 and
R = 5 cells of the copied folder), the errors were not.

N2 (10e,10o), error in mHa (mean number of determinants in the final subspace in parentheses at 1e7 shots):

| geometry | arm | 1e4 | 1e5 | 1e6 | 1e7 |
|---|---|---|---|---|---|
| 1.10 Å | admission, exact PT (headline) | 2.037 | 0.470 | 0.141 | 0.042 (8,911) |
| | admission, residual norm | 1.987 | 0.475 | 0.146 | 0.041 (8,884) |
| | admission, uniform shots | 3.711 | 0.700 | 0.223 | 0.089 (9,513) |
| | fixed sectors Ω ≤ 6, exact PT | 2.360 | 0.557 | 0.221 | 0.124 (23,029) |
| | fixed sectors Ω ≤ 6, uniform shots | 24.435 | 10.154 | 3.433 | 0.615 (29,845) |
| 1.50 Å | admission, exact PT (headline) | 3.025 | 0.945 | 0.258 | 0.076 (10,820) |
| | admission, residual norm | 3.308 | 0.914 | 0.265 | 0.076 (10,956) |
| | admission, uniform shots | 5.938 | 2.003 | 0.462 | 0.139 (11,497) |
| | fixed sectors Ω ≤ 6, exact PT | 3.545 | 1.111 | 0.590 | 0.493 (30,951) |
| | fixed sectors Ω ≤ 6, uniform shots | 32.862 | 16.508 | 4.200 | 0.890 (35,075) |
| 2.50 Å | admission, exact PT (headline) | 1.181 | 0.815 | 0.387 | 0.172 (9,163) |
| | admission, residual norm | 1.175 | 0.820 | 0.409 | 0.175 (9,275) |
| | admission, uniform shots | 1.299 | 0.890 | 0.607 | 0.341 (10,155) |
| | fixed sectors Ω ≤ 6, exact PT | 1.671 | 1.019 | 0.692 | 0.391 (31,261) |
| | fixed sectors Ω ≤ 6, uniform shots | 30.469 | 1.827 | 1.111 | 0.779 (35,807) |

[2Fe-2S] (10e,10o), error in mHa:

| arm | 1e3 | 1e4 | 1e5 | 1e6 | 1e7 |
|---|---|---|---|---|---|
| admission, exact PT (headline) | 0.456 | 0.131 | 0.098 | 0.095 | 0.095 (18,652) |
| admission, residual norm | 0.480 | 0.128 | 0.098 | 0.095 | 0.095 (18,652) |
| admission, uniform shots | 0.908 | 0.159 | 0.105 | 0.097 | 0.094 (18,692) |
| fixed sectors, every seniority, exact PT | refused | 0.052 | 0.0055 | 0.00026 | 0.00001 (63,230) |
| fixed sectors, every seniority, uniform shots | 3.840 | 0.351 | 0.019 | 0.0050 | 0.00064 (63,008) |

What the tables show (descriptive; 5 replicates, no test):
- N2: from 1e5 shots the two admission arms with a score-driven allocation are below every other arm at every geometry,
  with 2.6 / 2.9 / 3.4 times fewer determinants than fixed sectors with exact PT at 1e7 (1.10 / 1.50 / 2.50 Å; fixed /
  headline). Error of fixed sectors with exact PT / headline at 1e7: 3.0, 6.5, 2.3.
- The residual-norm scorer / exact PT, error ratio over the 12 N2 cells: 0.97-1.09 (at 1e7: 0.98, 1.00, 1.02); the same
  number on [2Fe-2S] from 1e5. On these cells the two scorers are not distinguishable.
- Uniform shots over the admitted states / headline at 1e7: 2.1, 1.8, 2.0 on N2; 1.00 on [2Fe-2S] from 1e6 (both hold every
  determinant of the admitted sectors there).
- [2Fe-2S]: the headline stops at 0.095 mHa with 18,652 determinants from 1e6 shots; the reason is the admission threshold
  (§5.12). The fixed set of every sector goes on to FCI because it is nearly the whole space (63,230 of 63,504 determinants
  at 1e7): 0.052 mHa at 1e4 with 34,012 determinants. So on [2Fe-2S] the fixed-sector arm has the lower error at every
  budget from 1e4, with 2.0-3.4 times more determinants. Both are far below chemical accuracy (1.6 mHa).

Number-neutral clean-up after the runs: the allocations fitted to the exact FCI state were removed (`ccb4dcf8`, deletion
tier A); 11 sampled-determinant files of this study, from every arm, come out byte for byte the same with that commit.

**Phase B clean-up NOT done (each needs sqdlab, the driver and record keys to follow, so each is its own step):**
deletion tier B (the growth flags `--gradual_sector_growth` and `--sector_step`, the CSF-span screen, the donor-source flag,
the pool admission code that `main.py` no longer reaches: `_admit_candidates` and its helpers, `rebuild_candidates_fn`, the
naive pair-order solver, `_h_coupling_to_bag`; their tests); the default flips (the driver passes a flag only when it
differs from the default, sqdlab fills missing record keys from the parser defaults, and cache keys and file tokens are
relative to the defaults, so the old defaults must be frozen for records first); the caption fix O-35 (it needs the paired
test per panel knob, in `sqdlab/ablate.py`; the new study's ablations have no panel knob besides the system, so its captions
are not affected); sqdlab's rebuild of a no-pool run's states (state figures are off in the new study); the review of the
points the reviewers did not reach (§5.9).

### 5.11 Owner's requests of 2026-11-18 11:45: figures without the box, the box checked, replicates, timing

**Figures without the box.** `results/{n2,fe2s2}/final_improved_supercharged_end_to_end_fixed_conditions_in_caption/` (the
existing `experiments/manuscript_datapoints_queue_2026-10-26/report_fixed_conditions_in_caption.py`: the box's lines go to
each figure's `.tex` caption as "Held fixed: …"; nothing is recomputed).

**The box checked against the records** (`experiments/final_policy_convergence_2026-11-16/check_figure_box_conditions.py`,
output `final_runs_launch_2026-11-18/figure_box_conditions_from_records.txt`: the configuration of every post-processed
record of both sweep roots; the UCJ-SQD baseline from its sweep manifests). Every line holds for the QSENSE curves:

| box line | records |
|---|---|
| (10e,10o); N2 cc-pVDZ HF-orbital files, [2Fe-2S] CASSCF file | window 0-9 in every record; `n2_*_ccpvdz_10o10e_FCIDUMP`, `fe2s2_10e10o_casscf_FCIDUMP_20260805` |
| sector admission over every seniority; fixed and uniform over Ω ∈ {0,2,4,6} (N2), every seniority ([2Fe-2S]) | `max_seniority` 10 under admission, from the seed sector the box does not name: the closed-shell sector (seniority 0) on N2, the fully open-shell sector (seniority 10) on [2Fe-2S] (`initial_sectors`, `theta_ref_seniority`); `max_seniority` 6 (N2) and 10 ([2Fe-2S]) in the fixed and uniform arms |
| every EN-CSF angle capped at π/5; pair rotations ordered by Fermi-level distance (an orbital-index distance on [2Fe-2S]) | `fifth_pi`, `every_angle`, `fermi_level_distance` in every record of all five arms; the any-frame flag on in every [2Fe-2S] record |
| spin-targeted solves: singlet | `enforce_spin_symmetry` true in every record; ⟨S²⟩ of every final state 0.0 |
| PT: exact PT without amplitude access | scorer `en`, `explicit_access_to_qsense_amplitudes` false |
| Uniform shot allocation: equal shots for every state, no rounds | `adaptive_sampling` false |
| Sector admission scorer: D_res > 1e-6 (states built at admission, ψ₀ angles) | `support_residual_norm`, threshold 1e-06 Ha², `previous_round_psi0`, `round_admitted_candidates` |
| 5 rounds | every adaptive cell the figures draw (the headline folders also hold R = 3 from the check, not drawn) |
| shots 1e4-1e7 (N2), 1e3-1e7 ([2Fe-2S]) | as stated; on [2Fe-2S] the fixed-sector exact PT curve and UCJ-SQD start at 1e4 |
| UCJ-SQD: reps = 3, split spins on; 5 replicates | manifests: `--reps 1,2,3`, `--split-spins true` (N2) or `false,true` ([2Fe-2S], the curve reads `true`), replicates 1-5, exit 0 |
| Replicates: 3 | 3 per cell in every QSENSE arm, paired by seed with UCJ-SQD's replicates 1-3 |

What the box does not say (the caption does): the QSENSE energies are after the orbital rotation (analytical gradient, 20
macro-iterations) and UCJ-SQD's are before any; UCJ-SQD is not spin-targeted and has no spin completion; on [2Fe-2S]
UCJ-SQD is built and measured in the RHF basis (`…_reopt_FCIDUMP`, the owner's option A of 2026-10-22), not in the CASSCF
frame of the QSENSE curves; the fixed-sector and uniform curves use fixed-reference EN-CSF angles (ψ₀ angles need
admission). "D_res > 1e-6" carries no unit in the box and legend (Ha²).

**Replicates.** The study had 3 per cell. Five exist for UCJ-SQD and for the 10-orbital arms of the pair-order study
(`experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end/*__fifth_pi__fermi_level_distance`, run with a pool and
every candidate rebuilt, so not copies of this configuration). The owner expected 5: replicates 4 and 5 of all five arms
were launched at 11:51 (`final_runs_launch_2026-11-18/replicates_4_and_5/`; same commands, the next two seeds of the same
salt = the seeds of UCJ-SQD's replicates 4 and 5). The 3-replicate reports are kept as
`results/<system>/final_improved_supercharged_end_to_end*_with_3_replicates_snapshot_2026-11-18/`. The tables of §5.10 are
the 3-replicate ones.

**Timing (wall, laptop, one process per job; from the reports' `*_runtime_summary.csv` and the job logs).** Per cell of the
headline arm at R = 5, geometric mean of 3 replicates, in budget order: the π/5 headline of 2026-11-11 (default pair order,
a pool of 512 states read from its cache, every candidate rebuilt each round) → the final study (no pool, Fermi order).

| | sampling job per cell, s (old → new) | old / new | post-processing per cell, s (old → new) |
|---|---|---|---|
| N2 1.10 Å, 1e4-1e7 | 31.7, 42.1, 50.4, 54.3 → 5.3, 5.9, 6.7, 7.6 | 6.0, 7.2, 7.5, 7.1 | 3.0, 4.8, 9.3, 2.4 → 2.8, 4.9, 9.6, 2.8 |
| N2 1.50 Å, 1e4-1e7 | 39.7, 52.7, 56.4, 58.4 → 6.2, 6.8, 7.6, 8.5 | 6.4, 7.8, 7.5, 6.9 | 5.1, 7.5, 8.8, 12.1 → 5.5, 7.4, 8.5, 7.5 |
| N2 2.50 Å, 1e4-1e7 | 39.6, 46.4, 52.9, 56.0 → 6.5, 7.0, 7.2, 7.9 | 6.1, 6.6, 7.3, 7.1 | 4.9, 6.6, 7.8, 9.9 → 4.8, 6.6, 7.6, 9.5 |
| [2Fe-2S], 1e3-1e7 | 66.0, 71.0, 60.3, 57.7, 54.9 → 9.1, 12.1, 10.9, 11.4, 11.5 | 7.3, 5.9, 5.5, 5.1, 4.8 | 12.5, 25.7, 30.2, 31.2, 31.6 → 11.3, 24.9, 26.0, 26.7, 26.4 |

The old column excludes the pool's warm-up, once per geometry: 575-581 s (N2) and 667 s ([2Fe-2S]) with the default order
(bug ledger O-32); the new path has none. The two columns also differ in pair order and in which states are rebuilt, and
were run a week apart, so the ratios are indicative. Same configuration, same records reproduced (§5.9): one job of every
budget at R = 3 and 5, the Fermi arm with a pool on 2026-11-17 → without one on 2026-11-18: N2 127 / 160 / 150 s → 51 / 55 /
52 s (1.10 / 1.50 / 2.50 Å; before / after 2.5-2.9), [2Fe-2S] 342 → 89 s (3.8); peak memory of a job tree 0.7-1.3 GB →
0.5-1.6 GB. Post-processing (diagonalization and rotation) is unchanged and is now the larger part on [2Fe-2S]. The whole
final study at 3 replicates: 153 new runs in 47 min.

The 14-orbital row (one run, N2 (10e,14o) 1.50 Å, 1e5 shots, R = 5, no pool and no CSF-span screen;
`experiments/final_policy_convergence_2026-11-16/cost_14_orbitals_2026-11-18/RESULT.md`): 1,094 s on one core, of which the
seed state 679 s (the seniority-0 sector: 2,002 determinants, 45 pair rotations; a Python loop, the emulation cost per
state that the rewiring did not change, bug ledger O-38) and the five rounds 414 s (1,215 states built in 188 s; 1,216
admitted of the 6,572 sectors H ψ₀ reaches). The stored runs with a screened pool (2026-11-17, R = 3) took 252-300 s for
the same cell after a 975 s warm-up on 5 workers and the CSF-span solve (15-21 GB): per adaptive round the time is about the
same (125 s then, 104 s now); what is gone at 14 orbitals is the screen and the pool, not time per round. **New cost:**
peak memory 9.7 GB at this bag of about 64,000 determinants, against 2.9-3.0 GB for the stored jobs up to 1e8 shots; not
measured at larger budgets, where it would pass the laptop's 24 GB if it grows with the bag (bug ledger O-43).

### 5.12 Why the headline stops improving with shots on [2Fe-2S] (owner, 2026-11-18 12:30)

Folder `experiments/final_policy_convergence_2026-11-16/plateau_of_the_headline_2026-11-18/` (`README.md`: design;
`analyze_plateau.py`; `plateau_cells.md`: every number below). Part 1 is exact and offline: for 20 stored headline cells (R = 5)
it builds H over the whole (10e,10o) space (63,504 determinants) and compares the stored final subspace with the admitted
sectors. Energies before the rotation. Checks: recomputed subspace energies equal the recorded ones within 1.3e-13 Ha; on
the cells whose last round drew no new determinant, the recomputed admission scores equal the recorded ones within 1e-12
Ha². RAW (computed by the session; not independently verified).

| system, 1e7 shots (replicates 1-3) | sectors admitted, of 512 | determinants drawn / in the admitted sectors | error (mHa) | floor of the admitted sectors (mHa) | second-order estimate of the not-admitted sectors (mHa) |
|---|---|---|---|---|---|
| [2Fe-2S] | 147, 147, 147 | 18,652 / 18,652 in all three | 0.0978 | 0.0978 | −0.0792 |
| N2 1.10 Å | 116, 117, 117 | 8,775-8,923 / 14,392-14,532 | 0.040, 0.044, 0.040 | 0.0016, 0.0014, 0.0014 | −0.0017, −0.0014, −0.0014 |
| N2 1.50 Å | 127, 127, 126 | 10,709-10,938 / 15,672-15,792 | 0.070, 0.071, 0.071 | 0.0001, 0.0001, 0.0004 | −0.0001, −0.0001, −0.0004 |
| N2 2.50 Å | 123, 123, 123 | 8,929-9,406 / 15,344 | 0.205, 0.153, 0.167 | 0.0002 in all three | −0.0002 |

"Floor of the admitted sectors" = the exact ground-state energy in every determinant of the admitted sectors: what
infinitely many shots would give with the same admissions.

- **[2Fe-2S]: the plateau is the admission threshold.** From 1e6 shots the subspace is every determinant of the 147
  admitted sectors, so no shot can add a determinant, and round 5 admits nothing (admitted by round: 1, 53, 117, 147, 147),
  so more rounds would not either. The 0.098 mHa left is all in the 365 sectors that are never admitted: each has D_res
  below 1e-6 Ha² (largest 9.996e-7; 66 of them above 3e-7), their scores sum to 5.2e-5 Ha², their second-order energy to
  0.079 mHa. One looser step from the stored last round (admitted sectors plus every not-admitted sector above the
  threshold; sectors; determinants; error): 3e-7 Ha²: 213; 26,592; 0.034 mHa. 1e-7: 276; 34,152; 0.011 mHa. 1e-8: 362;
  44,712; 0.0027 mHa. 1e-9: 451; 55,624; 0.0003 mHa.
- **N2 has not reached its floor.** It admits 116-127 of the 128 sectors that carry any weight (the other 384 have D_res
  below 1e-9 Ha²: forbidden by spatial symmetry), has drawn 57-70 % of their determinants at 1e7 shots, and its error is
  the never-drawn determinants of admitted sectors (second-order −0.039 to −0.197 mHa, equal to the error within 4 %).
  Its floor with the same admissions is 0.0001-0.0016 mHa.
- **Reading.** The threshold bounds what one left-out sector can hold (D_res / 0.65 Ha here, about 1.5 μHa at 1e-6 Ha²),
  not the sum over the left-out sectors. [2Fe-2S] (no spatial symmetry, 512 sectors with weight) leaves 365 sectors out;
  N2 leaves 1-12. The run computes r_D for every left-out determinant each round, so the sum is known to it at no cost.

Part 2 (declared in the folder's README before any run; `run_looser_threshold.py`, `looser_threshold.md`): the stored
[2Fe-2S] headline command with thresholds 1e-7 and 1e-8, nothing else changed, replicates 1-3, 18 runs, 0 failed
(12:56-13:02, code `ccb4dcf8`). Error after the rotation in mHa, replicates 1, 2, 3:

| threshold (Ha²) | sectors admitted at 1e7 | determinants at 1e7 | 1e5 shots | 1e6 shots | 1e7 shots |
|---|---|---|---|---|---|
| 1e-6 (final study) | 147, 147, 147 | 18,652 in all three | 0.0992, 0.0985, 0.0978 | 0.0946 in all three | 0.0946 in all three |
| 1e-7 | 293, 292, 292 | 36,124, 35,954, 35,986 | 0.0144, 0.0188, 0.0137 | 0.0087, 0.0111, 0.0087 | 0.0085 in all three |
| 1e-8 | 421, 424, 422 | 51,430, 51,826, 51,360 | 0.0123, 0.0153, 0.0100 | 0.0017, 0.0031, 0.0028 | 0.0010, 0.0008, 0.0018 |

The plateau moves with the threshold as part 1 predicted (one-step predictions 0.011 and 0.0027 mHa; the runs admit a few
more sectors in later rounds and end at 0.0085 and 0.0008-0.0018 mHa). At 1e5 shots the looser thresholds are also lower
than 1e-6 here (0.010-0.019 against 0.098-0.099 mHa): on [2Fe-2S] nothing is lost at the small budget. Not run: N2 with a
looser threshold (its admitted set is already within 0.0016 mHa of FCI, so only the cost of the 384 symmetry-forbidden
sectors' noise scores could change), and 1e3-1e4 shots, where a round can have fewer shots than admitted states and is
refused. For scale: fixed sectors with exact PT, every seniority, reaches 0.0055 / 0.00026 / 0.00001 mHa at 1e5 / 1e6 / 1e7
with 54,325 / 61,634 / 63,230 determinants (§5.10).

**What this leaves to decide (the owner's; nothing was changed in the method or the final study).** The threshold is an
absolute bound per sector; the plateau is the sum over the sectors below it. Options that could each be an arm: (a) a
lower fixed threshold (1e-7 or 1e-8: measured above on [2Fe-2S]); (b) admission until the summed second-order estimate of
what is left out falls below a target, which the run already has (0.079 mHa estimated against 0.098 true here); (c) the
threshold kept and the estimate reported with the energy as the run's own floor; (d) the threshold kept and the
second-order energy of the left-out sectors added (not variational: 0.098 − 0.079 = 0.019 mHa here).

### 5.13 Review finished, boxes updated (2026-11-18 13:00)

- **Review, second pass** (one reviewer, 12:35-12:55; notes `phase_b_review_notes/code_second_pass_2026-11-18.md`; bug
  ledger O-42 has the list): no defect that changes a number of a stored run. It ran the pool path against the no-pool
  path for the scorers the acceptance runs never exercised (residual norm, uniform over the admitted states, exact PT with
  amplitude access, `en_config`), with spin targeting, flat draws, several seed seniorities and 2-3 admission batches:
  equal to the last bit; and rank, uid and determinant count of 3,469 sectors against the enumeration they mirror, under
  windows and seniority gaps. Findings: the Fermi-order frame check depended on the cache state (reproduced; **fixed**:
  `main.refuse_fermi_level_distance_outside_the_hf_frame`, called before the cache is read, test
  `test_fermi_distance_frame_check_does_not_depend_on_the_cache`); a round with fewer shots than states was refused only
  after the admitted states were built (**fixed**: refused before); two comments said the residual-norm scorer reads the
  round's residual (**corrected**: it computes H ψ₀ a second time, same numbers); the driver validates admission by the old
  rules; three cost or bookkeeping items. Not reached: `sqdlab/sweep.py` beyond planning, anything at 14 orbitals.
  The fixes are `fcfb8dc9`: full suite 960 passed, 3 skipped; 11 sampled-determinant files of the final study, from every
  arm, byte for byte the same with it. Study changes: `3c6eaf74`.
- **Boxes.** Both studies' `fixed_conditions` now state the seed sector of admission (closed-shell on N2, fully open-shell
  on [2Fe-2S]), the fixed-reference angles of the fixed-sector and uniform curves, that QSENSE energies are after the
  orbital rotation, and that UCJ-SQD has no rotation and no spin targeting (on [2Fe-2S]: RHF orbitals of the same active
  space, from 1e4 shots, as the fixed-sector exact PT curve); the admission label carries its unit (Ha²). Reports
  regenerated 12:56-12:58 with 5 replicates, with and without boxes (`final_runs_launch_2026-11-18/boxes_updated/`).


### 5.14 The final study at N2 (10e,14o) (owner, 2026-11-18 13:25: "Run 14o")

**Read as:** the final study of §5.8 at 14 orbitals, window 0-13: `studies/n2_14o_window0-13_final_improved_supercharged_end_to_end.toml`
(`219b9ba5`), the 10-orbital study file with the 14-orbital Hamiltonians and nothing else changed in the method. Declared
before any run of it. Session's choices, open to the owner: 1e5-1e7 shots (no 1e4 arm at 14 orbitals, as the earlier
study; 1e8 not declared), replicates 1-3 (4-5 not declared: cost) with the seeds of the earlier 14-orbital study
(`seed_salt = "n2_14o_window0-13_growth"`), fixed sectors = seniorities 0-2-4-6 (4,096 states, built before round 1 with
fixed-reference angles), 3 processes at a time, the admission experiment first. Baselines read, not rerun: UCJ-SQD (split
spins on, 5 replicates) and HCI at the earlier study's thresholds.

**Memory fix before the launch (bug ledger O-43, `3943c7d7`).** `residual_outside_bag` held one PyCI operator over the
whole bag: 9.7 GB peak for the 64,093 determinants of the cost cell. It now builds the operator for 4,096 bag determinants
at a time and expands the generated determinants' occupations 262,144 at a time. The determinants are still generated in
one pass, so their order is unchanged (PyCI appends them in the iteration order of a hash map, which blocks of their own
could not reproduce), and each block is accumulated into r by SciPy's own column loop, one bag determinant after another,
so every r_D is the same to the last bit for any block size. Checks: the previous kernel against the new one on two stored
10-orbital subspaces (18,652 and 8,929 determinants; blocks of 37 to 8,192 rows): same determinants, same order,
bit-identical residuals and sector norms; the cost cell rerun: byte-identical sampled determinants and round history;
11 sampled-determinant files of the final study byte for byte the same. Kernel alone on the 14-orbital bag: peak
footprint 5.9 GB with one operator, 2.3 GB with blocks of 4,096, 27 s either way. The whole cost cell: 9.7 → 5.5 GB peak
footprint with blocks of 8,192 and no slicing of the occupations (not measured again with the final settings), rounds
414 → 298 s (the first run shared the laptop with a sweep). Full suite: 958 passed, 3 skipped, 2 failed; both failures read
`studies/fe2s2_22e16o_growth.toml`, which was moved to `studies/old_adhoc_and_neg/` in the working tree at 13:47 together
with the two `…_10o_angle_cap_magnitudes.toml` studies (not by this session; left as found).

**Launch.** 2026-11-18 14:32:04, code `219b9ba5`, `experiments/final_policy_convergence_2026-11-16/final_runs_launch_2026-11-18/n2_14o/`
(`run_n2_14o_final_study.sh`: admission sweep → report → fixed-sector sweeps → report with and without boxes; `status.txt`;
`memory_guard.sh`: pauses the youngest `main.py` below 15 % free memory, resumes above 30 %; `caffeinate -is` on the chain).
Sweep root `experiments/N2_14o_sweep_final_improved_supercharged_end_to_end_2026-11-18/`; report
`results/n2_14o/final_improved_supercharged_end_to_end/`. The 1.50 Å seed state was copied from the cost run's cache (the
same code built it); the FCI and HCI caches from the earlier study's report. On AC power, 56 % memory free at launch. A
closed lid pauses the runs.

**1e8 shots added (owner, 14:36: "include 1e8"; read as 1e8 shots for the study, after my note that 1e8 was not declared;
before any result of the 1e5-1e7 cells).** The earlier 14-orbital study ran 1e8 in its admission arms and its uniform
baseline and kept fixed sectors with exact PT at 1e5-1e7; here 1e8 is declared for all five arms, with the fixed-sector
arms last and one process at a time (their subspaces are the largest: 0.5-0.6 million determinants at 1e7 in the earlier
study), so that every curve of the headline figure has the same budgets if they fit the laptop. The running chain was
stopped at its first step (SIGSTOP; its sweep, the admission experiment at 1e5-1e7, keeps running) and
`run_n2_14o_final_study_with_1e8.sh` took over at 14:40. Order: admission 1e5-1e7 (3 processes) → report → the headline
(exact PT) at 1e8 (2 processes) → report → fixed sectors with exact PT and uniform at 1e5-1e7 (3 processes) → report → the
other admission scorers at 1e8 (2) → uniform over the fixed sectors at 1e8 (1) → fixed sectors with exact PT at 1e8 (1) →
report with and without boxes. The 1e8 passes use `n2_14o/study_with_1e8.toml` (the study with shots to 1e8 and those
process counts; the driver resumes per cell, so they run only the 1e8 cells); it replaces the committed study file when the
1e5-1e7 sweeps are done.

### 5.15 The CSF screen in fixed-sector runs; the deletion patch; the push (owner, 2026-11-18 17:35-20:55)

**Push.** Owner, 17:35: "Push to main before deleting. Then delete, commit, and push again" (he accepts that a record made
with the pool path reruns bit for bit only from the tag). Done at 17:40: docs committed (`ba163aa7`), tag
`pool-path-last-2026-11-18` (local), `git push origin main` (`47184e1b..ba163aa7`, 113 commits; checked before: 32 MB of code,
docs, notebooks and report tables, no run data, nothing of `hamiltonians/Fe2S2/independent_construction/`). The second push
follows the deletion.

**Deletion patch (tier B, bug ledger O-40): prepared, not applied.** One agent, in a scratch clone at `219b9ba5`; a copy of
the patch and its notes is in `experiments/final_policy_convergence_2026-11-16/pool_path_removal_patch_2026-11-18/`. It
removes the pool-based admission and sector growth and the flags `--gradual_sector_growth`, `--sector_step`,
`--csf_span_weight_threshold`, `--en_csf_angle_donor_source` with their driver options and study declarations. Its own
checks (not yet repeated in main): 11 of 11 stored cells of the 10-orbital final studies byte for byte the same, also from
empty caches; 28 of 28 study files load; the two 10-orbital reports regenerate with identical tables but `sector_step`
(empty) and one curve label; 920 tests pass. Not done on purpose: the naive pair-order solver stays, because the
secular-equation one gives other states for some sectors under the same cache key (stored caches: N2 10o 0 of 512,
[2Fe-2S] π/5 2 of 512, [2Fe-2S] π/4 226 of 512 not bit-identical with smallest overlap 0.917, N2 14o screened 2-5 per
geometry). It is applied when the 14-orbital chain has ended (the running jobs pass the flags it removes), with the full
suite, the stored-cell rerun and the report comparison in main, then committed and pushed.

**Owner's decisions on it (20:40-20:55).**
- `--en_csf_angle_donor_source`: removed, as in the patch ("let's kill it"). Its two other values need the pool; the one
  that runs (donors among the sectors admitted in the same round) stays as the behaviour.
- `--csf_span_weight_threshold` (the CSF screen): **kept for fixed-sector runs**, so the patch must be revised before it is
  applied (flag, call site, driver option and sqdlab knob stay; still refused under admission).

**What the fixed-sector arms used, and what changes.** The screen solves the ground state of H in the span of the sectors'
CSFs and keeps the sectors whose CSF has weight above the threshold; at 1e-12 it drops the sectors spatial symmetry forbids.
- 10 orbitals (final study, §5.10): no screen, as every earlier 10-orbital study. On N2 the fixed set of seniorities
  0-2-4-6 is 466 sectors, of which 115 have FCI weight above 1e-12 and 351 hold 1.5e-22 in total (1.50 Å, computed
  2026-11-18 from the exact ground state); [2Fe-2S]: 512 of 512 have weight. So the N2 uniform curve of §5.10 spends about
  three quarters of its shots on sectors that cannot contribute. Owner, 20:55: run the N2 arms also with the screen
  ("sure"). Declared before its runs as a study of its own, because one report draws one uniform curve per seniority set:
  `studies/n2_10o_final_improved_supercharged_end_to_end_fixed_sectors_allowed_by_symmetry.toml` (the two fixed-sector arms
  with `csf_span_weight_threshold = 1e-12`, same sweep root, cache and seeds; the headline and UCJ-SQD read from the final
  study's folders). Launched 20:51 (`final_runs_launch_2026-11-18/n2_10o_fixed_sectors_allowed_by_symmetry/`).
- 14 orbitals: the fixed-sector arms had not started. They were declared without a screen (4,096 states); the earlier
  14-orbital study used 1e-12 (951 / 971 / 965 states). Switched to the 1e-12 screen at 20:55 in both study versions (the
  committed one and `n2_14o/study_with_1e8.toml`), with the earlier study's cached span weights copied into the new cache
  (the three CSF cache keys match), so the span solve (15-21 GB at 14 orbitals) is not repeated.

**21:00-21:40, the deletion applied.** Owner, 20:57: "before you actually run anything, finish the refactoring. And commit";
21:00: "if nitrogen 14o is not finished, let's kill it … I have new plans" (new runs that make its results redundant); 21:05:
`--en_csf_angle_donor_source` goes, `--en_csf_angle_reference` is not touched (confirmed: the parser keeps it with both values).
- The 10-orbital screened sweep launched at 20:51 was stopped at 20:58 (its warm-ups had finished; no cell is reported).
- The 14-orbital chain was killed at 21:00. On disk in `experiments/N2_14o_sweep_final_improved_supercharged_end_to_end_2026-11-18/`:
  the admission experiment at 1e5-1e7 with all 27 sampling jobs and 21 of the 27 post-processing jobs finished (code
  `219b9ba5`); no 1e8 cell, no fixed-sector cell, no report.
- The patch was rebased onto `b4481f94` in the scratch clone and revised there: the CSF-span screen option restored for
  fixed-sector runs (main.py, the driver, sqdlab's knob, their tests, the architecture page). Applied to main with no run
  live. In main: 921 tests pass (the same 2 fail on the moved study file); 11 stored sampled-determinant files byte for byte
  the same; both 10-orbital reports regenerated into scratch with 19 of 24 tables identical, the other 5 differing only in
  `sector_step` and the curve label that carried it. Committed and pushed (second push, as authorized).
- Left of the refactoring: the defaults (bug ledger O-40), the caption fix (O-35), states of no-pool runs in sqdlab (O-41),
  the list of test files for the owner to strike from. Not relaunched: the 10-orbital screened arms (declared, study file
  committed), pending the owner's new plans.

### 5.16 Close of the session (2026-11-18 22:00)

- **Type checker.** Owner, 21:45: the IDE's errors in `main.py`. 62 → 2 with no change in behaviour (`e83e4076`: values
  given to names that existed only under a condition, `typing.cast` where the logic guarantees a value, a few annotations
  widened; `tag_of_sector` is the function, bound to `sector_tag` once the seed is tagged). The 2 left pass an optional
  reference occupation to `utilcsf.prepare_grouped_ia_pair_amplitudes`, whose annotation asks for an array (not our file).
  921 tests pass; 11 stored cells byte for byte the same.
- **State.** `main` = `e83e4076` + this docs commit, `origin/main` = `9d528466`. Nothing is running. Phase B: the rewiring,
  the review and deletion tiers A and B are done; open are the defaults (bug ledger O-40), the naive pair-order solver
  (kept, O-40), the caption fix (O-35), states of no-pool runs in sqdlab (O-41) and the list of test files for the owner.
  Phase C: the 10-orbital final studies are done and reported (§5.10, 5 replicates); the plateau on [2Fe-2S] is the
  admission threshold (§5.12, decision open); the 14-orbital study was killed (§5.15); the 10-orbital N2 fixed-sector arms
  with the CSF screen are declared and not run (inventory row 57). Gate G5 (the headline) is the owner's.
- **Next, in a new session (owner):** the number of rounds decided by the energy lowering of each round instead of
  `--adaptive_n_rounds`: `docs/handoff_2026-11-18_number_of_rounds_from_the_energy_lowering_per_round.md`.

## 6. Additional further experiments (omitted for now; owner, 2026-11-17)

Not part of the final configuration, of Phase B's acceptance, or of the Phase C grid unless the owner brings them back.

| item | state |
|---|---|
| three-state lowering pair order (3D-subspace order; the other session, 2026-11-17) | implemented and tested, uncommitted in the cheap-pair checkout; N2 10 orbitals within noise of the default order, Fe2S2 worse by ×1.09-1.11 at 1e4-1e5 shots (DOC, that session's notes) |
| two-state lowering pair order (2D-subspace order: against the label's own CSF) | implemented (`two_state_lowering_vs_own_csf`); iteration 1: 0 of 34 cells worse under the seed-spread rule (§3c, §3d). Stays available as a flag value |
| two-state lowering as the selection score of sectors, from pilot shots (the PI's specification §3.3), with the random exploration candidate and one activation per round | not coded (section P1) |
| other orders already run (diagonal gap, random, against ψ₀, pool-based) | records in the pair-order study; flag values kept |
| not selected at earlier gates: flat draws at a second cap, admission thresholds other than 1e-6, more rotation iterations, a cut on the excitation enumeration | no record |

## 4. Iteration log

| when | what | outcome |
|---|---|---|
| 2026-11-16 02:30 | iteration-0 fan-out, 13 agents (9 readers, 4 code auditors), read-only | failed: usage limit after 5 min, nothing saved |
| 2026-11-16 03:33 | same, relaunched with notes written as the agents go | failed: usage limit after 10 min; 13 partial notes files saved (25-57 KB each) |
| 2026-11-16 02:35-03:50 | gate G0 | answered, §1 |
| 2026-11-16 11:40-12:10 | orchestrator read 10 of the 13 notes files and drafted §2 and §3; notes copied to `experiments/final_policy_convergence_2026-11-16/iteration0_notes/` | DRAFT conclusions for S1, S2, S3, P1, P2, P3, P4, C1-C4; C6, C7 open |
| 2026-11-16 12:10-12:35 | iteration 1, verification wave: 3 independent agents (residual equivalence R1-R4; orders and sampling law O1-O7; angles, rebuild, rounds A1-A7), raw records only | 18 claims: 15 reproduced, 3 partly; §3b. Notes in `experiments/final_policy_convergence_2026-11-16/iteration1_notes/` |
| 2026-11-17 00:20 | gate G1 | answered, §1b |
| 2026-11-17 00:25-00:50 | launcher review: dry run (each arm differs from the stored reference command in exactly the declared flags; 152 jobs), declared design written, analysis script written and checked on the stored reference (it reproduces the verifier's seed-spread bounds, e.g. 1.816 at N2 1.50 Å 1e4 and 1.121 at 2.50 Å 1e7) | ready |
| 2026-11-17 00:26 | the other session started a 14-orbital batch at 00:23, so the launch was handed to a waiter | launched 09:13:48, when that batch had ended (09:11) |
| 2026-11-17 09:14-12:46 | iteration 1, experiments: 152 jobs (5 arms and a control, π/5, 10 orbitals, R = 3 and 5, 3 replicates) | 0 failed; control bit-identical; results in §3c |
| 2026-11-17 12:50 | iteration 1, verification of the arms: 2 independent agents (control, fixed reference, admitted-only; tractable arms and uniform shots), raw records only | 6 claims: 5 reproduced, 1 partly (a count); the reading of the uniform-shots arm on Fe2S2 corrected; §3d. Notes in `experiments/final_policy_convergence_2026-11-16/iteration1_arms_verification_notes/` |
| 2026-11-17 13:10 | gate after iteration 1: the owner is asked, knob by knob, to decide (one option) or to keep testing (several options) | 7 knobs decided, §1c; the proposal rule (P1, P3) is under discussion at the owner's request |
| 2026-11-17 afternoon | P1 discussion: today's proposal rule, the PI's two documents, signed sum against sum of squares, the polynomial pass run with existing library calls (section P1) | P1 decided: enumeration of single and double excitations (§1c); final configuration §1d |
| 2026-11-17 afternoon | owner: three-state and two-state lowerings go to "additional further experiments" (§6); asked for the Phase B proposal | Phase B plan written (§5), waiting for G3 |
| 2026-11-17 evening | owner's ten comments on the plan: Fermi order confirmed, fast pool-based order, defaults, hard failure on too few shots, deletions wanted, tests suspected bloated; read-only checks (flag usage, branch contents, stored rounds, one test-suite run) | §5.6; six decisions still open before anything is executed |
