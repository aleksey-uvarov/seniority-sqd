# Plan for 2026-10-26: sector proposals at Fe2S2 (22e,16o), the rate-limiting step, LUCJ, Krylov

Written 2026-10-25, 01:00–02:00, for the owner's morning. **Read-only night:** I edited no code, launched no runs and made no
commits. Exceptions: log parsing and two tiny counting scripts. Numbers come from four read-only investigations plus my own
checks of the decisive code claims. Tags: **[code]** read in the source, **[meas]** a recorded or measured number, **[est]** my
arithmetic. Timing data and scripts: `experiments/cost_anatomy_2026-10-25/` (untracked, README inside).

**Running at write time:** `experiments/replicate_queue_2026-10-25`, with two lanes.
- The Fe2S2 lane runs 12 arms × 3 replicates. Arms take 3-25 min each; at 01:44 it was on arm 7, so it should end around
  04:00-05:00.
- The N2 lane runs 2.50 Å at 1e8 (seeds 1-3, R = 3 and 5), then 1e7 seeds 2-3. By the medians in `logs/cells_to_run.md` it
  runs until roughly midday, after which the chain regenerates both end-to-end reports.
- **Until the queue ends, do not edit `main.py`, `utils_sample_reallocation_optimized.py`, `psi0_referenced_angles.py`,
  `orbital_rotation_utils.py` or `sqdlab/` in the main checkout.** Every new `main.py` call reads them from disk. All code work
  below therefore needs a worktree, which needs your approval (rule: ask before branches).

## 0. Summary and the decisions waiting on you

| # | question | short answer | your decision |
|---|---|---|---|
| 1 | Which candidate-sector proposal policy lets Fe2S2 (22e,16o) run on the laptop? | **The proposal policy is not what blocks it.** Today every label's UCSF state is built up front in the warm-up; proposals only filter which labels admission scores. That warm-up cannot run at 22e16o on any machine (§1). Of the policies, the Pauli term masks (Izmaylov) prune nothing at 22e16o. Heat-bath is the only one that adapts to psi_0. At 22e16o, though, an exhaustive D_res table over all 30,827 labels costs one full-space sigma (~10-20 s [est]), so no proposal policy is needed there. | (a) heat-bath ε = 1e-4 as the scalable default; (b) "admit, then build": build UCSFs only for admitted labels; (c) how to build the Ω_max reference at 22e16o |
| 2 | What is the rate-limiting step, and is it diagonalization? | **No.** The final diagonalization is 0-3 % of wall time in every measured cell. Two things dominate: the exact-PT allocation scorer (35-45 % of an N2 14o cell at R = 3, 80-85 % at R = 5) and, with cheap allocators, the orbital rotation (50-97 %). Both come from the implementation, not the method (§3). | none to start (the fixes leave results unchanged); the rotation iteration cap is yours |
| 3 | Is UCJ ⊃ LUCJ, and does that mean better energies? | At equal depth the set inclusion holds, but it only guarantees that the best *optimized* UCJ is at least as good. Your parameters come from CCSD, and the SQD energy is not the variational energy, so nothing is guaranteed. The literature expects truncated LUCJ to sample worse, while a compressed refit reaches about UCJ quality. The repo has no LUCJ, and the Fe2S2 "option A" curve is labelled LUCJ but runs full UCJ (§4). | which LUCJ arms |
| 4 | Krylov, and "setse" | No SKQD code exists. ffsim has the building blocks; writing it takes about a day. Cheap at 10o; about 1 h per geometry at 14o [est]. "setse" is ambiguous (§5). | reference state and time step; **what "setse" is** (CIPSI? QSE?) |

Suggested order, detailed in §6:
1. Cost engineering that leaves results unchanged (exact PT vectorized, rotation warm start, per-round timers).
2. The LUCJ arms (small, independent).
3. The 22e16o laptop path (largest; starts with the O-32 fix, which also speeds up the 14o warm-ups).
4. SKQD, once "setse" is clear.

## 1. What blocks Fe2S2 (22e,16o) on the laptop

**Scale of the problem.**
- **The space** [meas]:
  - Singlet FCI over all 19,079,424 determinants took 388 s with single-threaded PySCF (`hamiltonians/Fe2S2/FFP/fe2s2_22e16o_run.log`).
  - S = 1 lies only 1.33 mHa above S = 0, so spin targeting is mandatory, as the rule already says.
- **Labels by seniority** [code]:

  | seniority s | 0 | 2 | 4 | 6 | 8 | 10 |
  |---|---|---|---|---|---|---|
  | labels | 1 | 120 | 1,820 | 8,008 | 12,870 | 8,008 |
  | determinants per label | 4,368 | 2,002 | 1,320 | 900 | 560 | 252 |

  That is 30,827 labels in all. Each determinant has 4,235 single and double excitations [est], against 2,835 at 14o.
- **The exact target** [meas, CASCI carve]: 12,859 sectors and 6.2M determinants reach chemical accuracy. Redo this on the
  CASSCF(22,16) carve, `fe2s2_22e16o_casscf_FCIDUMP_20261009`, which is the one worth running (unsolved README row 10).
- **Rule of thumb:** any step that costs more than this FCI (6.5 min, one core) is overhead.

| object (where) | as written, at 22e16o | fix | changes results? |
|---|---|---|---|
| Pair selection, `select_ia_pairs_parallel.py:302-321` (bug ledger O-32). For every (CSF, pair) it allocates a fresh dense (nCSF+extra)² matrix and makes nCSF Python `Helm_between_CSFs` calls [code]. | ~272k items × 30,827 calls ≈ 1,700 core-days, with a 7.6 GB dense matrix per item [est]. At 14o it already takes 6,600-9,440 s per geometry [meas]. | O-32's own proposal: CSF-CSF elements as CᵀHC with the PyCI sparse Hamiltonian, plus a secular equation per added CSF. Verify the pair order bit for bit against the three 14o window 0-13 caches. | no, if bit-identical |
| Ω_max reference, `per_csf_thetas.py:465-470`. Fe2S2 uses `thetaref10`, and Ω_max = 10 at 22e16o. It runs a dense `eigh` over **every** spin coupling at seniority 10 [code]. | 8,008 × 42 = 336,336 CSFs; a dense 336,336² matrix is 905 GB [est]. | Davidson in the seniority-10 determinant space (2.0M determinants), with a masked full-space sigma at ~10-20 s each [est]. | no (same lowest state, to tolerance) |
| `make_Uvec_full`, `utilcsf.py:3472-3518`, allocates dense `Umat_total` and `Vmat_total`, which `main.py:359` throws away [code]. | ~246 GB per array [est]. | Do not allocate them. | no |
| UCSF cache, `csf_ucsf_cache.py`: float64 occupation rows plus a JSON key per determinant [code]. | ~4.9 GB on disk, ~8 GB in RAM [est]. | α/β uint64 strings, ~0.3-0.5 GB; bump the cache format version. | no |
| Admission residual, `pyci_coupling_to_bag` (`utils_sample_reallocation_optimized.py:996-1040`): one unbatched operator over bag × (bag ∪ candidate supports) [code]. | ~7 GB per copy at a 1e5 bag, ~34 GB at 5e5, with 2-3 copies alive [est]. | Batch by label (the candidate-proposals branch already does this offline), or use one full-space sigma (§2). | no |
| Exact-PT allocation loop (`:1174-1276`). | ~1-2 days per scored round [est]. | The same residual plus h_dd, vectorized (§3). | no (to rounding) |
| Round and final diagonalization: PyCI `sparse_op`, explicit, 16 B per stored element [code]. | Fine up to ~1e6 determinants; ~35 GB at 3e6 [est]. Chemical accuracy needs millions. | Above ~1e6 determinants, a matrix-free solve: masked full-space Davidson at ~10-20 s per iteration and ~1-2 GB. | no |
| Rotation: 20 macro-iterations, each rebuilding the operator and solving cold [code]. | ~45 min at 5e5, 3-4 h at 2e6, over 24 GB [est]. | Warm start plus the matrix-free solve. | no |

**Consequence.** Even an ideal proposal policy leaves the first three rows. The proposals reach scoring only after the whole pool is
built, and they are intersected with it (`main.py:1992-2005` and `utils:577-582` in the worktree [code]).

**A caveat for the paper** if any "full-space sigma" route is used. It is an implementation that works while the FCI vector fits in
memory (153 MB here). Cost claims must then rest on shots and subspace dimension, not on wall time.

## 2. Candidate-sector proposals: recommendation

**What exists.**
- Worktree `../seniority-sqd-candidate-proposals`, branch `candidate-proposals` (16a00eed, b90e3bcb, 3e553d04). It has
  uncommitted edits to two experiment scripts and 840 MB of local data.
- It implements four generators in `candidate_sector_proposals.py`, with `main.py` flags off by default:
  - P1: all determinant-connected labels, about today's envelope;
  - P2: heat-bath screening, max_j |H_dj c_j| > ε;
  - P3: Hamiltonian-term masks. This is your "Pauli term flip": b = a XOR f_l, where bit p of f_l is set iff the term P_l
    anticommutes with Z_pα Z_pβ;
  - P4: bounded sampled proposals.
- Its report, `docs/unsolved/2026-10-15_candidate_proposals_offline.md` in that worktree, covers N2 10o/14o only.
  - All policies admitted the same labels and gave bit-identical energies in 54 paired runs.
  - Admission scoring cost 0.3-13 s per run.

**What each policy would do at 22e16o.**
- **P3, term masks: drop it.** I counted the mask catalog on both 22e16o FCIDUMPs [meas].
  - At tolerances 0, 1e-10 and 1e-6 Ha there are 1,940 masks. That is every weight-2 mask (120) and every weight-4 mask
    (1,820), so P3 reaches every label within open-shell distance 4: exactly today's envelope.
  - It prunes only at 1e-4 (1,320-1,364 masks) or 1e-3 (192-229). At those tolerances it ignores psi_0 entirely.
  - The reason: these orbitals have no point-group zeros, so every orbital quartet has a non-negligible integral.
  - On N2 it saved work only from a single seed label.
- **P4, bounded: drop it.** On N2 14o 2.50 Å it lost admitted labels (recall 0.17-0.46 at B = 100-300).
- **P1** is the envelope with a different enumeration. PyCI `add_hci` has no sorted-integral screening, so its time scales as
  bag × 4,235 for any ε.
- **P2, heat-bath** is the only policy whose set shrinks when psi_0 is compact. It is untested on Fe2S2. On N2 14o, ε = 1e-4 still
  handed 80 % of the support determinants to scoring, so the pruning was modest even there.

**Recommendation.**
1. **Admit by D_res, then build.** D_res is ‖r‖² over the label's whole M_S = 0 determinant set. It never reads the UCSF coefficients
   (`support_residual_norm`, `utils:1046-1051`, [code]), so a label can be scored and admitted before its UCSF exists. D_2state needs
   the UCSF's ⟨U|H|psi_0⟩ and ⟨U|H|U⟩, so it cannot. The headline is already D_res > 1e-6 Ha².
2. **At 22e16o, score every label from one full-space sigma.**
   - Embed psi_0 in the 19.1M-determinant vector and form σ = H psi_0 with PySCF `contract_2e` (~10-20 s, under 1 GB [est]).
   - Sum σ_d² over the external determinants, grouped by label (bit p = n_pα XOR n_pβ).
   - That gives the exhaustive table, so the proposal policy does not matter for cost at this size. The same σ gives the exact-PT
     numerators.
   - Required check: phase and order conventions. Convert psi_0 to PySCF's string order and sign, then compare against PyCI's
     `ucsf_support_residuals` on N2 10o. The Helm/PyCI gauge mismatch is a known trap.
3. **Keep P2 as the scalable path** for spaces whose FCI vector does not fit, with a batched residual. Default ε = 1e-4 Ha, pending
   the Fe2S2 checks in item 5.
4. **UCSFs only for admitted labels.** Today the pair order of a UCSF depends on the Hamiltonian among *all* pool CSFs: the lowest
   root of the enlarged matrix in `select_ia_pairs_parallel.py`. Two routes:
   - (a) Keep that definition and make it cheap with the O-32 fix. The 30,827-CSF matrix is 7.6 GB dense and its eigendecomposition
     takes about 1 h [est]: borderline on the laptop.
   - (b) A local pair-order rule. This changes the UCSF definition, so check UCSF overlaps against the cached N2 14o and Fe2S2 10o
     pools before adopting it.

   Start with (a); go to (b) only if (a) does not fit.
5. **Offline checks before any end-to-end 22e16o run.**
   - Fe2S2 10o with its existing pool (port the offline driver).
   - 22e16o with a frozen psi_0 (for example, the seniority-10 reference): the exhaustive D_res table (one sigma) against P2 at
     ε ∈ {1e-5, 1e-4, 1e-3}. Report recall of the D_res > 1e-6 set and the number of determinants scored.

**Porting the branch.**
- The branch is 3 commits ahead of and 41 behind main.
- A dry-run three-way merge gives 17 conflict hunks: `main.py` 9, utils 7, README 1. Main's `--export_subspace_ground_states`
  (c30e8b4f) duplicates the branch's `--export_per_round_reference_states`.
- Port estimate: 3-5 h. Keep the module and its tests, put the proposer before `_connected_candidates` and the psi_0-angle rebuild,
  and drop the branch's export in favour of main's.
- Your rule is that a stale branch's leftovers go straight onto main; committing needs your OK.

## 3. The rate-limiting step (measured)

**Sources.**
- 15,252 sweep records from 2026-10-21 onward: the N2 14o and 10o and Fe2S2 10o end-to-end studies, plus the 10-24 reruns.
- Code revisions 089967b9, 6360ae82, 332f496b and 39be7b9e, each with its launch diff.
- One thread per process, 2-6 processes at once.
- `[TIMING] total` is printed *before* the rotation (`main.py:2367` vs `:2389`), so the stored totals exclude it. Rotation time below is
  execution time minus total.

Median seconds per cell. "Sampling" is the whole `adaptive_sampling` stage: rounds, round solves, admission and allocation scoring.

| cell (N2 14o window 0-13 unless stated) | sampling | of it: psi_0-angle rebuild | final diag | rotation | total | D |
|---|---|---|---|---|---|---|
| 1.10 Å, 1e5, R = 3, headline (psi_0 angles, D_res > 1e-6, exact PT) | 266 | 205 | 2 | 66 | 338 | 30k |
| 2.50 Å, 1e7, R = 3, headline | 612 | 192 | 12 | 470 | 1,099 | 155k |
| 2.50 Å, 1e8, R = 3, headline | 835 | 199 | 20 | 748 | 1,610 | 246k |
| 2.50 Å, 1e8, R = 5, headline | 7,458 | 251 | 29 | 1,249 | 8,743 | 308k |
| 2.50 Å, 1e8, R = 3, residual-norm allocation | 225 | | 20 | 710 | 962 | 256k |
| 2.50 Å, 1e8, uniform baseline | 287 | | 45 | 1,862 | 2,203 | 494k |
| Fe2S2 10o, 1e7, R = 3, psi_0 exact PT | 32 | | 0.6 | 21 | 54 | 13k |
| N2 10o 1.50 Å, 1e7, R = 3, psi_0 exact PT | 16 | | 0.2 | 8.5 | 25 | 8.8k |

**Findings.**
1. **The exact-PT allocation scorer** is the largest cost wherever it is the allocator.
   - Cost model: time ≈ c Σ_r N_cand,r × D_{r−1}, where N_cand,r is the number of candidates scored in round r and D_{r−1} the bag
     size after the previous round. c = 27-41 ns in all 40 14o cells (`pt_cost.csv`).
   - Cause at 14o: a per-candidate, bag-wide numpy comparison (`utils:971`) inside a Python loop (`:1248-1276`). At 10o, scalar
     `Helm_between_SDs` calls dominate instead (`:977-981`).
   - R = 5 costs about 10× R = 3 because rounds 4-5 score 0.35-0.69M candidates against bags of 150-300k.
   - Fix, leaving results unchanged:
     - take r = H psi_0 from the PyCI operator the residual-norm scorer already builds, and h_dd from its diagonal;
     - exact PT is then one vector expression, Σ |r_d|²/(h_dd − E_0) with the same intruder skip;
     - apply the same coefficient floor (`COEFF_CUTOFF`) to psi_0 first.

     Results then match up to summation order. Verify scores and integer allocations on a few cells. This is the 10-22 memory note
     ("exact PT cost = implementation"), now quantified.
2. **The rotation** dominates whenever the allocator is cheap.
   - `micro_casscf` runs 20 macro-iterations. Each builds RDMs (`orbital_rotation_utils.py:426`), a *new* `pyci.sparse_op`
     (`:395`) and solves cold (`:396`; with spin targeting it also rebuilds S² and starts ARPACK from a random vector).
   - That makes it 30-43× the final diagonalization. Two operators stay alive during it (`main.py:2349` plus `op_rot`): that is the
     post-processing memory peak.
   - **It is not converged at the cap.** I parsed the 258 N2 14o end-to-end records (`rotation_convergence.csv`); all reach 20
     iterations.
     - The 20th step still gains a median 0.013 mHa (max 0.62).
     - The energy still to come after iteration 10 is a median 0.19 mHa (p90 0.84, max 9.7).

     So lowering the cap costs energy. A warm start leaves the target unchanged and should remove most of the solve time
     (unmeasured). A faster-converging optimizer is a science choice.
3. **The psi_0-angle rebuild** costs 165-260 s per 14o run, flat in shots; `compute_per_csf_thetas` is 110-155 s of it. Profile it
   before touching it. It grows about 20× at 22e16o [est].
4. **Round solves, draws, admission and enrichment are not the bottleneck.** Together they are bounded by the fixed-angle
   uniform_sectors sampling stage: 4.5-41 s at 14o, 1-4 s at Fe2S2 10o.
5. **The one-time warm-up** takes 6,600-9,440 s per geometry at 14o (O-32) and is cached.

**On "HCI-style" and "semistochastic HCI."** The dominant step is an Epstein-Nesbet PT2-like sum over unseen determinants, which is
what SHCI's semistochastic PT2 targets. At 10o-22e16o a deterministic vectorized sum suffices: the PyCI residual at 14o, the
full-space sigma at 22e16o. Stochastic PT2 is only needed when neither fits in memory. Subspace construction itself (sampling plus
round solves) is cheap.

**Instrumentation to add** (results unchanged). There are no per-round timers today.
- Write per-round seconds to `round_summary` for:
  - the admission rebuild and scoring (`utils:666-670`, `:1158-1159`);
  - allocation scoring (`:733-753`);
  - draws (`:781-828`);
  - enrichment (`:832-839`);
  - the round solve (`:866-885`), split into `op.update` (`:2293`), S² (`:2084`) and `eigsh` (`:2102`).
- Add `_checkpoint("orbital_rotation")` after `main.py:2396`, with `total` moved after it, plus timers inside `micro_casscf`.
- Caveat: `rebuild_seconds_*` replays the original run's seconds on a rebuild-cache hit (`psi0_referenced_angles.py:290-333`).

## 4. LUCJ vs UCJ

**Is UCJ a strict superset of LUCJ?** At equal depth, yes. LUCJ is UCJ with the Jastrow entries outside the interaction pairs fixed at
zero, and UCJ(L) ⊂ UCJ(L+1).

**Does that mean better SQD energies?** Not by itself. The inclusion only says that the minimum of a *fixed objective* over UCJ
parameters is at most its minimum over LUCJ parameters. Both premises fail here:
1. **No optimization.** Parameters come from CCSD t2 via double factorization (`standard_sqd.py:161`). ffsim's LUCJ-from-CCSD
   (`optimize=False`) is the UCJ-from-CCSD point with the off-pair entries zeroed, with no refit (`ucj_spin_balanced.py:476-525`). That
   is a different point, not the best LUCJ point, and nothing orders the two.
2. **The SQD energy is not the variational energy.** It depends on which determinants finite shots hit.
   - Peaked distributions waste shots on repeats. Reinholdt et al. (JCTC 2025, arXiv:2501.07231): sampling the exact ground state,
     100× more samples gave only 12× more unique determinants.
   - Lin et al. (arXiv:2511.22476): "expectation-value- and sample-based algorithms prefer different ansatz parameters".

**Literature expectation** (from the literature check; I have not read the papers myself).
- Truncated LUCJ samples worse than UCJ at equal depth:
  - Reinholdt, N2 cc-pVDZ (10e,22o), 2 layers, CCSD parameters: LUCJ is worse overall;
  - Wray et al., arXiv:2512.04962, a cuprate chain: LUCJ needs 10-100× more shots than UCJ.
- A compressed double-factorization refit (`optimize=True`) closes the gap: Lin et al., simulated N2 and [2Fe-2S].
- Jones et al. (2026), at abstract level only: initialization matters little near equilibrium.

**Why test it anyway.**
- Every hardware SQD paper uses truncated LUCJ: one Jastrow layer, CCSD parameters, no optimization. That includes Robledo-Moreno
  et al. and their follow-ups. It is the published recipe; by the literature, your UCJ is the stronger baseline.
- If LUCJ comes out worse, the current UCJ curves are the conservative comparison, and an LUCJ curve shows the published recipe.
- LUCJ will not rescue Fe2S2 option A. Its RHF-CCSD state has ~1e-7 overlap with the antiferromagnetic ground state whatever the
  pairs.

**Repo facts** [code]:
- No LUCJ anywhere: no `interaction_pairs`. ffsim 0.0.83 supports it, with `optimize`, `multi_stage_*` and `regularization`.
- **Mislabel.** `studies/fe2s2_10o_end_to_end.toml:780-791` and the UCJ report's §9 row A say "Robledo-Moreno: RHF-CCSD LUCJ",
  but the run is full spin-balanced UCJ at reps 3. The previous draft says "We use the full UCJ", which matches the code. Fix the
  wording regardless.

**Proposed arms.** Declare them before running. Systems: N2 10o at 1.10/1.50/2.50 Å and Fe2S2 10o option A. Settings: 5 replicates,
1e4-1e7 shots, split spins on, unrotated, the same seeds as the UCJ curve.

| arm | connectivity | initialization | n_reps | why |
|---|---|---|---|---|
| L1 | heavy-hex: αα (p,p+1), αβ (p,p) for p % 4 == 0, i.e. (0,0), (4,4), (8,8) at 10 orbitals | truncated (`optimize=False`) | 1 | the published hardware recipe |
| L2 | heavy-hex | truncated | 3 | equal depth to the UCJ curve |
| L3 | heavy-hex | compressed refit (`optimize=True`) | 3 | the best published LUCJ initialization |
| (L4) | square: αβ (p,p) for every p | truncated | 3 | optional middle case |

At 10o split spins saturate the space at ≥ 1e4 shots, so compare at equal dimension as well as equal shots.

**Code** (about 1-2 h, plus sqdlab threading).
- In `standard_sqd.py:161`, pass `interaction_pairs` and `optimize`. Knobs, for example `--ucj_interaction_pairs_connectivity
  {all_to_all,square_lattice,heavy_hex}` and `--ucj_compressed_double_factorization`.
- Thread them through `experiments/parameter_sweep_standard_sqd.py`, `sqdlab/registry.py` `UCJ_KNOBS` (with `Default.OMIT`, so
  existing directory names stay), `sqdlab/columns.py`, `load_ucj` (legacy rows read as all_to_all) and `sqdlab/benchmark.py`
  `UCJ_VARIANT`, so that LUCJ and UCJ rows never pool.
- `[benchmark.ucj.curve]` pins one configuration; check that a figure can draw both.
- The pairs index the FCIDUMP's RHF canonical (energy) order.

**Cost:** under 1-2 h for three arms at 10o [est].

## 5. Krylov (SKQD), and "setse"

**SKQD** (Yu et al., arXiv:2501.09702) samples |ψ_k⟩ = e^{−ikHΔt}|ψ_0⟩ for k = 0…d−1 (Trotterized on hardware) and diagonalizes in
the union of the samples. Unlike KQD it needs no overlap matrix.
- **Where it has been run:** impurity models only (61-85 qubits, d = 15, 1e5 shots per state). The paper calls ab initio molecules
  out of reach as presented.
- **Molecular variants:** SqDRIFT (qDRIFT circuits; naphthalene (10e,10o) at about 1 mHa with ~4e4 determinants) and TE-QSCI /
  HSB-QSCI (t ≈ 1 a.u.).
- **What the guarantee assumes:** a sparse ground state and a reference overlap of at least 1/poly. RHF on Fe2S2 10o has 6e-9 overlap
  with FCI, so SKQD from RHF would be another strawman there. A determinant the hardware can prepare is the natural ψ_0: the lowest
  diagonal-energy determinant, or a Néel-type one. That choice is yours.

**Emulation plan** (about 1 day, including sqdlab).
- New `standard_skqd.py`, mirroring `standard_sqd.py`: same CLI shape, sampling over |ψ|², the split-spin solver, the same CSV
  columns. Plus sqdlab knobs, a loader and a benchmark curve, like UCJ.
- Propagation: ψ_k = e^{−iHΔt} ψ_{k−1}, either exactly (scipy `expm_multiply` on `ffsim.linear_operator`, or
  `ffsim.linalg.expm_multiply_taylor`) or with Trotter steps (`ffsim.simulate_trotter_double_factorized`) if the hardware circuit is
  wanted.
- Equal shots per k, summing to the usual budgets.
- Knobs `--krylov_dimension` (d = 10-15) and `--krylov_time_step` (the paper's π/ΔE over the full spectral range vs 1.0 a.u.; the π/ΔE
  rule keeps molecular states near ψ_0).
- **Cost [est]:**
  - 10o: trivial.
  - 14o (4.0M determinants): a few hundred complex products, each two real PySCF sigmas, about 1 h per geometry on one core.
  - 22e16o: 10-20 s per real sigma, so several hours per run.
- **Caveat:** the emulation propagates the FCI vector, the same caveat as exact-state sampling. It measures sample quality per shot,
  like the UCJ baseline.

**"setse"** came through speech-to-text, and I did not guess. Readings, ranked by the literature check:
1. **CIPSI**, a classical selected CI and the natural partner of HCI;
2. **QSE** (quantum subspace expansion), the usual partner of Krylov;
3. Ext-SQD / Ext-SqDRIFT;
4. SHCI;
5. CSE/ACSE.

Tell me which one.

## 6. Order of work for tomorrow

**Morning, no compute, while the queue runs:**
1. Decide: P2 default, admit-then-build route (a) or (b), the Ω_max reference at 22e16o, the LUCJ arms, the SKQD reference and Δt,
   "setse".
2. Approve worktrees (rule: one per investigation, a fresh session, run data in the main folder):
   - **`cost-engineering`** from main HEAD:
     - exact PT vectorized;
     - rotation warm start and freeing the stale operator;
     - per-round timers and the rotation checkpoint;
     - `make_Uvec_full` without the discarded arrays.

     Verify against existing records (identical, or to rounding for exact PT), then time 2-3 N2 14o cells, including one R = 5 cell at
     1e7. **Expected:** the R = 5 headline cells drop from 1-2.5 h to well under an hour [est]. This also makes cost claims
     defensible.
   - **`lucj-skqd-baselines`:** commit the uncommitted sqdlab changes in the main checkout first (report naming, 2026-10-25),
     otherwise the worktree forks sqdlab.
   - **`fe2s2-22e16o-laptop`,** after `cost-engineering` lands. In order:
     1. the O-32 fix (bit-identical pair order on the 14o caches; also cuts the 14o warm-up from 2-2.6 h);
     2. the Ω_max Davidson;
     3. the compact cache;
     4. full-space-sigma residuals and exact PT;
     5. admit-then-build;
     6. the matrix-free final solve;
     7. the offline P2 check of §2 item 5;
     8. one end-to-end cell, probed alone for memory before any concurrency.

**Compute budget [est]:**

| work | budget |
|---|---|
| verification cells | ~1 h on 2 processes |
| LUCJ at 10o | under 2 h |
| SKQD at 10o | under 1 h |
| first 22e16o end-to-end cell | unknown until the warm-up is fixed; measure first |

Nothing here needs the cluster.

**Owner rules that apply:**
- spin targeting always on;
- UCJ baselines with split spins on, unrotated;
- long knob names;
- expensive analyses behind off-by-default flags;
- never `uv run`; use `.venv/bin/python`;
- no commits without asking.
