# Handoff: adaptive sector generation, and Fe2S2 (22e,16o) on the laptop

Written 2026-10-25 22:00 for a fresh session (owner's choice). Git-ignored like every `docs/handoff_*.md`. The paste-ready
prompt is §8. Background and measurements: `docs/handoff_2026-10-26_proposals_bottleneck_lucj_krylov.md` §1-§3 (the
2026-10-25 night plan; its §4-§5 were done on branch `lucj-and-krylov-sample-quality`).

## 0. Status (update in place)

| item | value |
|---|---|
| Start commit | main `39be7b9e` (the main checkout has other sessions' uncommitted `sqdlab/`, `studies/` and docs edits; a worktree from HEAD does not see them, which is fine here) |
| Branch / worktree | proposed: `adaptive-sector-generation-22e16o` / `../seniority-sqd-adaptive-sector-generation-22e16o` (pasting §8 approves creating it) |
| Data | main folder `experiments/adaptive_sector_generation_22e16o_2026-10-26/`, symlinked into the worktree |
| Phase A (offline test) | not started |
| Phase B (engineering) | not started |
| Phase C (first end-to-end 22e16o cell) | not started |

## 1. Goal

Run Fe2S2 (22e,16o) through the sector pipeline on the 24 GB laptop, with sectors generated adaptively (proposed, scored,
admitted, and only then built), instead of waiting days on the cluster. Choose the proposal policy with data.

## 2. What is known (verify before relying on it)

**System.** Use the singlet CASSCF(22,16) carve `hamiltonians/Fe2S2/FFP/fe2s2_22e16o_casscf_FCIDUMP_20261009` (committed). It is
9.9 mHa above the (30e,20o) DMRG; the CASCI carve is 141.5 mHa above (unsolved README row 10).
- 19,079,424 M_S = 0 determinants. Singlet FCI took 388 s with single-threaded PySCF (`hamiltonians/Fe2S2/FFP/fe2s2_22e16o_run.log`;
  PySCF here has no OpenMP, `lib.num_threads() = 1`).
- S = 1 lies 1.33 mHa above S = 0, so spin targeting is mandatory (owner rule anyway).
- Labels (sets of singly occupied orbitals), by seniority s = 0, 2, 4, 6, 8, 10:

  | s | 0 | 2 | 4 | 6 | 8 | 10 |
  |---|---|---|---|---|---|---|
  | labels | 1 | 120 | 1,820 | 8,008 | 12,870 | 8,008 |
  | determinants per label | 4,368 | 2,002 | 1,320 | 900 | 560 | 252 |

  That is 30,827 labels; each determinant has 4,235 single and double excitations.
- Exact-state target (CASCI carve, `docs/unsolved/README.md` "Implications"): 12,859 of the 30,827 sectors (6.2M determinants)
  for chemical accuracy. If that holds for the CASSCF carve, "admit, then build" saves at most about 2.4× in sector builds, while
  the bag must reach millions of determinants. Redo the count on the CASSCF carve.
- Caches in `hamiltonians/Fe2S2/FFP/seniority_cache/`: FCI vectors (`ground_state_*.npz`, the 153 MB one is a 22e16o FCI vector;
  check which carve) and 175 `seniority_truncated_ground_state_*` results, possibly including a {10}-sector state. The solver is
  `hamiltonians/N2_at_different_stretch_distances/14o/utils_gs_sector_seclection_cheating.py`. **Never edit it**: its source is
  part of every cache key (memory note).

**What blocks the pipeline at 22e16o** (code facts from the 2026-10-25 night audit; the estimates are arithmetic):
- Pair selection (`select_ia_pairs_parallel.py:302-321`, bug ledger O-32). For every (CSF, pair) it builds a fresh dense
  (nCSF+extra)² matrix and makes nCSF Python `Helm_between_CSFs` calls: about 272k items × 30,827 calls, an estimated ~1,700
  core-days. Already 6,600-9,440 s per geometry at N2 14o.
- The Ω_max reference (`per_csf_thetas.py:465-470`): a dense `eigh` over all 336,336 seniority-10 CSFs, 905 GB.
- `make_Uvec_full` (`utilcsf.py:3472-3518`) allocates dense `Umat_total`/`Vmat_total` (~246 GB each), which `main.py:359` discards.
- UCSF cache storage: float64 occupation rows plus JSON keys, ~8 GB in RAM.
- The admission residual `pyci_coupling_to_bag` (`utils_sample_reallocation_optimized.py:996-1040`): one unbatched bag ×
  candidates operator, ~7 GB at a 1e5 bag and ~34 GB at 5e5.
- The exact-PT loop (`:1174-1276`): a per-candidate Python/numpy loop, ~1-2 days per round.
- The PyCI explicit sparse solve: fine below ~1e6 determinants, ~35 GB at 3e6.
- The rotation: 20 cold re-solves with operator rebuilds. Not converged at 20 (last step median 0.013 mHa at 14o).

**Proposal policies.** Worktree `../seniority-sqd-candidate-proposals`, branch `candidate-proposals`, module
`candidate_sector_proposals.py`; report `docs/unsolved/2026-10-15_candidate_proposals_offline.md` there.
- **State of the branch:** 3 commits ahead of main and 41 behind; a dry-run merge gives 17 conflict hunks (`main.py` 9, utils 7,
  README 1). Main's `--export_subspace_ground_states` duplicates the branch's `--export_per_round_reference_states`.
- **On N2 10o/14o:** all four policies admitted identical labels with bit-identical energies, saving seconds.
- **At 22e16o:**
  - P3 (Hamiltonian-term / Pauli masks) prunes nothing: every one of the 1,940 weight-2 and weight-4 masks is present at
    tolerance ≤ 1e-6. It has 1,320-1,364 masks at 1e-4 and 192-229 at 1e-3, and at those tolerances it ignores psi_0.
  - P2 (heat-bath, max_j |H_dj c_j| > ε) is the only policy that adapts to psi_0. On N2 14o, ε = 1e-4 still handed 80 % of the
    support determinants to scoring.
  - P4 (bounded) lost admitted labels.
- **Key fact:** D_res = ‖r‖² over a label's whole determinant set and never reads the UCSF coefficients
  (`support_residual_norm`, `utils:1046-1051`). Admission by D_res can therefore happen before any UCSF is built. D_2state needs
  the UCSF.
- **Full-space route:** while the FCI vector fits (153 MB here), one PySCF `contract_2e` of psi_0 embedded in the full space gives
  r_d for every determinant, so D_res for all 30,827 labels and the exact-PT numerators come at once (~10-20 s per sigma,
  estimated from the FCI time). Converting psi_0 to PySCF's string order and sign is a known trap (Helm/PyCI gauge memory note);
  test it against PyCI.

## 3. Phase A: offline test (no pipeline change; laptop; ~2-4 h)

The question: at 22e16o, from a realistic psi_0, how many labels does admission need, and does a proposal policy find them at
lower cost?
1. **Full-space residual helper,** in a new module, with tests. It embeds a determinant-list psi_0 (PyCI or interleaved
   convention) into a PySCF FCI vector, applies `contract_2e`, and returns D_res per label (grouped by α XOR β, external
   determinants only) plus the EN numerators. Acceptance: it equals PyCI `ucsf_support_residuals` D_res to 1e-10 relative on
   Fe2S2 (10e,10o) and N2 (10e,10o), using existing caches and a frozen psi_0 from any exported round state
   (`--export_subspace_ground_states` outputs exist from 2026-10-24).
2. **psi_0 at 22e16o (CASSCF carve).**
   - (i) The seniority-10 sector's lowest singlet: the Ω_max reference, and the natural round-1 psi_0 when seeding from {10}.
     Look for it in `seniority_cache/` first; otherwise compute it with a matrix-free masked Davidson (singlet-targeted). It must
     be singlet: check ⟨S²⟩.
   - (ii) To mimic a sampled bag, the top-k determinants of (i) or of FCI, with k ∈ {1e4, 1e5}, re-solved in that subspace.
     Declare k before running.
3. **Exhaustive table:** D_res for all 30,827 labels from each psi_0. Report:
   - counts above 1e-6 and 1e-8 Ha² (the headline threshold is 1e-6), split by seniority;
   - the support determinants these labels bring;
   - wall time and peak memory (`top -o mem`, not `ps`).
4. **Proposal recall and cost** against that table: P2 at ε ∈ {1e-5, 1e-4, 1e-3} Ha and P3 at tolerance ∈ {1e-6, 1e-4, 1e-3}.
   - Recall of the D_res > 1e-6 set, labels proposed, and generation time and memory.
   - Run the generators from the candidate-proposals worktree read-only, or copy only the generator functions. Note that
     `pyci.add_hci` has no integral screening, so its time scales with bag × 4,235.
5. **Write-up** (`docs/unsolved/<date>_adaptive_sector_generation_22e16o_offline.md` on the branch). Does admit-then-build pay at
   22e16o? Is the full-space exhaustive table enough at this size, making a proposal policy unnecessary? Which policy for
   larger systems?

## 4. Phase B: engineering (results unchanged; ~1-2 days; after Phase A, or in parallel only if the owner says so)

Each step has a verification gate. Do not touch `utils_gs_sector_seclection_cheating.py` or `sqdlab/dmrg.py` (cache keys).
1. **O-32:** CSF-CSF elements as CᵀHC through the PyCI sparse Hamiltonian, plus a secular equation per added CSF. Gate: the pair
   order is bit-identical on the three N2 14o window 0-13 UCSF caches. At 22e16o the 30,827-CSF matrix is 7.6 GB dense and its
   eigendecomposition takes about 1 h (estimate): borderline, so measure it.
2. **Ω_max reference by Davidson** instead of the dense `eigh`. Gate: the same state to tolerance on Fe2S2 10o.
3. **`make_Uvec_full`:** stop allocating the discarded arrays. Gate: identical cache contents.
4. **Compact UCSF cache** (α/β uint64 strings, versioned format). Gate: identical loaded states.
5. **Exact PT vectorized** on the residual operator plus h_dd, with the same coefficient floor and intruder skip. Gate: scores to
   rounding and identical integer allocations on several 10o/14o cells. This alone takes the R = 5 14o cells from 1-2.5 h to well
   under an hour (estimate).
6. **Batched or full-space admission residual,** and admit-then-build, so UCSFs are built only for admitted labels. This needs
   the owner's pair-order decision (§6).
7. **Matrix-free final and round solve above ~1e6 determinants** (masked full-space Davidson, singlet-targeted), and a
   warm-started rotation.
8. **Per-round `[TIMING]` checkpoints** (list in the night plan §3), with `total` printed after the rotation.

## 5. Phase C: first end-to-end 22e16o cell

One cell, spin targeting on, seeded from {10}, one budget, probed alone for memory. Pick R, budget and thresholds with the owner
first. The sketch `studies/fe2s2_22e16o_growth.toml` targets the CASCI carve and is on hold: switch it to the CASSCF carve and the
full window.

## 6. Decisions waiting on the owner

- **Proposal default:** P2 heat-bath at ε = 1e-4, or none (exhaustive full-space table) at sizes where the FCI vector fits.
  Decide after Phase A.
- **Pair order under admit-then-build:**
  - (a) keep today's global order, which depends on all pool CSFs and is made cheap by the O-32 fix; or
  - (b) a local per-label rule. That changes the UCSF definition, so validate overlaps on the cached N2 14o and Fe2S2 10o pools.
  - Recommendation: (a) first.
- **The Ω_max reference at 22e16o:** the Davidson state (no science change), or another `theta_ref`.
- **Whether the full-space route is acceptable for the paper.** The wall time then scales like FCI, so cost claims must rest on
  shots and dimension.

## 7. Rules (owner, from memory)

- Ask before creating any branch or worktree (pasting §8 is the approval for this one).
- One investigation per worktree and fresh session; run data in the main folder, with the worktree symlinking to it.
- Never use `uv run`; use `.venv/bin/python` (symlink the venv).
- No commits, pushes or merges without asking. On 2026-10-25 the LUCJ/SKQD work was committed to its own branch because the owner
  asked for it "in a new branch"; ask whether the same applies here.
- Long, descriptive knob names; expensive analyses behind off-by-default flags; never delete data or rerun reported results
  unless asked.
- Spin targeting always on.
- Laptop concurrency:
  - at most 5-6 cheap processes or 2 expensive ones;
  - measure memory with `top -o mem`;
  - use `caffeinate -is -w <pid>` for unattended runs (the Mac sleeps after 1 min);
  - check `pmset -g batt` and tell the owner before a long run on battery.
- Per-condition values, not ranges; define terms; lean tables. Report failures as failures.

## 8. Paste-ready prompt

```text
Read docs/handoff_2026-10-26_adaptive_sector_generation_22e16o.md (main folder) and the files it cites, then AGENTS.md. Create the
worktree it proposes (branch adaptive-sector-generation-22e16o from main 39be7b9e at
../seniority-sqd-adaptive-sector-generation-22e16o; symlink .venv and the data directory
experiments/adaptive_sector_generation_22e16o_2026-10-26 from the main folder). Do Phase A only: the full-space residual helper
with its PyCI acceptance test, the 22e16o psi_0 (singlet, CASSCF carve), the exhaustive D_res table, and P2/P3 recall and cost.
Declare k and the epsilon/tolerance grids in a DECLARED_DESIGN.md before running. Measure memory before any concurrency. Write
the Phase A report, update §0 of the handoff, and stop for my decisions in §6 before starting Phase B.
```
