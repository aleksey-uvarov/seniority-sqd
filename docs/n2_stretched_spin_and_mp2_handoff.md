# Handoff: stretched-N2 follow-up — stabilized Hamiltonians, the 2.50 Å wrong-spin failure, and why MP2 worked

> **Status (2026-09-30): closed.** Outcome, numbers and where the data is: `docs/investigations/2026-09-24_n2_stretched_wrong_spin_and_mp2.md`.

Repo: `/Users/rodrigo/Desktop/my_repos/seniority-sqd` (venv at `.venv`, activate before running).
Follows [en_csf_theta_selfref_investigation_handoff.md](en_csf_theta_selfref_investigation_handoff.md),
which ended on "the seniority-0 `psi_ref` has ~zero overlap with FCI at 2.50 Å; find out what that
does and what a better reference looks like". Everything quantitative below was measured on
2026-09-24. **Nothing from this session is committed** — see "State of the tree" before touching
anything.

## TL;DR

1. **Every 2.50 Å en-csf SQD energy in this repo is the wrong spin state.** On the original
   (saddle-point RHF) Hamiltonian the `qsense_amp_ablation` results are 89 triplets, 9 quintets,
   2 septets out of 100 — none singlet, `|<SQD|FCI>| = 0` — and their "~2 mHa" error is just the
   triplet sitting 1.56 mHa above the singlet. On the stabilized Hamiltonian all 100 are
   septets at 11.75 mHa. The solver returns the lowest root of the sampled subspace with no spin
   targeting, and at 2.50 Å the S = 0…3 manifold spans only ~11 mHa. `spin_info` is now in every
   pp JSONL row; **report ⟨S²⟩ next to every energy**.
2. **Why the subspace ends up high-spin:** the UCSF sampling distribution starves one seniority
   sector the singlet needs, while the high-spin state (compact: one Ω=6 occupation plus
   spin completion) stays fully represented.
   - Original Hamiltonian: **Ω=0 starvation by over-rotation.** EN angles on psi_ref for the
     π→π* pairs are ≈1.37 rad, because the pair-excited CSF lies 89 mHa *below* psi_ref; the
     sequential rotations drain the RHF determinant (FCI weight 0.12) to a draw probability of
     2×10⁻¹⁰.
   - Stabilized Hamiltonian: **Ω=4 hole from zero angles.** The 194 `discarded` (CSF, i, a) rows
     (θ = 0) include the π*ₓ² ↔ π*ᵧ² rotations; 1800 Ω=4 determinants with 13% of the singlet's
     weight have exactly zero draw probability.
3. **MP2 worked at 2.50 Å on the original Hamiltonian (0.29 mHa, genuine singlet) mostly by luck
   of the orbitals.** It has no zero-angle tier, hard-codes π/4 for degenerate orbital pairs
   (the right 50/50 mixing for a dissociating π bond), and its π→π* angles were moderate
   (≈0.26 rad) because the saddle-point RHF has a small π→π* gap (0.23 Ha). On the stabilized
   orbitals that gap is 0.50 Ha and MP2's drawable space also has a triplet ground state.
4. **Stabilizing RHF made 2.50 Å worse, not better**: RHF is 253 mHa lower, but the active-space
   FCI energy is 30 mHa *higher* and the aufbau determinant's FCI weight drops 0.12 → 0.0001.
5. Two code defects found, one fixed (uncommitted, in a worktree): `--enrich_samples` dropped the
   sampled determinant for every seniority-2 input; and **MP2 UCSF generation is
   non-deterministic** (not fixed, cause unconfirmed).

## 1. Stabilized-RHF Hamiltonians

`make_fcidump_and_ccsd.py` gained `--stabilize` (repair an *internally* unstable RHF by rotating
along the stability eigenvector and reconverging until stable), `--no_stability_probe` and
`--dm0_from`; every `--mol` run writes `<name>_scf_provenance.json` and `<name>_dm0.npy`.
`hamiltonians/generate_fcidump_sweep.py` forwards `--stabilize`, `--no-stability-probe`,
`--no-cheating`, `--allow-uhf`, `--chain-dm0` and writes `<name>_run.log`; it also launches the
child with `sys.executable` (a bare `python3` resolved to the system Python, which has no numpy).

Regenerated N2 1.10 / 1.50 / 2.50 Å, cc-pVDZ, 10o/10e, `--no_cheating --stabilize` into
`hamiltonians/N2_at_different_stretch_distances/10o/minimal_example_no_cheating_orbenes_ensure_local_HF_stability/`:

| R (Å) | RHF repair | ΔE_RHF | E_FCI (active space) | vs original | aufbau det FCI weight | |⟨psi_ref\|FCI⟩| |
|---|---|---|---|---|---|---|
| 1.10 | none (FCIDUMP byte-identical) | 0 | −109.0482316 | same | 0.9365 | 0.9677 |
| 1.50 | 1 round | −1.5 mHa | −108.9199308 | +3.1 mHa | — | 0.8252 (orig. 0.8921) |
| 2.50 | 1 round | −253.1 mHa | −108.7267153 | **+30.3 mHa** | **0.0001** (orig. 0.1222) | **0.0083** (orig. 0.3496) |

Both stretched references remain externally (RHF→UHF) unstable. CCSD now converges at 2.50 Å
(it did not before). The 1.50/2.50 FCIDUMPs are different Hamiltonians: compare errors within a
Hamiltonian, never across.

## 2. Stable-HF sweep (QSense-amp ablation) — done

Launchers (untracked, `experiments/ref_scripts/`): `warmup_n2_stable_HF_orbitals_en_csf_sen0_ref_cache_local.sh`,
`run_n2_stable_HF_orbitals_en_csf_sen0_ref_{qsense_amp_ablation,en_bandit_goodturing_ablation}_{sample_only_local,pp}.sh`.
Copies of the `sen0_ref` siblings with the new `HAM_DIR`, a `stable_HF_orbitals` prefix on outputs
and logs, and the **shared** `experiments/N2_sweep/ucsf_cache` (keys hash the FCIDUMP bytes, so no
collision; 1.10 Å legitimately reuses the original entries).

Ran: warm-up → QSense-amp sample-only → pp. Output:
`experiments/N2_sweep/stable_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_sample-only/`,
300 pp rows, all successful. Warm-up tier splits: 1.10 Å `direct=32 donor=3061 discarded=382`;
1.50 and 2.50 Å both `direct=105 donor=3176 discarded=194`. **The Good-Turing stable-HF ablation
has not been run.**

Plots (MP2 omitted — it was run on the original Hamiltonians):
`experiments/N2_sweep/qsense_amp_ablation_plots_stable_HF.py` (wrapper; the base plotting script is
unchanged) → `experiments/Figures_N2_stable_HF_sen0_ref_qsense_amp_ablation_no_MP2/`.

Parallelism: the rolling dispatcher refills per *method-job* (a whole 16-cell grid), so each job's
10M-shot/9-round tail idles its slot. `MAX_CONCURRENT` is now `${MAX_CONCURRENT:-3}` in the
stable-HF QSense sample-only script only (was 2 = `N_METHODS`); this took usage from ~2 to ~13 of
15 cores. A per-cell refill would be better — not done (needs JSONL concurrent-append safety
checked first).

## 3. The 2.50 Å failure, in detail

Scripts: `spin_analysis.py`, `n2_250_{investigation,sampling,missing,reachable}.py` (session
scratchpad; the notebook in §5 reproduces the key numbers). Stabilized Hamiltonian, one 10M-shot
cell (21,582 sampled → 31,775 after `--enrich_samples`):

- All 466 CSFs/UCSFs are pure singlets; their union support is all 56,952 Ω≤6 determinants
  (ceiling 0.16 mHa, singlet). The failure is in the *amplitudes*, not the support.
- 4,880 support entries have exactly zero amplitude; 1,800 are Ω=4, carrying 13% of the FCI
  weight. Traced row-by-row to `tier=discarded`, `c1_reason="csf not connected"` (e.g.
  CSF `2211112000`, pairs 6→7/8/9): > double excitation from psi_ref, and `l_pair_ex=False`
  donors never have orbital 6 doubly occupied.
- Pp subspace: Ω=4 captures 0.315 of 0.445; lowest root = septet at +11.75 mHa, lowest singlet
  +46.95 mHa. Adding all Ω=4 determinants back: singlet +4.84 mHa and lowest. Adding any other
  sector: no effect.
- Exact spin ladder at 2.50 Å (M_s-sector FCI; `fix_spin_` penalties gave unphysical results
  for S>0, don't use them): triplet +1.43, quintet +4.59, septet +10.48 mHa (stab.);
  +1.56 / +4.98 / +11.17 (original).

## 4. Why MP2 worked

Notebook section "Why did MP2 work?" (§5). Key facts:

- MP2 rows predate `spin_info`. Recovered two ways: variationally (a result below the lowest
  triplet energy cannot be S ≥ 1) and by re-diagonalizing one 10M MP2 cell: ⟨S²⟩ = 0.000,
  |⟨SQD|FCI⟩| = 0.9999, reproduces its pp energy exactly.
- `utilcsf.prepare_mp2_amplitudes_actmo`: θ = ⟨aa|ii⟩/(ε_i − ε_a) **used directly as the angle**
  (no arctan); exactly degenerate pairs get a hard-coded π/4; 0 < gap < 1e-5 clipped to π/4. The
  pool is all i < a, so it includes occ–occ and virt–virt degenerate pairs (π↔π, π*↔π*).
- Drawable (expected count ≥ 1 at 10⁷ shots, uniform allocation) FCI weight at 2.50 Å:

| | zero-amp. entries | drawable weight | Ω=0 drawable / sector | subspace ground state | lowest singlet |
|---|---|---|---|---|---|
| original, MP2 | 0 | 0.9996 | 0.410 / 0.410 | 0.92 mHa, singlet | 0.92 |
| original, en-csf | 4880 | 0.815 | 0.226 / 0.410 | 2.64 mHa, triplet | 60.3 |
| stab., MP2 | 0 | 0.852 | 0.381 / 0.526 | 2.89 mHa, triplet | 63.9 |
| stab., en-csf | 4880 | 0.863 | 0.526 / 0.526 (Ω=4 0.314/0.445) | 12.2 mHa, septet | 49.3 |

At 1.10 and 1.50 Å both sources draw ≥ 99.6% of the FCI weight and every ceiling is a singlet.

## 5. Notebook

`notebooks/on_picking_a_good_reference_state_v2.ipynb` (untracked; pre-session copy saved as
`on_picking_a_good_reference_state_v2.BACKUP.ipynb` in the session scratchpad only — not in the
repo). Executed end to end, exit 0, ~35 min (DMRG SU2 + SZ scans over 6 geometries dominate).
Changes: `*_stab` keys added to `GEOMETRIES` (every loop picks them up); figures widened and
relabelled; new section "Why did MP2 work?" (cells: converged spin per condition, SQD-solution
re-diagonalization, UCSF distribution analysis, draw-probability figure
`mp2_vs_encsf_draw_probability.{pdf,png}`, rotation-angle comparison, findings).

**Stale in the older cells** (not fixed — the author's text):
- The opening table's n2_2_50 row (`E_ref −108.262609`, overlap 0.0020) describes psi_ref
  `2202220000` from *before* d5f0eabf. Current psi_ref at 2.50 Å is the aufbau `2222200000`,
  `E_ref −108.119753`, overlap **0.3496** (stab.: 0.0083).
- The cross-check cell after the sector analysis ("Expect: `info["E_ref"]` == lowest `E_diag` of the
  catalog") now prints a mismatch at n2_2_50 for the same reason (−108.1198 vs −108.2626); it
  prints, it does not assert.
- The DMRG "Result" markdown still carries `[AUTHOR: rerun here …]` review numbers.

## 6. Spin-enrichment fix + between-round spin completion (worktree, uncommitted)

Worktree `.claude/worktrees/enrich-spin-completion`, branch `enrich-spin-completion` (from
752b740b). **Not merged; nothing run with it.**

- `utilcsf.check_and_enrich_ucsf` now enumerates all C(k, n_up) same-M_s arrangements directly,
  input first. The old `recursive_flips` path returned only the last flip generation: for k = 2
  the sampled determinant was dropped (214 of 813 Ω=2 occupations incomplete in the 2.50 Å pp
  set). k ≥ 4 unchanged (verified identical sets for k = 4…10).
- Opt-in `main.py --enrich_between_rounds` / sweep `--enrich-between-rounds true`:
  `adaptive_sample(enrich_fn=...)` spin-completes each round's new determinants before the
  round's diagonalization. The EN oracle scorer skips enrichment-only determinants as candidates
  (`ctx.extra['enrichment_only_decimals']`, empty without the flag → old behaviour). Round
  summary CSV gains `enriched_this_round`; filenames get `_enrichrounds`; sweep `config_to_key`
  treats absent ≡ False (old rows still dedup).
- `test_suite/test_spin_enrichment.py`: 19 tests, all pass.
- **This does not fix 2.50 Å by itself** — the pp set was already spin-complete at Ω = 4, 6 and
  the septet was still lowest. It makes each round's ψ₀ spin-pure, not a singlet.
- Every existing pp result used the buggy enrichment; a re-run with the fix will shift Ω=2
  content slightly.

## 7. MP2 UCSF generation is non-deterministic

Two cold-cache generations of the n2_1_10 MP2 UCSFs, identical inputs, current code: identical
supports, but 342 of 466 UCSFs differ, by up to 0.12 in |c|. The sweep's 2026-09-22 cache entry
differs from both by the same amount. Likely cause (unverified): `select_ia_pairs_parallel`
sorts each CSF's selected pairs by energy improvement; degenerate orbitals make those ties at
noise level (ground-state solver), and pair rotations sharing an orbital do not commute, so the
application order changes the result. en-csf determinism was not checked. The notebook's
original-geometry MP2 analysis uses the sweep's own cache entries (what was actually sampled);
stabilized MP2 entries are one draw of current code.

## Recommended next steps (in order)

1. **Spin targeting in both diagonalizations** (round-by-round scorer and final pp): H + λ(Ŝ² −
   S(S+1)), or several roots + pick the target S. Without it, any stretched result can silently be
   the wrong state. Needs a sparse Ŝ² over an arbitrary determinant list (pyci may not provide one).
2. **No θ = 0 for degenerate-partner rotations** in en-csf: adopt MP2's π/4 rule for degenerate
   pairs, or `l_pair_ex=True` donors (the donor docstring already measures full pair coverage with it).
3. **Bound psi_ref's own direct angles** (the ±π/4 clip already applied to donor seeds) so
   near-degenerate / lower-lying pair partners cannot drain the reference determinant.
4. Make MP2 (and check en-csf) UCSF generation deterministic — stable tie-break on the pair sort.
5. Merge `enrich-spin-completion`; then re-run 2.50 Å (both Hamiltonians) with 1–3.
6. Reconsider the reference at stretched geometries: one aufbau determinant with 10⁻⁴ weight
   cannot anchor perturbative angles. Candidates: multi-determinant psi_ref, natural orbitals,
   or keeping the saddle-point orbitals (a better active space here despite the higher RHF energy).

## State of the tree

Main checkout (branch `en-csf-psi-ref-space-consistency`), uncommitted, from this session:
- `make_fcidump_and_ccsd.py` — `--stabilize` etc. (authored before this session). **Bug:**
  `freeze_reference_from_fcidump` lost its `dm = scf_result.make_rdm1(mo_coeff, mo_occ)` line;
  `--freeze_orbitals` will raise NameError. Fixed in the pool-generation worktree copy only.
- `experiments/parameter_sweep_naive_grid_search.py` — THETA regex now requires `discarded=`
  (pre-session edit). Breaks 3 tests in `test_sweep_en_csf.py` whose fixture lines lack it
  (pass at HEAD).
- New/untracked: the stable-HF launchers, the stabilized Hamiltonian folder, the plotting wrapper
  and figure folder, the notebook, this doc.

Worktrees:
- `.claude/worktrees/en-csf-pool-generation-bug-222e3f` — `generate_fcidump_sweep.py` threading +
  `make_fcidump_and_ccsd.py` copied from the main checkout with the `dm` line restored.
- `.claude/worktrees/enrich-spin-completion` — §6.

Tests: at HEAD, 8 failures in `test_per_csf_thetas.py` (pre-existing, more than the 2 the previous
handoff listed); plus the 3 THETA-regex failures above in the main checkout.

## Gotchas

- **`.git/index.lock` (empty, dated 2026-09-24 02:38) is stale** — no git process holds it. Every
  launcher's `git add -f` of results fails silently-ish (`WARNING: git add -f failed`), so none of
  this session's results are staged. Remove the lock, then `git add -f` the output dirs.
- `main.py` and `experiments/parameter_sweep_naive_grid_search.py` are **pure CRLF**. Python
  text-mode rewrites convert them to LF and produce whole-file diffs; edit in binary mode or with
  CRLF-aware tools.
- MP2 cache entries now exist with `orbene_source="auto"` (generated for the notebook) next to the
  sweep's `"sidecar"` ones, for the same FCIDUMP. Both read the same sidecar file; prefer
  `"sidecar"` when matching (the notebook's `load_ucsfs` does).
- Old MP2 JSONL rows have no `spin_info`; derive spin variationally or by re-diagonalizing.
- `nbconvert --execute --inplace` writes the whole notebook at the end — don't save the same
  notebook from VS Code while it runs.
- Sweeps: the rolling dispatcher's `MAX_CONCURRENT` only changed in one script; the Good-Turing
  stable-HF sample-only still uses 2.
