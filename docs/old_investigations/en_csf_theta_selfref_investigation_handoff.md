# Handoff: EN-CSF reference-state investigation — coverage bugs fixed; headline finding is that the reference itself is the problem at stretched N2

> **Status (2026-09-30): closed.** Outcome and where things are: `docs/investigations/2026-09-23_en_csf_reference_state_and_donor_coverage.md`.

Repo: `/Users/rodrigo/Desktop/my_repos/seniority-sqd` (venv at `.venv`, activate before running).
Continues a chain of prior sessions (see "Prior sessions" below for that history). Everything
quantitative in the "This session" section was measured today unless marked otherwise. **Nothing
in this investigation is committed** — `per_csf_thetas.py`, `main.py`,
`experiments/parameter_sweep_naive_grid_search.py`, several `test_suite/*.py` files,
`experiments/N2_sweep/n2_pair_amplitude_investigation/visualize_pair_amplitudes_n2.py`, and the
new `notebooks/on_picking_a_good_reference_state.ipynb` are all uncommitted working-tree changes.
Run `git status` / `git diff` before doing anything destructive.

## TL;DR for whoever picks this up

1. The donor-coverage gap and the `why_zero`/`c1_reason`/`c2_reason` CSV instrumentation the prior
   session asked for are both done, verified against real pipeline runs, and the whole test suite
   passes except two pre-existing failures unrelated to this work (see "Pre-existing test
   failures" below — do not spend time re-diagnosing those).
2. **The actual headline result**: at N2's most-stretched geometry (2.50 Å), the current
   `psi_ref` heuristic (`build_seniority_reference_state`, lowest-diagonal-energy single CSF) has
   `|<psi_ref|FCI>| = 0.0017` — essentially **zero overlap with the true ground state**. At 1.10 Å
   it's 0.968; at 1.50 Å it's 0.892. This is very likely the real explanation for both "2.50 Å
   looks bad" and (probably) a good chunk of the original MP2-vs-EN-CSF gap — no amount of
   donor-table coverage fixing can rescue a perturbative expansion anchored to a reference that's
   nearly orthogonal to the truth. **This reframes the whole investigation**: the open question is
   no longer (just) "why does EN-CSF have so many zero thetas" but "is `build_seniority_reference_state`'s
   heuristic (lowest diagonal energy within a fixed seniority sector) simply a bad reference-selection
   rule for a stretched/multi-configurational bond, and what would a better one look like?"
3. `notebooks/on_picking_a_good_reference_state.ipynb` is the prepared starting point for that:
   exact FCI ground-state vectors for all three N2 geometries, plus `state_to_civec`/
   `inner_product`/`overlap`/`expectation_value` utilities that work against *any* trial reference
   built the same way `psi_ref` is (a `[onlist, idxlist, coefs]` determinant list). It already
   reproduces the three overlap numbers above as a sanity-checked starting point; everything past
   that is intentionally left undone for the next session.

## This session

### 1. CSV export overhaul (closes the prior session's "actionable ask")

`write_csf_pair_selection` (`main.py`) and the `theta_rows` it's fed from
(`compute_per_csf_thetas`, `per_csf_thetas.py`) were reshaped:

- **Added**: `c1_reason`/`c2_reason` columns — `"ok"`, `"csf not connected"` / `"csf_ia not
  connected"` (Slater-Condon rank>4 or symmetry-forbidden — `H_ref_*` at or below
  `THETA_COEF_THRSH`), `"denominator vanishes"` (genuine energy degeneracy with psi_ref,
  including the self-reference case), `"not applicable"` (c2 only — the pair excitation isn't
  even defined for this CSF's occupation). Computed once, cheaply, from values `_eval_one_csf`
  already had in hand (`_zero_reason`, [per_csf_thetas.py](../per_csf_thetas.py)) — no new
  Hamiltonian evaluations.
- **Added**: `occ_csf`/`occ_csf_ia` — readable per-spatial-orbital occupation strings (e.g.
  `"2222200000"`, one digit per orbital: 2/1/0 = doubly/singly occupied/empty), via the new
  `per_csf_thetas.occ_string`. Directly explains `pair_is_applicable` at a glance without hand
  re-deriving `occ` from seniority + i + a.
- **Removed**: `csf_index` (a run-local integer with no meaning outside the in-memory `list_CSF`;
  `occ_csf` is the readable replacement, with the caveat that two sampled CSFs can share an
  occupation string if they differ only in spin-coupling — rare, and grouping by `occ_csf` instead
  of `csf_index` for `prod(cos theta)`-style aggregations is a documented tradeoff, not a bug).
  `orbene_source` (redundant with the filename's own `_orbene{...}_` infix, and meaningless for
  en-csf specifically — theta there never involves an orbital-energy denominator at all; still
  real, non-redundant provenance for mp2/en rows, which is why it wasn't dropped from the
  *filename*, only the per-row column).
- **Renamed tier**: en-csf's "no direct signal, no donor, no supplement — theta=0.0" case is now
  `"discarded"` (`per_csf_thetas.TIER_DISCARDED`), distinct from `"pool"`
  (`per_csf_thetas.TIER_POOL`), which still means "a pool-sourced amplitude was actually used" —
  true for every mp2/en row, and for en-csf only when `--supplement_en_by_mp2` is opted in. This
  was a real, not just cosmetic, distinction: `"pool"` used to be silently overloaded across both
  meanings. `TIERS`, the `[THETA]` stderr summary line, and
  `experiments/parameter_sweep_naive_grid_search.py`'s `_THETA_RE` parser were all extended to a
  4th field (`discarded=N`) to keep `theta_summary`/row counts self-consistent (see
  `test_summary_counts_match_the_rows`) — verified no process was running against the old 3-field
  format when this changed, so no live sweep's telemetry parsing broke.
- New schema is 15 fields for en-csf (17 in a concatenated CSV once `pair_amplitude_source`/
  `theta_ref_seniority` are counted), verified end-to-end against a real n2_1_10 run
  (`experiments/N2_sweep/_cache_warmup/HF_orbitals_en_csf_sen0_ref_n2_1_10/...`) — spot-checked
  the self-reference row's `c1_reason` (correctly `"denominator vanishes"`, no special-casing
  needed) and an `occ_csf`/`occ_csf_ia` pair-flip by hand.
- Consumers updated: `test_suite/test_per_csf_thetas.py`, `test_suite/test_avo_less_simple.py`,
  `test_suite/test_sweep_en_csf.py`, `experiments/parameter_sweep_naive_grid_search.py`'s
  `parse_theta_tiers_from_stderr`, and (best-effort, **not independently re-run** —
  flagged as unverified) a `groupby("csf_index")` → `groupby("occ_csf")` fix in
  `notebooks/compare_fe2s2_en_per_csf.py`.

### 2. Donor-coverage gap: psi_ref's own row couldn't donate to anyone else

**Found via a user question** ("why is row 27 discarded when there's a perfectly good donor angle
from sen0 right there"): `connected_donor_seniorities(ref_sen)` never includes `ref_sen` itself
(only `ref_sen±2/±4`), and even if it did, `build_donor_theta_table`'s generic harvesting loop
computes every candidate donor's `c1` via the ordinary ratio, which is *always* the self-reference
singularity for psi_ref's own row (`E_ref - E_csf == 0` exactly) — so psi_ref's own directly-known
theta for a pair could never reach the donor pool, even though it's arguably the *most*
authoritative thing psi_ref has to say about that pair.

**Fix**: `_seed_donor_table_with_psi_ref` (`per_csf_thetas.py`, called from
`compute_per_csf_thetas` right after `build_donor_theta_table`) evaluates psi_ref's own row
directly (reusing `_eval_one_csf`, bypassing the broken `c1`-based filter entirely) and seeds the
donor table with `(i,a) -> theta` for every pair where psi_ref itself has a nonzero `c2`, weighted
by `|c2|` (there is no `c1` to weight by).

**Verified impact**, real n2_1_10 pipeline run:

| | direct | donor | discarded |
|---|---|---|---|
| before | 32 | 388 | 3055 |
| after | 32 | **3158** | **285** |

91% of the previously-discarded pairs were rescued. Donor coverage (of the 45 candidate `(i,a)`
pool pairs — **not 90**, see the aside below) went from 11/45 to 36/45. The 9 pairs still
uncovered are exactly the `i<a` pairs where *both* `i` and `a` fall inside psi_ref's own
doubly-occupied set (`{0,1,2,3,4}` for n2_1_10's canonical HF ordering) — structurally
unreachable both by seeding (`pair_is_applicable` requires `occ[a]==0`, never true for psi_ref's
own doubly-occupied orbitals) and by harvesting (exhaustively checked: no seniority-2 or -4 CSF
connects to psi_ref for any of these pairs either — a real, verified orbital-symmetry
selection rule, not a coverage miss).

*Aside, my own error mid-session*: a debugging script briefly used all `i != a` (90 pairs) instead
of the real pipeline's `i < a` restriction (45 pairs, [main.py:210-211](../main.py#L210-L211)) —
caught and corrected; the real end-to-end pipeline numbers above were never affected by this, only
one throwaway diagnostic script was.

### 3. Regression introduced by #2, then fixed: donor thetas exceeding π/2

The seeded entry used **raw `c2`** (mirroring `compute_per_csf_thetas`'s own `is_ref_csf` branch,
which legitimately uses raw c2 since it's applied to exactly one CSF and never averaged). Once
that value entered the donor pool, it could get selected or averaged in — and `donor_theta`'s own
docstring assumes every entry already lies in `(-pi/2, pi/2)` ("no circular averaging needed").
Raw `c2` silently broke that. Observed on n2_2_50: `|theta|` reached ~2.08 rad on 201 donor-tier
rows — verified via `csf_pair_selection` export, and verified that **zero** genuine `direct`-tier
rows ever exceeded the bound (max 1.45 rad there), isolating the regression to the new seeding
path exactly.

**Fix**: `_seed_donor_table_with_psi_ref` now hard-clips the seeded value —
`sign(c2) * min(|c2|, pi/4)` — the exact same convention `utilcsf._clip_near_degenerate_amplitude`
already uses for MP2/EN pool amplitudes that get used directly as an angle (a smooth compression
like `arctan(c2)` was tried first and works numerically, but was explicitly rejected in favor of
reusing this codebase's one existing precedent for "raw ratio used as an angle, needs a hard
cap," rather than introducing a second, different capping convention). Verified two ways: the
seeded entries themselves are capped at exactly `pi/4` (`0.7853981633974483`), and the
donor-table-wide max `|theta|` for n2_2_50 (which also includes ordinary, already-bounded
harvested entries — themselves capped at `pi/2` via `theta_from_coefs`, not `pi/4`) drops from the
pre-fix ~2.08 rad to 1.457 rad, back under `pi/2`. Tradeoff: no longer *exactly* psi_ref's own
first-order value once `|c2|` exceeds `pi/4` — judged acceptable, since a large `|c2|` already
means the perturbative approximation is stretched thin regardless of which capping scheme carries
it.

**Not yet done**: a fresh production warmup + pp re-run reflecting this fix hasn't happened yet —
the `[THETA]` numbers and `csf_pair_selection` CSVs currently sitting in `_cache_warmup/` (and the
pp results below) predate the clipping fix by a few messages, though they postdate the
donor-seeding fix. If the exact tier counts matter for a specific downstream number, re-run
`warmup_n2_HF_orbitals_en_csf_sen0_ref_cache_local.sh` first (after clearing/renaming the relevant
UCSF cache entries — see Gotchas).

### 4. A live sweep got killed and its pp step run on partial data

Separately from the investigation above: the user had a `qsense_amp_ablation` sample-only sweep
running (`experiments/ref_scripts/run_n2_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_*.sh`,
`n2_2_50/replicate_2/en`), killed what they thought was the parent but the actual driver
(`parameter_sweep_naive_grid_search.py`, PID 46427) and 5 active `main.py` workers were still
running — found and killed the whole tree (driver + workers + joblib pool + resource tracker;
left one unrelated ancient orphan process from Sep 11 alone). `n2_2_50/replicate_2/en` ended up
missing 3 of 16 configs (the two highest-cost cells: `adaptive_n_rounds=9` at `shots=1e6` and
`shots=1e7`); everything else (replicate_1 all geometries, replicate_2 for n2_1_10/n2_1_50) was
already fully complete (16/16) before the kill.

Ran `REPLICATES=2 ./run_n2_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_pp.sh` (scoped down
from the script's default `REPLICATES=5`, since only 1-2 exist) on the partial data — **it
handled this gracefully by design**, diagonalizing 12/16 configs for the affected cell (not the
13 that had a sample-only JSONL row — one of those 13 also had its SD sample file only
partially written before the kill, correctly detected and skipped with a `Warning: SD file not
found` rather than crashing or silently misreporting). All other 11 geometry/replicate/method
cells diagonalized fully. Nothing further done with these energies yet (that was interrupted by
switching to the c2 fix / reference-state investigation below) — natural next step if picking this
back up: `experiments/N2_sweep/qsense_amp_ablation_plots.py` (or similar) against what's now on
disk, keeping in mind `n2_2_50/replicate_2/en` has that one narrower gap (4 of 16 configs, not 3 —
the extra one from the missing-SD-file case).

### 5. The reference-state finding (see TL;DR above)

`notebooks/on_picking_a_good_reference_state.ipynb`: loads the three N2 FCIDUMPs
(`hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes/`),
runs full FCI (`pyscf.fci.direct_spin1.kernel`, 10o/10e, dense 252×252 CI vector — small enough
that "full FCI" and "the active-space FCI" are the same computation, no separate frozen-core
handling needed), and provides `state_to_civec`/`inner_product`/`overlap`/`expectation_value` to
compare that exact vector against any `[onlist, idxlist, coefs]`-style trial state (i.e. anything
built the way `per_csf_thetas.build_seniority_reference_state`/`build_hf_reference_state` already
build `psi_ref`, or any hand-built alternative). Sanity-checked two ways: `expectation_value`
against the FCI vector itself exactly reproduces its own eigenvalue (diff ~1e-14), and against the
*current* `psi_ref` it exactly reproduces `per_csf_thetas`'s own internally-computed `E_ref`
(diff ~1e-14) — so the utilities are trustworthy, not just plausible-looking.

Headline numbers (also baked into the notebook's own output):

| geometry | E_FCI | E_ref (sen0-diag) | gap | `\|<psi_ref\|FCI>\|` |
|---|---|---|---|---|
| n2_1_10 | -109.048232 | -108.953796 | -0.094 | 0.9677 |
| n2_1_50 | -108.923020 | -108.677514 | -0.246 | 0.8921 |
| n2_2_50 | -108.756972 | -108.262609 | -0.494 | **0.0017** |

**Caveat**: n2_2_50's FCI solve came back with `<S^2>=0.041, 2S+1=1.079` — not a pure singlet
(`direct_spin1.kernel` doesn't enforce spin purity; near-degenerate strongly-correlated geometry,
slight contamination from a nearby higher-spin root). Small relative to the overlap collapse
(0.0017 vs ~0.9 isn't going to flip on a 0.04 `S^2` correction) but worth knowing before leaning on
that specific vector for anything spin-sensitive; `pyscf.fci.addons.fix_spin_` is the standard fix
if it turns out to matter, deliberately not applied since it's a real modeling choice.

**What's NOT done**: the notebook stops at "here are the prepared vectors and tools" by design —
finding or constructing a *better* reference (e.g. some other seniority sector, an equal
superposition, whatever the highest-overlap single CSF turns out to be, an entirely different
construction) is the next session's actual work.

## Pre-existing test failures (not introduced this session — verified via `git stash`)

`test_suite/test_per_csf_thetas.py::test_discarded_defaults_to_zero_theta` and
`::test_supplement_en_by_mp2_restores_the_old_fallback` both fail on current `main` too (confirmed
by stashing every change from today and re-running). Root cause: the most recent committed change
(`259d027c "Use l_pair_ex=True for donor theta table to eliminate pool-tier fallbacks"`) apparently
made the H6/STO-3G test fixture's donor table cover *everything*, so the fixture never exercises
the pool/discarded tier at all anymore, and both tests' own "fixture must exercise the X tier"
sanity assertions fail as a result. Not something this session touched or should try to fix
without understanding why that commit changed the fixture's coverage this much — flag to whoever
owns that commit rather than silently patching the tests to pass.

## Gotchas (carried over + new)

- **UCSF cache does not invalidate on a `per_csf_thetas.py` code change** — the cache key only
  encodes molecule/CSF/UCSF/pair-amplitude-source params, not the theta-formula implementation.
  This bit the prior session (see "Prior sessions" below) and is worth re-checking before trusting
  any cached `[THETA]` summary or re-emitted CSV against *today's* fixes specifically — check the
  manifest's `theta_summary` for a `"discarded"` key (only present post-CSV-schema-change) and
  cross-check a couple of tier counts against the numbers in this doc before trusting a cache hit.
- **`experiments/parameter_sweep_naive_grid_search.py` has its own resume/dedup logic**,
  independent of the UCSF cache, matching on run config against any pre-existing
  `param_sweep_results_*.jsonl` already in the target `--output-dir`. Same caveat as before: check
  for a pre-existing file before trusting a rerun.
- The pp script (`run_n2_HF_orbitals_en_csf_sen0_ref_qsense_amp_ablation_pp.sh`) defaults to
  `REPLICATES=5`; only 1-2 replicates exist right now (plus a stray, incomplete
  `n2_1_10/replicate_3/uniform` with no `en` subdir — not investigated, not included in anything
  run this session). Pass `REPLICATES=2` (or whatever's actually on disk) explicitly rather than
  letting it churn through nonexistent replicates.
- Killing a sweep: `ps aux | grep -iE "python.*main\.py|parameter_sweep"` before assuming
  something's dead — a killed shell/terminal does not necessarily kill the actual Python driver
  process if it was backgrounded or detached from that shell.

## Prior sessions (condensed — see git history / this file's earlier revisions for full detail)

The self-reference bug (RSPT applied where the sampled CSF or its pair-excited partner falls
inside psi_ref's own span, giving a 0/0 or a spurious huge `c1` ratio) was found and fixed:
`build_seniority_reference_state` returns a single lowest-diagonal-energy CSF below `Omega_max`
(unchanged, full diagonalization, at `Omega_max` — e.g. Fe2S2's default reference, where the
self-reference bug provably cannot occur since there's only one occupation pattern there);
`compute_per_csf_thetas` detects "is this CSF literally psi_ref" via exact overlap and uses raw
`c2` as theta for that one case, no `c1` ratio involved. `build_hf_reference_state` is now
deprecated (identical output to `--theta_ref_seniority 0` post-fix, for canonical-HF orbitals).

That session left two things open, both substantially addressed this session:
1. *Why does EN-CSF have so many exact-zero thetas, more than MP2?* — Answered precisely: H being
   two-body makes this a hard Slater-Condon selection rule, not noise (verified: 0 zeros ever come
   from "pair not applicable" or "degenerate denominator," 100% traced to genuine rank>4/symmetry
   disconnection) — and then substantially *reduced* by this session's donor-seeding fix (91%
   fewer discarded pairs for n2_1_10).
2. *Why does MP2 beat EN-CSF energetically?* — Still not directly re-measured with today's fixes
   in place (see "Not yet done" under §3 above), but this session's reference-overlap finding
   (§5) makes a strong case that the real answer is upstream of the coverage question entirely:
   the reference-selection heuristic itself may be fundamentally unsuited to a stretched bond,
   independent of how well thetas are computed relative to it.
