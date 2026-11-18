# Candidate-sector proposals: which labels should admission score? (2026-10-15/16)

**Superseded on 2026-11-17.** The owner chose another proposal rule: H ψ₀ on the single and double excitations of the sampled
determinants, grouped by label (`docs/unsolved/2026-11-16_final_policy_convergence.md`, section P1). The four generators below
only filter a pool of states built beforehand, which that rule does not need. No default was ever chosen from this page. The
branch `candidate-proposals` was deleted at the owner's request (head `64c7c5ad`); its code is not on `main`. The run data is
in the main folder, `experiments/candidate_proposals/` (not in git), with the branch's seven commits and its uncommitted edits
as patch files in `code_of_the_deleted_branch/`. The figures are on disk next to this page (git-ignored). The text below is
the page as written; "this branch" and the regenerate commands refer to the deleted branch.

Specification: `docs/handoff_2026-10-15_candidate_proposals.md` (on disk, git-ignored). Branch `candidate-proposals`, code
commit `16a00eed` (from `36785f52`, the singlet-targeting commit). Status: offline comparison and end-to-end check done;
**awaiting the owner's choice of a default** (recommendation in §1).

**Terms.** A *label* is a local-seniority pattern: the set of singly occupied spatial orbitals of a determinant (bit p =
n_{pα} XOR n_{pβ}); its number of bits is the global seniority. Each pool has one UCSF per label, and every UCSF support is
the label's whole M_S = 0 determinant set (checked for all six pools). A *proposal policy* decides which labels the
admission score (D_res or D_2state) is computed for in a round; admission then applies the usual threshold, and shot
allocation is untouched. The *current behaviour* (baseline) scores every label of the global-seniority envelope that is not
yet admitted and passes `connected_to_psi0` (open-shell distance ≤ 4 from a reference determinant).

## 1. Verdict

- **No policy changed any result.** In the paired end-to-end runs (54 runs: 6 cells × 3 budgets × 3 arms) both finalists
  admitted exactly the baseline's labels in every round, so the energies are bit-identical (spread 0.0 Ha) and the round
  histories (active sets, shots, new determinants) match row for row.
- **The cheapest safe choice is heat-bath screening at ε = 1e-4 Ha** (policy 2: propose a label when one of its
  determinants d has max_j |H_dj c_j| > ε). It kept every admitted label in every cell, offline and end to end, while
  scoring 19-77 % of the baseline's labels end to end (690 → 138 at 10o 1.10 Å, 2,523 → 1,933 at 14o 2.50 Å) and 22-86 %
  of its support determinants offline.
- **The saving is seconds.** Admission scoring is 0.3-13 s per run against 5-15 min of sampling and diagonalization at 14o
  2.50 Å. At this system size the proposal policy does not matter for cost; its case rests on scaling (the envelope grows
  combinatorially with the orbital window, the heat-bath set with the reference's connectivity).
- **Exact-zero connectivity is noise-dominated.** The FCIDUMPs carry symmetry-forbidden integrals as numerical noise
  (|value| ~ 1e-14 at 10o, up to 1.9e-7 at 14o 2.50 Å; no ORBSYM), so policies that take "nonzero" literally (all
  determinant-connected; term masks at tolerance 0) reach labels coupled only through noise: up to 5,254 labels outside the
  pool at 14o 2.50 Å.
- **Bounded proposals are not competitive** at the budgets tried: they lose admitted labels whenever the budget is below the
  reachable set (recall 0.17-0.46 at 14o 2.50 Å for B = 100-300) and save nothing when it is above.

Recommendation: if a default is wanted, `--candidate_sector_proposal_policy heat_bath_screened
--candidate_sector_heat_bath_epsilon 1e-4`; otherwise keep the current envelope, which is equally accurate here. Before
relying on ε = 1e-4 elsewhere, check it on Fe2S2 and on a larger window, where the saving would matter.

## 2. Setup

| | |
|---|---|
| Systems | N2 cc-pVDZ, HF orbitals: (10e,10o) window 0-9, seniorities 0-6 (466 states); (10e,14o) window 0-13, seniorities 0-8, CSF-span screen 1e-12 (1,432 / 1,544 / 1,620 states at 1.10 / 1.50 / 2.50 Å) |
| Reference (round-2 psi_0) | normalized Ritz vector after round 1 of an admission run: replicate-1 seed of the existing admission studies, 1e6 shots, R = 3, exact PT without amplitude access, EN-CSF angles, admission D_res > 1e-4 Ha², every sector open from round 2, seed sectors {0} (1.10, 1.50 Å) or {0, 2, 4} (2.50 Å), `--enforce_spin_symmetry` with enrichment between rounds and before the final solve, no orbital rotation. Exported with `--export_per_round_reference_states`. |
| Reference checks | norm 1, physical <H> recomputed with PyCI to < 1e-8 Ha, <S²> ≤ 1.3e-15; no intruders (every ε_b > E_ref) |
| Exhaustive table | every pool label external to the reference scored with D_res and D_2state, no connectivity prefilter (465 / 465 / 210 labels at 10o, 1,431 / 1,543 / 1,341 at 14o) |
| Admitted sets compared | the reference run's own round-2 admissions (spin targeted); the D_res > 1e-4 and 1e-6, D_2state > 1e-5 and 1e-6 sets of the exhaustive table (controlled); the historical spin-off run of the same settings |
| Policies | P1 all determinant-connected; P2 heat-bath at ε ∈ {1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2} Ha; P3 term masks (source: all retained labels or nonzero-weight labels; catalog tolerance 0 or 1e-10 Ha); P4 bounded, B_unique ∈ {10, 30, 100, 300}, T_attempts = 10 B, (η_s, η_f) ∈ {(0.1, 0.1), (0.1, 1)}, 5 proposal seeds |
| End to end | baseline vs P3 (tolerance 1e-10) vs P2 (ε = 1e-4); same settings as the reference, 1e5 / 1e6 / 1e7 shots, replicate-1 seeds (paired) |

P1 and P2 run PyCI's `add_hci` on a throwaway copy of the bag. That routine evaluates every single and double excitation
whatever ε is (no sorted-integral screening), so its generation time is not that of an optimized heat-bath code; it is
≤ 2.4 s everywhere here.

## 3. Offline results

Recall = fraction of an admitted set that the policy proposes. "Scored" = support determinants handed to exact scoring, as a
percentage of the baseline's. P4 rows: mean over 5 seeds, η = (0.1, 0.1), catalog tolerance 1e-10.

| cell | admitted (run / D_res>1e-6) | policy | labels in pool / outside | recall run | recall D_res>1e-6 | scored |
|---|---|---|---|---|---|---|
| 10o 1.10 Å | 30 / 54 | baseline | 255 / 0 | 1 | 1 | 100 % |
| | | P1 | 150 / 0 | 1 | 1 | 60 % |
| | | P2 ε=1e-4 | 56 / 0 | 1 | 1 | 22 % |
| | | P2 ε=1e-2 | 20 / 0 | 0.67 | 0.37 | 8 % |
| | | P3 tol 1e-10 | 58 / 0 | 1 | 1 | 23 % |
| | | P4 B=100 | 58 / 0 | 1 | 0.99 | 22 % |
| 10o 1.50 Å | 44 / 58 | P2 ε=1e-4 | 58 / 0 | 1 | 1 | 23 % |
| | | P3 tol 1e-10 | 58 / 0 | 1 | 1 | 23 % |
| 10o 2.50 Å | 11 / 50 | P1 | 210 / 45 | 1 | 1 | 100 % |
| | | P2 ε=1e-4 | 54 / 5 | 1 | 1 | 26 % |
| | | P3 tol 1e-10 | 210 / 45 | 1 | 1 | 100 % |
| | | P4 B=100 | 60 / 7 | 0.96 | 0.54 | 29 % |
| 14o 1.10 Å | 99 / 198 | P1 | 243 / 347 | 1 | 1 | 91 % |
| | | P2 ε=1e-4 | 214 / 1 | 1 | 1 | 80 % |
| | | P2 ε=1e-3 | 165 / 0 | 1 | 0.83 | 63 % |
| | | P3 tol 1e-10 | 244 / 4 | 1 | 1 | 91 % |
| | | P4 B=300 | 234 / 4 | 0.99 | 0.97 | 88 % |
| 14o 1.50 Å | 135 / 224 | P2 ε=1e-4 | 236 / 0 | 1 | 1 | 86 % |
| | | P3 tol 1e-10 | 255 / 2 | 1 | 1 | 92 % |
| 14o 2.50 Å | 160 / 865 | P1 | 1,341 / 5,254 | 1 | 1 | 100 % |
| | | P2 ε=1e-5 | 1,259 / 82 | 1 | 1 | 95 % |
| | | P2 ε=1e-4 | 1,038 / 29 | 1 | 0.995 | 80 % |
| | | P2 ε=1e-3 | 307 / 3 | 1 | 0.36 | 25 % |
| | | P3 tol 1e-10 | 1,341 / 1,937 | 1 | 1 | 100 % |
| | | P4 B=300 | 225 / 75 | 0.46 | 0.21 | 18 % |

Full tables: `experiments/candidate_proposals/offline_comparison/<cell>/proposals.csv` (every configuration and seed, both
top-k recalls at k = 10, 30, 100, 300, positive-score and above-floor views, captured score mass, every cost column) and
`summary_key_configurations.csv`. Figures: `figures_2026-10-15_candidate_proposals/offline_recall_vs_scored_determinants_n2_{10o,14o}.png`.

Other findings:

- **The current prefilter loses nothing.** The reference run's round-2 admissions equal the D_res > 1e-4 set of the exhaustive
  table in every cell: `connected_to_psi0` never dropped a label above threshold.
- **Spin targeting barely changes round-2 admission.** The historical spin-off runs admitted the same number of labels in five
  cells (158 against 160 at 14o 2.50 Å).
- **P3 saves only when the source set is small.** With one seed label (seniority 0) the term masks reach just the labels the
  integrals allow (58 of 255 at 10o). From the 256-279 seed labels at 2.50 Å they reach every label in the pool.
- **Noise-screening matters more than the policy.** At 10o 1.10 Å, P1 and P3 at tolerance 0 propose 150 labels; 92 of their
  masks exist only through integrals below 1e-10 Ha. P2 at ε = 1e-10 and P3 at tolerance 1e-10 propose the same 58.
- **Every positive score is not a meaningful score.** Each external label gets D_res > 0 in floating point; the tables report
  an above-floor view (score > 1e-10) next to the positive-score view.
- **Exhaustive scoring itself is cheap here:** 0.15 s (10o 1.10 Å) to 9.9 s and 1.2 GB (14o 2.50 Å, 660,520 support
  determinants in 4 batches).

## 4. End-to-end results

| cell | error vs FCI (mHa), 1e5 / 1e6 / 1e7 | labels scored (rounds 2-3), baseline / P3 / P2 | admission scoring time (s), baseline / P2 |
|---|---|---|---|
| 10o 1.10 Å | 1.02 / 0.65 / 0.57 | 690 / 142 / 138 | 0.27-0.32 / 0.06-0.10 |
| 10o 1.50 Å | 3.84 / 2.41 / 2.12 | 676 / 128 / 128 | 0.28-0.40 / 0.07-0.13 |
| 10o 2.50 Å | 1.96 / 1.67 / 1.11 | 409 / 409 / 97 | 0.85-1.88 / 0.38-0.44 |
| 14o 1.10 Å | 5.17 / 3.58 / 3.13 | 1,600 / 1,573 / 1,071 | 2.6-3.6 / 1.8-2.8 |
| 14o 1.50 Å | 10.61 / 7.44 / 6.09 | 1,685 / 1,663 / 1,247 | 2.8-4.4 / 2.1-3.4 |
| 14o 2.50 Å | 17.71 / 13.01 / 9.61 | 2,523 / 2,522 / 1,933 | 6.4-13.3 / 4.8-12.9 |

The error column holds for all three arms (identical energies). Every final state is a singlet. Wall time per run: 2-6 s
(10o 1.10/1.50 Å) up to 855-920 s (14o 2.50 Å at 1e7), the same across arms within run-to-run noise; peak memory up to 3.8 GB
(14o 2.50 Å at 1e7). Figures: `figures_2026-10-15_candidate_proposals/end_to_end_error_n2_{10o,14o}.png` (top: error against
shots; bottom: error against admission scoring plus proposal time).

## 5. Limits of the evidence

- One replicate (the paired replicate-1 seeds), one round-2 reference per cell, R = 3, D_res > 1e-4 admission. Recall at
  D_res > 1e-6 is offline only.
- The pools are the declared, cached ones; the 14o pools are CSF-span screened, so labels "outside the pool" are mostly ones
  the screen removed. An exhaustive ranking is ground truth for the declared pool only.
- Only N2. Fe2S2 (the formerly wrong-spin system) was not run.
- No DMRG reference energies exist for these N2 cells; errors are against FCI (sqdlab's cached FCI energies).
- Policy 4 on the noise-screened catalog (tolerance 1e-10) was added after the first cell (10o 1.10 Å) had been looked at;
  every other grid was declared before.
- References were generated from the working tree on `36785f52` with the then-uncommitted code that became `16a00eed`; the
  end-to-end runs used `16a00eed`. The only later change to the export path moved the reference callback out of the
  diagonalization's `try` block.
- Section 6 extensions of the handoff (orbital-marginal and quantum-sampled proposals) were not implemented.

## 6. Regenerate

From the worktree `/Users/rodrigo/Desktop/my_repos/seniority-sqd-candidate-proposals`:

```sh
experiments/run_candidate_proposals_reference_states.sh            # 6 references, sequential (~12 min, 2.8 GB peak)
.venv/bin/python experiments/candidate_proposals_offline_comparison.py   # all cells (~5 min, 1.4 GB peak)
.venv/bin/python experiments/run_candidate_proposals_end_to_end.py       # 54 runs, sequential (~1.5 h, 3.8 GB peak)
.venv/bin/python experiments/candidate_proposals_figures.py               # figures + end_to_end_summary.csv
.venv/bin/python -m pytest test_suite/test_candidate_sector_proposals.py  # 16 tests
```

Data (local, not committed): `experiments/candidate_proposals/` — `ucsf_cache_n2_10o/` and `ucsf_cache_n2_14o_window0-13/`
(APFS clones of the sector-admission caches), `reference_runs/`, `offline_comparison/`, `end_to_end/` (with `runs.jsonl`:
argv, exit code, wall time, peak memory, git revision per run), `logs/`.
