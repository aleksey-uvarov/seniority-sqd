# Allocation scorers under singlet targeting (2026-10-16 to 18)

Status: exploratory. 3 replicates per cell (N2 14o: 1). R = 3 unless stated; an R = 9 rerun is under "More rounds", and a
round-1 share test at R = 9 under "Round-1 uniform share". The code was committed in `8b0a618b` (branch
`sector-admission`, 2026-10-21) and merged into `main` the same day (`6492103e`). Only this README is in the repository: the CSVs, scripts and run archives it names
are kept locally with the runs (in this folder of the main checkout, untracked; moved from the `seniority-sqd-sector-admission`
worktree on 2026-10-21). Bug ledger O-22.

Every number here is conditional on the fixed-reference EN-CSF angles. Each UCSF's angles are computed once from the closed-shell
reference and never updated from the round's ψ0 (`docs/unsolved/2026-10-15_n2_14o_sector_admission.md`, Limitation 3; the
owner's next step, 2026-10-18). Updating them changes which determinants each state can return, so the absolute errors are
expected to move, and the arm differences may too. The scorer comparison is probably less exposed than the errors: without amplitude
access, en, en_config and the gradient read only ψ0 and each state's support, not the angles (untested).

## Questions

1. With `--enforce_spin_symmetry`, ψ0 is the bag's lowest singlet, not necessarily its lowest root, so the EN scorer's
   determinant denominator h_dd − E0 can go negative. `make_en_scorer` skips those candidates; LOO and Good-Turing clamp at 0.
   How often does this happen, and does a spin-adapted scorer change the results?
2. Exact-PT (EN) allocation against the energy gradient (the residual norm, Izmaylov's D_res) as the shot-allocation score.

## Terms

### What a run does

- **State**: one UCSF, i.e. one spin-adapted CSF dressed with pair-excitation rotations (EN-CSF angles). A shot is one
  multinomial draw of a determinant d from a state, with probability |c_d|². A state's **support** is the set of
  determinants it can return.
- **Shots (budget N)**: the total number of draws over all rounds of one run (1e5, 1e6 or 1e7).
- **Rounds (R = 3)**: the budget is split into R near-equal parts. Round 1 spends its part (ceil(N/3) shots) uniformly
  over the seed states, in every arm. In rounds 2 and 3, each admitted state gets shots in proportion to its
  allocation score: n_α = (round budget) × score_α / Σ score (integer-rounded).
- **Bag**: every distinct determinant collected so far, i.e. the sampled ones plus their spin partners (below).
- **Spin completion**:
  - `--enrich_between_rounds`: after each round, every M_s = 0 spin arrangement of each new determinant's singly
    occupied orbitals is added to the bag, so the bag is closed under Ŝ².
  - `--enrich_samples` does the same once more before the final solve.
- **Singlet targeting** (`--enforce_spin_symmetry`): every diagonalisation returns the lowest singlet of H in the bag,
  computed as the lowest root of H + 1 Ha·Ŝ² on the spin-complete bag, rather than its lowest root of any spin.
- **ψ0, E0**: the singlet ground state of H in the bag at the end of the previous round, and its energy. Both
  admission and allocation score against them.
- **Final energy**: the lowest singlet of H in the final spin-completed determinant set.
  - **After rotation**: the final energy after the analytical orbital rotation (a CASSCF-like orbital optimisation inside
    the sampled set, at most 20 macro-iterations) and rediagonalisation (`pp_rot = analytical_max20`, as in your
    reported headline).
  - **Before rotation / unrotated**: without that step.

### Selection (which states may get shots); the same in every arm

- **Seed**: the seniority sectors whose states are active in round 1. Fe2S2 uses {10} (the single seniority-10 CSF);
  N2 uses {0}, except {0, 2, 4} at 2.50 Å.
- **Sector admission**: from round 2 on, every state not yet admitted whose open-shell pattern H connects to ψ0 gets an
  admission score: the support residual norm Σ_d ⟨d|H|ψ0⟩² over its whole support (Ha²). It is admitted when this
  exceeds the threshold 1e-6 Ha². Admitted states stay admitted, and only admitted states receive shots. Every sector is
  open from round 2, so admission alone decides.
- **Headline selection**: the setup your study files mark as the headline, i.e. this admission rule at 1e-6 Ha² with R = 3.

### Allocation scorers (the four arms; they differ only in how rounds 2–3 split shots among admitted states)

- **en** (exact PT, your current `en` scorer): per state, the sum over its unseen determinants d (support determinants
  not yet in the bag) of ⟨d|H|ψ0⟩² / (h_dd − E0), where h_dd = ⟨d|H|d⟩. Determinants with h_dd − E0 < 1e-13 Ha are
  skipped (**dropped by the guard**).
- **en_config** (new): the same idea per unseen spatial configuration P instead of per determinant, with a spin-adapted
  denominator and the two-state formula. Its score is the sum over P of D_P (defined under Code added).
- **gradient** (new, `residual_norm`): per state, the sum over its unseen determinants of ⟨d|H|ψ0⟩², i.e. the en numerator
  without the denominator, in Ha². The name comes from Izmaylov's note (Eq. 11): adding a unit-norm state built on those
  determinants lowers the energy at an initial rate of at most 2‖r‖, so ‖r‖² is a squared energy gradient. It is the same
  quantity as the admission score, restricted to the state's unseen determinants and used to split shots.
- **uniform** (`uniform_sectors`): every admitted state gets the same score, so rounds 2–3 split their shots evenly over
  the admitted states. It is a negative control for the allocation, NOT the non-adaptive "uniform sampling over all
  states" baseline of your studies: it uses the same seed and admission as the other arms.
- **No amplitude access** (`--no_explicit_access_to_qsense_amplitudes`, all arms here): each unseen determinant (en,
  gradient) or configuration (en_config) counts with weight 1, not with its sampling probability. This matches your
  headline exact-PT variant.

### Quantities in the tables

- **Configuration P**: a spatial occupation pattern (each orbital empty, singly or doubly occupied) together with all
  its M_s = 0 determinants. **Seniority**: the number of singly occupied orbitals. A **sector** is all states of one
  seniority.
- **ε_P** and the **gap**:
  - ε_P is the energy of the normalised residual r_P = (⟨d|H|ψ0⟩ for d in P), i.e. r_P·H_PP·r_P/|r_P|².
  - **Gap** = ε_P − E0.
  - A **configuration below E0** (gap < 0) is a genuine intruder: a singlet direction outside the bag with energy below
    E0.
  - **Determinants below E0**: unseen determinants with h_dd < E0, i.e. what the en guard drops.
- **Error**: final energy − singlet FCI energy of the same Hamiltonian, in mHa.
- **Dimension**: the number of determinants in the final diagonalised set (after spin completion).
- **Replicate**: one random seed. All arms of a replicate use the same seed (paired comparison), and seeds are paired
  with the corresponding study's replicates. **Per-state seeding** gives each state its own random stream, so runs at
  different budgets with the same seed share streams and are not independent of each other.
- **Fold (k/n)**: for each replicate, error(arm) / error(en) for the same seed; the table shows the geometric mean over
  replicates. Below 1 the arm has the lower error. k/n counts the replicates in which it was lower.
- **Stress test**: Fe2S2 seeded at {0}. A closed-shell seed far above the antiferromagnetic ground state is chosen so
  that negative EN denominators occur. No arm reaches a usable energy there.
- **10o / 14o**: N2 cc-pVDZ with 10 electrons in 10 or 14 active orbitals.
  - 14o uses CSF window 0-13 with the CSF-span screen at 1e-12 (keeps the CSFs whose weight in the ground state of H
    within the CSF span exceeds 1e-12), seniorities 0–8.
  - 10o uses seniorities 0–6 (N2) or 0–10 (Fe2S2).

## Code added (`8b0a618b`)

- `utils_sample_reallocation_optimized.py`
  - `make_en_config_scorer` (`--adaptive_sampling_scorer en_config`): groups each state's unseen determinants by spatial
    configuration P and scores
    D_P = (sqrt(gap² + 4|r_P|²) − gap)/2, where r_P = ⟨d|H|ψ0⟩ on P and gap = r_P·H_PP·r_P/|r_P|² − E0
    (Izmaylov's note Eq. 19, with the sector being a spatial configuration and the candidate being the normalised residual).
    - D_P ≥ 0 for either sign of the gap. For a large gap it reduces to spin-adapted EN, |r_P|²/gap.
    - It is a lower bound on the singlet energy drop from adding P, when ψ0 is the bag's lowest singlet.
    - Needs `--enrich_between_rounds`, so configurations are wholly in or out of the bag; main.py refuses the scorer otherwise.
    - |r_P|² < 1e-16 Ha² (`COUPLING2_FLOOR`) scores 0.
  - `make_residual_norm_scorer` (`residual_norm`, the energy gradient): the sum of r_d² over unseen determinants, i.e. EN
    without its denominator.
  - Both compute r for every active state in one PyCI operator per round, using `ctx.extra['active_states']`, which
    `adaptive_sample` now passes. They are 2–30× faster than `en`.
  - `make_en_scorer`: bookkeeping only. It records per state and round how many candidates the h_dd − E0 < DIV_GUARD
    guard dropped. Scores are unchanged.
- `main.py`: the two scorers, the en_config refusal without `--enrich_between_rounds`, the `_noqsenseamp` file token for the
  new scorers, and `scorer_diagnostics_<stem>.csv` written next to the round history.
- `experiments/parameter_sweep_naive_grid_search.py`: forwards `--no_explicit_access_to_qsense_amplitudes` for the new
  scorers too. The file stays CRLF.
- `test_suite/test_spin_adapted_allocation_scorers.py` (10 tests) checks the scorers on an H6 spin-trap bag against
  independent dense matrices:
  - the scores match the formula;
  - they are never negative and never exceed the exact singlet energy drop;
  - the configuration Hamiltonian blocks equal Helm_between_SDs;
  - two open shells split by 2K;
  - closed shells reduce to the determinant formula;
  - amplitude weighting is correct;
  - a configuration partly in the bag is refused;
  - an end-to-end run of main.py succeeds with targeting.

  191 existing tests in the touched areas pass.
- sqdlab is NOT updated: there are no `Method` entries, palette or noamp naming for `en_config` / `residual_norm` yet.

## Common settings

- Sampling: R = 3, sector admission by the support residual norm > 1e-6 Ha², every sector open from round 2,
  `--enforce_spin_symmetry`, `--enrich_between_rounds`, `--enrich_samples`, no amplitude access, EN-CSF angles.
- Inputs: the studies' UCSF caches and seeds, with replicates paired with `fe2s2_10o_sector_admission`,
  `n2_10o_sector_admission` and `n2_14o_window0-13_sector_admission`.
- Seeds: Fe2S2 {10} (and {0} as a stress test); N2 10o {0} at 1.10/1.50 Å and {0,2,4} at 2.50 Å; N2 14o {0}, window
  0-13 with the CSF-span screen at 1e-12.
- Energies:
  - N2 runs include `--rotate_orbitals --rotation_gradient_method analytical --rotation_max_macro 20`, and errors are
    reported after it.
  - Fe2S2 runs have no rotation.
- References (singlet FCI):
  - Fe2S2 −116.5171803042;
  - N2 10o −109.0482316439 / −108.9230197183 / −108.7570098708 (direct_spin0);
  - N2 14o −109.1147362995 / −108.9922111184 (the sqdlab FCI cache).
- Every run returned ⟨S²⟩ = 0. Per-run rows are in `runs.csv`, rounds in `round_summaries.csv`, scorer bookkeeping in
  `scorer_diagnostics_by_round.csv`. Scripts: `run_*.sh` (run from the repository root) and `analyze.py`.
- Added 2026-10-18:
  - `run_arm_R.sh` and `run_n2_10o_R.sh` are the R = 3 scripts with two environment variables: `ROUNDS` (default 3) and `U`
    (`--first_round_uniform_frac`, unset by default). Their output goes to `runs_R<R>[_u<U>]/` and
    `runs_n2_10o_R<R>[_u<U>]/`.
  - Data: `runs_R9.csv` (R = 9) and `u_test_runs.csv` (round-1 share test, with its R = 3 and u = 1/9 partners).
    `analyze_u.py <folder>` recomputes the round-1 tables from the run folders.
  - The raw run folders of the cloud runs (R = 3, the Fe2S2 {0} stress test, R = 9, the round-1 share test, N2 14o at R = 3)
    are in `raw_runs_2026-10-18.tar.xz`. The `ucsf_states_*` files are left out; they are rebuilt from the UCSF caches.

## Results: negative EN denominators

None in any realistic setup: 0 candidates dropped by the en guard and 0 configurations below E0 in all Fe2S2 {10},
N2 10o (all geometries) and N2 14o runs. Structurally:

- Fe2S2 {10}: no determinant outside the seed lies below the seed singlet E0 (the closest is 180 mHa above).
- N2 2.50 Å seeded {0}: E0 reaches the closed-shell optimum in round 1, below every determinant diagonal.

They appear only in the Fe2S2 {0} stress test, where E0 = −115.837 Ha sits far above the antiferromagnetic states. There the
en guard dropped 2,524–3,742 candidates per run, and en_config found 848–913 configurations below E0 (genuine intruders).

## Results: allocation scorers

Mean error in mHa (after rotation for N2). The fold is the paired geometric mean against `en`, with the number of
replicates where the arm beat `en` in brackets.

### N2 (10e,10o), 3 replicates

| geometry | shots | en | en_config | gradient | uniform | gradient / en | en_config / en | uniform / en |
|---|---|---|---|---|---|---|---|---|
| 1.10 | 1e5 | 0.634 | 0.596 | 0.602 | 0.871 | 0.95 (3/3) | 0.94 (2/3) | 1.34 (0/3) |
| 1.10 | 1e6 | 0.235 | 0.233 | 0.232 | 0.242 | 0.99 (3/3) | 0.99 (3/3) | 1.03 (0/3) |
| 1.10 | 1e7 | 0.130 | 0.130 | 0.130 | 0.124 | 1.00 (2/3) | 1.00 (3/3) | 0.95 (3/3) |
| 1.50 | 1e5 | 1.696 | 1.687 | 1.697 | 1.951 | 1.00 (2/3) | 0.99 (2/3) | 1.14 (0/3) |
| 1.50 | 1e6 | 0.806 | 0.761 | 0.765 | 1.022 | 0.95 (3/3) | 0.95 (3/3) | 1.27 (0/3) |
| 1.50 | 1e7 | 0.616 | 0.615 | 0.605 | 0.577 | 0.98 (2/3) | 1.00 (3/3) | 0.94 (3/3) |
| 2.50 | 1e5 | 1.138 | 1.141 | 1.078 | 1.782 | 0.95 (2/3) | 1.00 (2/3) | 1.57 (0/3) |
| 2.50 | 1e6 | 0.807 | 0.803 | 0.742 | 1.176 | 0.92 (3/3) | 1.00 (3/3) | 1.46 (0/3) |
| 2.50 | 1e7 | 0.476 | 0.472 | 0.417 | 0.753 | 0.88 (3/3) | 0.99 (3/3) | 1.58 (0/3) |

Before rotation the gradient folds at 2.50 Å are 0.97 / 0.95 / 0.93. Dimensions are within 1% across en, en_config and
the gradient. Uniform has a 10–35% larger dimension.

### N2 (10e,14o), window 0-13, 1 replicate

| geometry | shots | en | en_config | gradient | uniform |
|---|---|---|---|---|---|
| 1.10 | 1e5 | 2.338 | 2.331 | 2.341 | 2.600 |
| 1.10 | 1e6 | 1.091 | 1.085 | 1.076 | 1.232 |
| 1.50 | 1e5 | 4.399 | 4.394 | 4.433 | 5.340 |
| 1.50 | 1e6 | 2.201 | 2.207 | 2.208 | 2.903 |

The three PT-family scorers are within 1% of each other; uniform is 1.11–1.32× en. Seconds per run at 1.50 Å 1e6: en 720,
en_config 166, gradient 114.

### Fe2S2 (10e,10o) CASSCF, 3 replicates, unrotated

{10} seed (headline selection):

| shots | en | en_config | gradient | uniform |
|---|---|---|---|---|
| 1e5 | 0.502 | 0.507 | 0.501 | 0.406 |
| 1e6 | 0.277 | 0.275 | 0.281 | 0.316 |
| 1e7 | 0.224 | 0.224 | 0.223 | 0.222 |

Without targeting, every admission arm of the 2026-10-14 pilot stayed on the seed (the S = 5 trap, 15.78 mHa).

{0} stress test, which no arm makes usable (all about 200 mHa off):

| shots | en | en_config | gradient | uniform |
|---|---|---|---|---|
| 1e5 | 263 (228–328) | 220 (218–224) | 253 | 211 |
| 1e6 | 210 | 209 | 212 | 198 |

### More rounds: R = 9 against R = 3 (2026-10-18)

Same settings, seeds and replicates as above; only `--adaptive_n_rounds 9`, so round 1 (uniform over the seed states)
gets ceil(N/9) shots and rounds 2–9 share the rest. Per-run rows are in `runs_R9.csv` (Fe2S2, N2 10o). The N2 14o runs
are under `runs/n2_14o_R9/`.

Incomplete:
- The cloud run hit its time limit at 120 of 144 jobs. Missing were N2 10o `en` at 2.50 Å (all 9 runs) and 15 of the 1e7
  replicates 2–3. The 8 en_config and gradient ones among the 15 were run on 2026-10-18 with the round-1 share test, so 7
  (en and uniform) remain. Cells marked * have fewer than 3 pairs for en and uniform.
- The 16 N2 14o runs ran on the Mac (2026-10-18, 01:56 to 04:52 local, 3 at a time) and all finished. Each rotation wrote its
  dump into the repository root: 16 `rotated_FCIDUMP_*` files plus their `_mo_energy.npy`, hidden by `.gitignore` and safe to
  delete.

R9/R3 is the paired geometric mean over replicates with the same seed, with the number of pairs where R = 9 was lower in
brackets. The random streams are consumed differently at R = 9, so the pairing removes less noise than between arms.

#### Fe2S2 {10}, unrotated, 3 replicates

| shots | en | en_config | gradient | uniform | R9/R3 en | R9/R3 en_config | R9/R3 gradient | R9/R3 uniform |
|---|---|---|---|---|---|---|---|---|
| 1e5 | 0.173 | 0.173 | 0.179 | 0.308 | 0.34 (3/3) | 0.34 (3/3) | 0.36 (3/3) | 0.76 (3/3) |
| 1e6 | 0.118 | 0.117 | 0.118 | 0.200 | 0.42 (3/3) | 0.42 (3/3) | 0.42 (3/3) | 0.63 (3/3) |
| 1e7 | 0.109 | 0.109 | 0.109 | 0.118 | 0.49 (3/3) | 0.49 (3/3) | 0.49 (3/3) | 0.53 (3/3) |

Admitted states at the end: 104–117 at R = 3, 146–149 at R = 9. Dimension: 11.5–14.6k at R = 3, 16.4–18.1k at R = 9.
Paired folds against en at R = 9: en_config 0.99–1.00, gradient 1.00–1.03, uniform 1.08–1.79.

#### N2 (10e,10o), after rotation

Mean error at R = 9 (mHa) with the paired R9/R3 fold:

| geometry | shots | en | en_config | gradient | uniform |
|---|---|---|---|---|---|
| 1.10 | 1e5 | 0.561 (0.89, 2/3) | 0.561 (0.95, 2/3) | 0.567 (0.95, 2/3) | 1.210 (1.42, 0/3) |
| 1.10 | 1e6 | 0.205 (0.87, 3/3) | 0.206 (0.88, 3/3) | 0.206 (0.89, 3/3) | 0.307 (1.27, 0/3) |
| 1.10 | 1e7* | 0.127 (0.98, 2/2) | 0.127 (0.98, 3/3) | 0.127 (0.97, 3/3) | 0.142 (1.14, 0/2) |
| 1.50 | 1e5 | 1.600 (0.94, 3/3) | 1.597 (0.95, 3/3) | 1.662 (0.98, 2/3) | 2.200 (1.13, 0/3) |
| 1.50 | 1e6 | 0.753 (0.94, 3/3) | 0.757 (1.00, 2/3) | 0.738 (0.97, 2/3) | 1.103 (1.08, 0/3) |
| 1.50 | 1e7* | 0.631 (1.02, 0/1) | 0.625 (1.02, 0/3) | 0.623 (1.03, 0/3) | 0.585 (0.99, 1/2) |
| 2.50 | 1e5 | — | 1.050 (0.92, 3/3) | 1.024 (0.95, 3/3) | 1.804 (1.01, 1/3) |
| 2.50 | 1e6 | — | 0.731 (0.91, 3/3) | 0.690 (0.93, 3/3) | 1.210 (1.03, 1/3) |
| 2.50 | 1e7* | — | 0.457 (0.97, 2/3) | 0.414 (0.99, 3/3) | 0.743 (0.99, 1/1) |

Means in * cells are over the available replicates only. Admitted states are the same at R = 3 and R = 9 (107, 113 and
307 at 1.10, 1.50 and 2.50 Å): admission has saturated by round 3 here.

- Paired folds against en at R = 9 (1.10/1.50 Å): en_config 1.00–1.01, gradient 0.98–1.04, uniform 1.12–2.14 (0.91 at
  1.50 Å 1e7, 1 pair).
- Gradient against en_config at 2.50 Å: 0.98 (3/3), 0.94 (3/3), 0.91 (3/3) at R = 9, against 0.95, 0.92, 0.88 at R = 3.

#### N2 (10e,14o), window 0-13, after rotation, 1 replicate (Mac)

| geometry | shots | en | en_config | gradient | uniform |
|---|---|---|---|---|---|
| 1.10 | 1e5 | 2.281 (0.98) | 2.281 (0.98) | 2.264 (0.97) | 3.111 (1.20) |
| 1.10 | 1e6 | 1.045 (0.96) | 1.025 (0.94) | 1.014 (0.94) | 1.463 (1.19) |
| 1.50 | 1e5 | 4.534 (1.03) | 4.529 (1.03) | 4.532 (1.02) | 6.304 (1.18) |
| 1.50 | 1e6 | 1.991 (0.90) | 2.011 (0.91) | 1.970 (0.89) | 3.309 (1.14) |

R9/R3 in brackets. Admitted states: 818–839 at R = 3 and 864–884 at R = 9 (1.10 Å); 1016–1044 and 1169–1191 (1.50 Å).

#### Cost

Seconds per run at R = 9:
- N2 10o at 1.10/1.50 Å: en 182–393 s, against 10–23 s for en_config and the gradient (R = 3: 11–30 s against 3–5 s).
- N2 14o (Mac): en 2264–6994 s, en_config 80–174 s, gradient 55–147 s.

From R = 3 to R = 9 on the same machine (Fe2S2, N2 10o), en grows 5–18× and en_config and the gradient 2.4–5.7×. This
was not profiled. The 14o R = 3 times are from the cloud container and cannot be compared with the Mac's.

#### Reading (R = 9)

- More rounds lower the error of the three PT-family scorers in most cells. The size of the gain tracks whether
  admission had saturated by R = 3:
  - **Fe2S2**: 2–3× lower error at every budget. Admission had not saturated at R = 3 (29–44 more states admitted at
    R = 9), and at R = 3 1e7 all four arms sat at 0.22 mHa. That plateau was therefore set by admission reach, and the R = 9
    gain is mostly admission, not allocation. The two are confounded in this comparison.
  - **N2 10o**: admission is identical, so this cell isolates more rounds of allocation. This differs from the
    2026-10-04 exploration-share runs (no admission, no targeting), where R = 9 at an even round 1 looked worse on N2 (exact PT
    ×1.30, not significant; `docs/unsolved/2026-10-04_exploration_share.md` §0). Which setting difference causes this is not
    tested. The gain is 0–13% at 1e5–1e6 (median 6%,
    all 16 cells below 1). At 1e7 it is within ±5% on 1–2 pairs, and 1.50 Å is 1–2% worse.
  - **N2 14o**: 4–11% better at 1e6, mixed (0.97–1.03) at 1e5. Admission also grew (5–7% more states at 1.10 Å,
    14–16% at 1.50 Å), so this is confounded as on Fe2S2, though less.
- **Uniform gets worse with more rounds on N2** (1e5–1e6: 1.08–1.42× in 10o at 1.10/1.50 Å, 1.01–1.03× at 2.50 Å,
  1.14–1.20× in 14o), even though its
  dimension grows. The adaptive–uniform gap therefore widens (10o 1.10 Å 1e5: 2.14×). Not investigated; one guess is that
  more uniform rounds put more shots on low-weight admitted states.
- **The scorer ranking does not change**:
  - en_config equals en within 1%.
  - The gradient is within about 4% of both at 1.10/1.50 Å and on Fe2S2.
  - At 2.50 Å the gradient still beats en_config, by a slightly smaller margin than at R = 3.

### Round-1 uniform share at R = 9 (2026-10-18; design and readout declared before the runs)

**Question.** Does a larger uniform round 1 help the allocation scorers under admission and singlet targeting?
- A larger round 1 gives admission and the first scores a better ψ0, and leaves fewer shots for the adaptive rounds.
- These scorers learn nothing from samples: they score from ψ0 and each state's support. States outside the seed get no
  round-1 shots. So a larger round 1 can only help through ψ0.

**Arms.**
- `--first_round_uniform_frac` u ∈ {1/9, 1/3, 1/2} at R = 9. u = 1/9 is the unset default, i.e. the R = 9 runs above.
- At u = 1/3, round 1 is the same as round 1 of R = 3 (per-state seeding). u = 1/3 against R = 3 therefore holds round 1 fixed
  and measures only the split of the adaptive budget into 8 rounds instead of 2.
- Scorers: en_config and the gradient. en is left out: it is within 1% of en_config here and 10–17× slower.
- N2 10o at 1.10, 1.50 and 2.50 Å, errors after rotation. Admission saturates there, so u changes only ψ0 and the allocation.
- Fe2S2 {10}, unrotated. Admission is still growing at R = 9, so u can also change which states get admitted.
- Budgets 1e5, 1e6 and 1e7; replicates 1–3 with the seeds above.
- The 8 missing u = 1/9 baselines at 1e7 (en_config and gradient, N2 10o, replicates 2–3) are run too, so that every cell has
  3 pairs.

**Readout.**
- Per cell: the paired geometric-mean fold against u = 1/9, with the number of pairs below 1.
- Pooled per (system, scorer, u): the geometric mean over all pairs.
- A pooled fold below 0.95, with at least two thirds of the pairs below 1, reads as "a larger round 1 helps". Above 1.05, with
  two thirds above 1, it reads as "it hurts". Anything else reads as no detectable effect. With 3 replicates per cell, effects
  of a few percent cannot be resolved.

**Context.** Without admission or targeting (`docs/unsolved/2026-10-04_exploration_share.md` §0), N2 preferred about 0.1 to
1/3 of the budget in round 1 and Fe2S2 more, all within bootstrap noise.

**Results (2026-10-18; 152 runs, all exit 0, ⟨S²⟩ = 0, no configuration below E0).** Per-run rows: `u_test_runs.csv`.

Declared readout: pooled paired fold against u = 1/9 over all cells, with pairs below 1.

| system | scorer | u = 1/3 | u = 1/2 |
|---|---|---|---|
| Fe2S2 {10} | en_config | 1.034 (1/9): no detectable effect | 1.085 (0/9): **hurts** |
| Fe2S2 {10} | gradient | 1.044 (0/9): no detectable effect | 1.105 (0/9): **hurts** |
| N2 10o | en_config | 1.021 (14/27): no detectable effect | 1.027 (13/27): no detectable effect |
| N2 10o | gradient | 1.016 (13/27): no detectable effect | 1.020 (12/27): no detectable effect |

Per cell: fold against u = 1/9 (pairs below 1), en_config / gradient.

| system | shots | u = 1/3 | u = 1/2 |
|---|---|---|---|
| Fe2S2 | 1e5 | 1.08 (0/3) / 1.09 (0/3) | 1.19 (0/3) / 1.21 (0/3) |
| Fe2S2 | 1e6 | 1.03 (0/3) / 1.03 (0/3) | 1.05 (0/3) / 1.09 (0/3) |
| Fe2S2 | 1e7 | 1.00 (1/3) / 1.01 (0/3) | 1.02 (0/3) / 1.02 (0/3) |
| N2 1.10 Å | 1e5 | 1.06 (1/3) / 1.08 (1/3) | 0.92 (3/3) / 0.92 (3/3) |
| N2 1.10 Å | 1e6 | 1.00 (2/3) / 1.01 (2/3) | 1.02 (1/3) / 1.04 (0/3) |
| N2 1.10 Å | 1e7 | 0.98 (3/3) / 0.98 (2/3) | 0.96 (3/3) / 0.96 (3/3) |
| N2 1.50 Å | 1e5 | 1.06 (1/3) / 0.97 (2/3) | 1.06 (1/3) / 0.96 (2/3) |
| N2 1.50 Å | 1e6 | 0.96 (3/3) / 0.97 (3/3) | 0.99 (2/3) / 0.99 (2/3) |
| N2 1.50 Å | 1e7 | 0.99 (3/3) / 0.99 (2/3) | 1.00 (3/3) / 1.00 (2/3) |
| N2 2.50 Å | 1e5 | 1.06 (1/3) / 1.03 (1/3) | 1.12 (0/3) / 1.10 (0/3) |
| N2 2.50 Å | 1e6 | 1.04 (0/3) / 1.05 (0/3) | 1.08 (0/3) / 1.10 (0/3) |
| N2 2.50 Å | 1e7 | 1.04 (0/3) / 1.07 (0/3) | 1.11 (0/3) / 1.12 (0/3) |

**Reading.**
- No pool and no system shows a larger round 1 helping. By the declared rule, u = 1/2 hurts on Fe2S2 (×1.085–1.105, 0 of
  18 pairs better), mostly at 1e5 (×1.19–1.21), fading to ×1.02 at 1e7. u = 1/3 on Fe2S2 stays under the 1.05 bar
  (×1.03–1.04), but it is worse in 17 of 18 pairs.
- N2 by geometry (descriptive; the declared readout pools the geometries):
  - At 2.50 Å, a larger round 1 is worse in every cell: u = 1/2 ×1.08–1.12 with 0 of 18 pairs better, u = 1/3 ×1.03–1.07
    with 2 of 18. It also gives a larger final set (×1.13–1.17 at u = 1/2).
  - At 1.10 and 1.50 Å the folds scatter both ways (×0.92–1.08).
- Why (a hypothesis, untested):
  - At 1.10 and 1.50 Å, and on Fe2S2, the seed is a single state whose support saturates fast (N2 1.10 Å, u = 1/3, 1e5:
    32 distinct determinants from 33,334 round-1 shots). Extra round-1 shots there change ψ0 little, and they take budget from the adaptive rounds.
  - That cost seems to matter where many admitted states compete for the adaptive budget (Fe2S2: 148; N2 2.50 Å: 307), more
    than at 1.10 and 1.50 Å (107–115).
  - At 2.50 Å, round 1 spreads uniformly over the three seed sectors, which is the uniform allocation that lost to the
    scorers at 2.50 Å above.
- **R = 9, u = 1/3 against R = 3** (round 1 identical, so only the split of the adaptive budget differs):
  - N2: ×0.93–0.94 at 1e6 (17 of 18 pairs better), ×0.98–1.00 at 1e5, ×0.99–1.01 at 1e7. More, smaller adaptive rounds help
    without shrinking round 1.
  - Fe2S2: ×0.37–0.50 (the admission confound, as above).
- **Verdict:** keep the even round 1 (u = 1/R) for these scorers under admission. These scorers have no priors to warm
  up, so the round-1 share is not where the remaining error is.

## Reading

- Singlet targeting is the change with the largest effect: it frees Fe2S2 admission from the S = 5 trap (15.78 → 0.22 mHa).
- The negative-denominator problem does not arise with the seeds in use. en_config matches en wherever it does not arise
  and helps in the stress test where it does (0.85 at 1e5), at a fraction of en's cost.
- Gradient against EN:
  - Equal within a few percent at N2 1.10/1.50 Å (10o and 14o) and on Fe2S2.
  - Lower error at N2 2.50 Å (10o), increasingly with budget: 0.95 / 0.92 / 0.88, 8 of 9 paired comparisons. With
    per-state seeding the budgets share random streams, so the 9 are not independent; read it as descriptive (n = 3).
  - Why the gradient helps at 2.50 Å is not known: the dimensions match within 1%, so it funds different determinants,
    not more of them. One untested guess is that EN's 1/gap weighting over-concentrates shots on near-degenerate
    configurations.
- Adaptive against uniform:
  - Adaptive wins at N2 1e5–1e6 (1.03–1.57×) and at every budget at 2.50 Å.
  - Uniform is about 5% better at N2 1.10/1.50 Å 1e7.
  - On Fe2S2 under admission the two are mixed.

## Not done

- R = 9: N2 10o `en` at 2.50 Å and 7 of the 1e7 replicates, all en or uniform (stopped at the cloud time limit). Admission and
  allocation are confounded in the Fe2S2 and N2 14o R = 9 gains; separating them needs R = 9 with admission frozen after
  round 3, or R = 3 with the R = 9 admitted set.
- More replicates (6 would allow paired significance tests); N2 14o at 2.50 Å (the 14o admission study has no 2.50 Å
  cells) and at 1e7.
- Fe2S2 energies after rotation.
- Configuration-level LOO / Good-Turing (in-bag deflation by whole configurations, which is ≥ 0 by the singlet
  variational principle). Those scorers are refused under growth/admission anyway.
- sqdlab registry and plot entries for the new scorers.
- Angles referenced to the round's ψ0: implemented 2026-10-20 (`docs/unsolved/2026-10-18_psi0_referenced_angles.md`), together
  with the π/4 cap on every EN-CSF angle (bug ledger O-31). These runs predate both: their angles cap only psi_ref's own rows.
  Nothing here has been rerun with either change.
