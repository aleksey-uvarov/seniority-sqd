# N2 (10e,14o): the window floor, and sector growth as a way to start the adaptive scheme (merged 2026-10-06; supersedes `2026-10-05_n2_14o_floor.md` and `2026-10-06_sector_growth.md`)

**Options since 2026-10-07** (the round-1 refactor, `plan_2026-10-06_unify_first_round_share.md`, revision 8): growth is the explicit `--gradual_sector_growth` (sqdlab knob `gradual_sector_growth`) with `--initial_sectors` and `--sector_step`, both mandatory; it runs every round until every built sector is active (a run that cannot get there in R rounds is refused), so `--sector_expansions` is retired. The round-1 share is `--first_round_uniform_frac` (decimal or fraction; round 1 = ceil(u*N) uniform shots); `first_round_share` and `sector_expansions` are read-only legacy knobs that only load old rows. `--exploration` is retired (accepts only 0). New runs log round 1 as `shots_explore` (`shots_adapt` = 0). The derived column `sector_growth` is now `gradual_sector_growth`; `uniform_budget_share` is undefined for `uniform_sectors`. The runs below map exactly: every 14o growth arm (step 4, two expansions, senset 0-2-4-6) has the same active sectors per round under the new rule, and `first_round_share` f is `first_round_uniform_frac` f. The text below keeps the options as they were when it was written.

Written for: the owner, as the single record of the 2026-10-05/06 validation of the sector pipeline (E1 the floor, E2 sector growth). The text of both earlier documents is kept below as Parts 1 and 2 (declarations and amendments are dated and were written before the runs they describe); Part 3 is new (the window against shots-per-state tension), Part 4 lists corrections and open caveats.

## Summary

- **The 35 to 40 mHa plateau of the 14o pilot is the CSF window's confinement of open shells**, not shots, rotation cap or dimension (Part 1). The sampler reaches the best state the window allows to within about 1 mHa. The window ranking is geometry dependent (2-11 beats 0-9 at 2.50 A), so a window rule can be validated offline against exact confined optima.
- **Sector growth** (round 1 on the initial sectors, then every sector within `sector_step` of an active one added at the start of each of the next `sector_expansions` rounds) was run on N2 10 orbitals (3 replicates, 1e4 to 1e6 shots; step 2, two expansions) and on N2 14 orbitals (1 replicate, 1e4 to 1e7 shots; step 4, two expansions) (Part 2).
  - Exact PT with growth reaches the **same energy** as exact PT without it, at 14o with a 2.4 to 3.3 times smaller diagonalized space; at 10o growth was worse at R = 3 (the {0} starts were capped at Omega 4) and neutral at R = 9.
  - Uniform allocation over the active sectors beats non-adaptive uniform sampling at low budgets.
- **Conditions that hold for every 14o figure of Part 2** (they are also drawn in a box on each figure): N2, cc-pVDZ, HF orbitals; (10e, 14o) active space, frozen core 2, frozen virtuals 12; CSF window 0-9, pair window 0-13; seniority set 0-2-4-6 (there is no sector 8); EN-CSF angles, psi_ref seniority 0, sidecar orbital energies; final analytical rotation (20 macro-iterations); exploration 0, adaptation 1; initial sectors {0} at 1.10 and 1.50 A and {0, 2, 4} at 2.50 A; sector step 4, two expansions; one replicate; per-state seeding. The round-1 share is the swept knob: an even split (1/R of the budget; 0.333 at R = 3, 0.111 at R = 9), 10 % or 25 %.
- **Window 2-13 (Part 5, 2026-10-07; R = 3, one replicate):** growth again reaches the same energy as no growth, in a 2 to 7 times smaller space, and both arms sit 0.7 to 3 mHa above the 35-47 mHa window floor at 1e7, so the lower floor did not make the testbed able to show an energy gain. The four-arm R = 9 design is pending.
- **Window 0-13 with the CSF-span screen (Part 6, 2026-10-08; R = 3, one replicate, 1e5 to 1e7):** the window floor is gone (screened floor 0.045 / 0.047 / 0.229 mHa). Exact PT reaches 0.54 / 1.09 / 3.58 mHa at 1.10 / 1.50 / 2.50 A at 1e7 (no growth), 9 to 60 times below windows 0-9 and 2-13, below chemical accuracy at 1.10 and 1.50 A; the error now falls with the budget. Growth gives the same energy at 1e5 and 1e6 (c / a 0.89 to 1.00) and is mixed at 1e7 (1.06 / 1.29 / 1.02), in a 0.36 to 0.79 times smaller space, and has the lower error at equal dimension. Exact PT beats non-adaptive uniform 5 to 10 times at 1.10 and 1.50 A up to 1e6, 1.4 to 2 times at 2.50 A. The no-growth arm funds every state (about 21 shots each in round 1 at 1e5).
- **What the 14o result cannot say (before Part 6):** whether growth improves the energy. Window 0-9 sets a floor of 24 to 41 mHa that hides any gain of a few mHa; window 2-13 has a lower floor and is the real test, but it raises the shots-per-state problem of Part 3. Part 6 removes the floor; one replicate still cannot separate the arms at 1e7.

## Part 1. What sets the 35 mHa floor of the 14o pilot? (declared 2026-10-05, before any result)

E1 of the sector-pipeline validation plan. The 14o pilot (`docs/solved/handoff_2026-10-02_n2_14o_pilot.md`, 1.50 A, replicate 1) plateaus at 35 to 40 mHa from 1e6 shots
on, for every CSF window; the windows differ by only 2.5 to 5 mHa, so the pilot cannot rank windows. Until the floor is understood, no window rule can be validated on 14o.

### Hypotheses

- **H1, selection.** The sampled alpha/beta string set U misses strings that carry FCI weight, while a better-chosen set of the same size would reach far lower energy.
- **H2, dimension.** Even the best set of |U| strings (oracle, from the FCI marginal weights) is far from FCI in this frame, so the plateau is inherent to SQD at this size.
- **H3, rotation cap.** The final analytical rotation stops at 20 macro-iterations (`converged = False`; the energy was still falling about 2e-5 Ha per iteration), and more iterations would lower the floor.

### Measurements (1.50 A, replicate 1, window 0-9, saved samples, no new sampling)

1. **Oracle string curve.** FCI vector from `results/n2_14o/pilot/cache/fci`. Rank alpha strings by marginal weight w_s = sum_t C[s,t]^2 (the state is a singlet, so beta is the same). For
   n in a grid up to 2002, diagonalize H in the product space of the top-n alpha strings x the top-n beta strings (unrotated frame). Error against FCI in mHa.
2. **Sampled sets in the same frame.** For each saved sample file (1e4 to 1e7, R = 3 and 9), U = union of the alpha and beta strings of the sampled determinants (spin-complete), |U|, the FCI weight captured
   sum_{s in U} w_s, and the unrotated product-space energy error. Compared with the oracle at the same n.
3. **What is missing.** For the largest set (1e7, R = 9): the FCI marginal weight of the strings not in U, by excitation level from the HF string and by whether the excitation reaches an orbital outside the CSF window (10 to 13) or the core (0, 1).
4. **Rotation cap.** Re-run the post-processing rotation on the 1e6, R = 9 samples with 20 and 100 macro-iterations (scratch copy; the pilot data is not touched).

### Decision rules (fixed now)

- H1 supported if, at the |U| of the 1e7 samples, the oracle error is below half the sampled unrotated error. Then the floor is a sampling/ansatz problem and a better sector/window rule could matter.
- H2 supported if the oracle error at that |U| is above 0.8 times the sampled unrotated error. Then 14o at this dimension is not a window testbed; the options are a larger budget in dimension or a different testbed.
- H3 supported if 100 macro-iterations lower the rotated error at 1e6 R = 9 by more than 5 mHa against 20.
- The hypotheses are not exclusive; all three numbers are reported whatever they are.

### Scope

Offline, one geometry, one replicate, no new sampling in step 1 to 3. The other two geometries (1.10, 2.50 A) are a second step and need new pilot samples (the pilot was run at 1.50 A only); they are declared after these numbers.
Code: `experiments/n2_14o_floor_2026-10-05/`. Nothing is committed.

### Results (run 2026-10-05/06, 1.50 A replicate 1 for the sample-based rows; scripts in `experiments/n2_14o_floor_2026-10-05/`)

**Verdict: the 35 to 40 mHa plateau is the CSF window's confinement of open shells, nothing else.** The sampler reaches the best state the window allows to within about 1 mHa; H1 (as a sampling problem) and H2 are wrong in the sense stated, H3 is rejected.

Best state with open shells confined to the window and seniority <= 6 (`seniority_truncated_ground_state`, error against FCI, mHa), against what the pilot samples reach:

| window | unrotated, confined optimum | unrotated, samples 1e7 (R=3 / 9) | rotated (1e6 rotated FCIDUMP), confined optimum | rotated, pilot samples 1e6 (R=3 / 9) |
|---|---|---|---|---|
| 0-9  | 64.8 | 65.7 / 65.3 | 37.1 | 38.0 / 38.0 |
| 2-11 | 77.1 | 77.9 / 77.5 | 39.7 | 40.4 / 40.4 |
| 2-13 | 46.6 | 48.0 / 47.7 | 34.2 | 34.9 / 35.2 |

- **Rotation cap (H3) rejected:** 1e6, R=9, 0-9: 100 macro-iterations give -108.95436 Ha against -108.9542 at 20 (0.2 mHa; the rotated error moves from 38.0 to 37.8).
- **Dimension (H2) rejected:** at the diagonalized dimension of every sample file, the best set of that size (top determinants by FCI weight) is 0.02 to 2.9 mHa from FCI; the sampled sets are 48 to 85 mHa (unrotated) at the same size.
- **What is missing:** the FCI weight missing from the largest sampled sets is configurations with open shells outside the window: 0-9: 0.0309 of 0.0312 in configurations with an electron in orbitals 10 to 13; 2-13: 0.0235 of 0.0240 without orbitals 0, 1 both doubly occupied (top missing configurations all have an open shell in orbital 0). The FCI weight captured stays at 0.962 to 0.976 from 1e4 to 1e7 shots.
- **Correction of earlier notes:** the claim that the pilot "beats the open-shells-confined-to-W projected energy" compared rotated sampled energies with unrotated confined energies. In the same frame the sampled energy sits 0.5 to 1.1 mHa above the confined optimum, so the window is not soft, and "the plateau is not from the window" was wrong.
- **Other geometries (unrotated confined optima, mHa):**

  | window | 1.10 A | 1.50 A | 2.50 A |
  |---|---|---|---|
  | 0-9  | 58.9 | 64.8 | 58.7 |
  | 2-11 | 62.9 | 77.1 | 54.0 |
  | 2-13 | 35.5 | 46.6 | 38.9 |

  The window order is not the same at every geometry (2-11 beats 0-9 at 2.50 A). These are exact and need no sampling, so they are the ground truth for testing the window-ranking score at all three geometries.


## Part 2. Sector growth (declared 2026-10-06, before any run; amendments and results below)

> Note (2026-10-06, evening): the owner deleted the 10-orbital study (its TOML, runs, `results/n2/sector_growth`, `sector_growth_analysis.py` and `sector_growth_tests.csv`). The 10-orbital numbers below are the only record; the 14-orbital study is kept.

E2 of the sector-pipeline plan. The idea: a reference (here the owner's reading of the exact ground state) names the few seniority sectors that carry the state, round 1 samples only those,
and the sectors 2 above and below are opened at the start of the next rounds, with at most two expansions, after which the active set is fixed. Round 1 is the "explore phase".
The reference is not computed in this study (the DMRG proxy is a separate step); the initial sectors are read off the exact ground state by the owner: {0} at 1.10 and 1.50 A, {0, 2, 4} at 2.50 A.

### Implementation (opt-in, default unchanged; tests in `test_suite/test_sector_growth.py`)

(Superseded 2026-10-07: the options below are those of 2026-10-06. Today: `--gradual_sector_growth --initial_sectors 0-2-4 --sector_step 2
--first_round_uniform_frac 0.25`, round files `_sectors0-2-4_step2_firstrounduniformfrac0.25`; see the note at the top.)

- `adaptive_sample(sector_of, initial_sectors, sector_expansions, sector_step, first_round_share)`. A state's sector is its `lead_sen` (all determinants of a UCSF share their open shells, so this is its seniority).
  Round 1 allocates over the states of the initial sectors only; at the start of rounds 2 to 1 + `sector_expansions` the active set gains the sectors +-2 of every active sector that has states.
  Every allocation component and the scorer see only the active states; an inactive state gets no shots and no score. A state of a newly opened sector is scored like any other, from the current ground state.
- `first_round_share`: share of the budget spent in round 1 (uniform over the active states, there is no score yet); the other rounds split the rest evenly. Absent: an even split, so round 1 gets 1/R of the budget.
  Needs exploration 0 and adaptation 1.
- New scorer `uniform_sectors` (constant score: every round spreads its budget evenly over the active states), so growth can be run without a scorer. Registered as method `uniform_sectors`.
- CLI `--initial_sectors 0-2-4 --sector_expansions 2 --first_round_share 0.25`; driver and registry knobs `initial_sectors`, `sector_expansions`, `first_round_share`; round files carry
  `_sectors0-2_expand2_firstshare0.25`.

### Design

Study `studies/n2_sector_growth.toml` (runs in `experiments/N2_sweep_sector_growth/`, reports in `results/n2/sector_growth/`), N2 (10e,10o), HF frame, 1.10, 1.50 and 2.50 A, replicates 1 to 3 of the main experiment's seeds
(`seed_salt = n2`, per-state seeding, so every run pairs with its non-growth run), 1e4, 1e5, 1e6 shots, final analytical rotation (20 macro-iterations). Fixed: EN-CSF angles, CSF and pair window 0-9, seniority set
0-2-4-6, W = 1, completion off, exploration 0, adaptation 1.

| knob | levels |
|---|---|
| round-1 share | even split (1/R: 33 % at R = 3, 11 % at R = 9), 10 %, 25 % |
| scorer | exact PT without amplitude access (`en`), uniform over the active states (`uniform_sectors`) |
| rounds R | 3, 9 |
| initial sectors | {0} (1.10, 1.50 A), {0, 2, 4} (2.50 A) |
| expansions | 2 (fixed) |

Expansion timing is fixed at rounds 2 and 3 whatever R (so at R = 9 the active set is complete from round 3 on, and the remaining seven rounds run on all of {initial +-4}). At R = 3 the last
round is the only one on the fully grown set. Whether later expansion helps at R = 9 is not tested here.
From {0} the active sets are {0}, {0, 2}, {0, 2, 4}; from {0, 2, 4}: {0, 2, 4}, {0, 2, 4, 6}, {0, 2, 4, 6} (the set has no sector above 6).

References, read in place (nothing regenerated): the main experiment (all sectors from round 1, R = 3 and 9, exact PT; the non-adaptive uniform baseline in the same directory) and, at 1.10 and 2.50 A only,
the exploration-first-round arms (`studies/old_adhoc_and_neg/n2_exploration_first_round.toml`, R = 9 at e = 0.25 is the current candidate default). The first-round studies have no 1.50 A runs.

### Analysis (declared now; script `experiments/sector_growth_analysis_2026-10-06/sector_growth_analysis.py`, written before the runs finish)

Error after the final rotation against FCI (mHa); a unit is (system, replicate), 9 units (3 geometries x 3 replicates; 6 for contrasts against the first-round arms, which lack 1.50 A), each with its three budgets.
Contrasts are geometric-mean error ratios over the three budgets per unit, paired Wilcoxon permutation test over units, BH over every test of the study; "better" or "worse" needs q < 0.05.

1. **Growth against no growth (the question).** For each scorer in {en, uniform}, each R and each round-1 level: growth arm against the same scorer and R without growth (main experiment, all sectors from round 1).
   At R = 9 also against the first-round arm R = 9, e = 0.25 (en only), the current candidate default.
2. **Round-1 share.** 10 % and 25 % against the even split, same scorer and R (is more exploration of the initial sectors worth it).
3. **Scorer inside growth.** `en` against `uniform_sectors`, same share and R (is the scorer needed once the sectors are restricted?). And `uniform_sectors` against non-adaptive uniform sampling (is growth alone better than uniform over all states?).
4. **Rounds.** R = 9 against R = 3 inside the growth arms, same share level.
5. Descriptive, not tested: fraction of the shots spent in sectors that carry less than 1e-4 of the FCI weight (from the round histories), and the diagonalized dimension at equal error.

Decision rule (fixed now): growth is worth keeping as an option if contrast 1 is better in the pooled units for exact PT at some declared (share, R) and not worse at any other budget cell by more than 10 % in the pooled geometric mean;
whether it replaces the default is the owner's decision, as for the exploration share.
The N2 10-orbital set has only the sectors 0 to 10 and seniority <= 6 is allowed, so the sector space is small; a null result here says little about Fe2S2 (30e, 20o), which is the reason for the method and where DMRG is the only reference.

Compute: 3 geometries x 3 replicates x 3 budgets x 2 R x 3 round-1 levels x 2 scorers = 324 sampling configurations, about the cost of the exploration-first-round sweeps (68 min for 160 calls at four calls at once).

### Results (run 2026-10-06 01:48 to 02:40 EDT; 3 replicates x 3 geometries; report `results/n2/sector_growth`, tests `experiments/sector_growth_analysis_2026-10-06/sector_growth_tests.csv`)

All 36 declared tests are in the CSV (BH over all of them); the folds below are geometric-mean error ratios (below 1 = the first arm is better), over the three budgets and nine units.

- **Contrast 1, exact PT, growth against no growth: the decision rule is not met.** R = 3: worse (1.25 even split, 1.34 at 10 %, 1.27 at 25 %; q = 0.015, 0.038, 0.068). R = 9: neutral (0.96, 0.95, 0.94; q = 0.94).
  Against the current candidate default (R = 9, e = 0.25 in round 1; 6 units): 1.04, 1.01, 1.02, all ns. No arm is better than no growth, so the rule's first condition fails.
- **By geometry and budget (exact PT, R = 3 and 9, no-growth = 1):** at 1.10 and 1.50 A (initial {0}) growth is worse at high budgets: 1.7 to 2.2 at 1e6, 1.1 to 1.4 at 1e5, about 1 at 1e4 (0.73 at 1.10 A, R = 3). At 2.50 A (initial {0, 2, 4}) it is far better at 1e4 (0.23 to 0.27 at R = 9, 0.85 to 1.0 at R = 3), 0.6 at 1e5 and neutral at 1e6.
- **Why the 1.10 and 1.50 A loss is structural, not a sampling effect:** from {0} two expansions reach only {0, 2, 4}, so Omega = 6 is never sampled, and Omega <= 4 costs 0.34 (1.10 A), 2.04 (1.50 A) and 2.93 mHa (2.50 A) above FCI in the exact Omega-truncated ground state (`seniority_truncated_ground_state`, 10 orbitals).
  At 1.50 A that floor is above chemical accuracy and above the 1e6 error of the baseline (about 1 mHa). At 2.50 A the start {0, 2, 4} grows to 6 and is not capped. So the declared "at most two expansions" caps the {0} starts at the very Omega that costs accuracy.
  Not yet tested: 3 expansions (or a {0, 2} start) at 1.10 and 1.50 A.
- **Contrast 3, scorer inside growth: the scorer is needed.** Exact PT beats uniform over the active states in every cell: 0.55 to 0.70 (q = 0.015). Growth with uniform allocation beats non-adaptive uniform sampling by 0.30 to 0.36 (q < 0.03), so restricting to the important sectors alone is a large gain over uniform over all states, but uniform is a weak baseline.
- **Contrast 2, round-1 share:** exact PT: no effect at either R (0.98 to 1.07, ns). Uniform over the active states: 25 % helps at R = 9 (0.88, q = 0.023), 10 % hurts (1.02, q = 0.015).
- **Contrast 4, rounds:** inside growth, R = 9 beats R = 3 for exact PT (0.90 even split ns, 0.82 at 10 % q = 0.015, 0.87 at 25 % q = 0.023); not for uniform.
- **Behaviour worth knowing:** in the round that opens a sector, exact PT puts almost the whole round into the new sector (1.10 A, R = 3, 1e6 shots: 32,796 of 33,333 shots in round 3 go to Omega = 4, 53 to Omega = 2, 484 to Omega = 0), because its unsampled states carry the largest scores. At R = 3 the new sector's discovery has no later round to correct it, which fits the R = 3 loss.
- Limits: N2 10 orbitals only (sectors 0 to 10, senset <= 6), three replicates, one fixed expansion schedule (rounds 2 and 3), 1e7 not run, initial sectors read off the exact state (not a DMRG proxy).

### 14-orbital addendum (declared 2026-10-06, before any 14o run; owner: the 14o system, window 0-9, one replicate)

The 10-orbital study above is the wrong testbed for the pipeline, which is aimed at larger spaces; this addendum repeats it on N2 (10e,14o), the system of the 14o pilot and of the window investigation
(`2026-10-05_n2_14o_floor.md`). Study `studies/old_adhoc_and_neg/n2_14o_sector_growth.toml` (runs in `experiments/N2_14o_sweep_sector_growth/`, reports in `results/n2_14o/sector_growth/`).

- Same mechanism and knobs. Initial sectors {0} at 1.10 and 1.50 A, {0, 2, 4} at 2.50 A, two expansions, exact PT without amplitude access and uniform over the active states, R = 3 and 9, round-1 share even / 10 % / 25 %, 1e4 to 1e6 shots.
- CSF window 0-9, pair window 0-13, seniority set 0-2-4-6, EN-CSF angles, final analytical rotation (20 macro-iterations); the pilot's UCSF cache is reused (466 states; the 1.10 and 2.50 A caches are built on the first call).
- **One replicate** (owner), so the study is descriptive: no test is declared. The no-growth baseline (exact PT at R = 3 and 9, and non-adaptive uniform) is run in the same study at all three geometries, so every ratio is paired under per-state seeding with its baseline.
- Reported, with no threshold: per geometry and budget, the error of each growth arm in mHa and its ratio to the baseline with the same scorer and R; the diagonalized dimension; and the 14o Omega-cap floors of window 0-9 and 2-13 (energy of the exact state truncated at Omega <= 2, 4, 6), since the 10o result showed that a cap
  at Omega <= 4 is a floor that dominates at high budgets. Window 0-9 itself sets a floor of 58.9 / 64.8 / 58.7 mHa unrotated (37 mHa rotated at 1.50 A), so differences between arms of a few mHa sit on a large constant offset; ratios understate them, differences do not.
- Expected cost: 43 sampling configurations per geometry, 129 in all, plus the three warm-ups; about the pilot's 0-9 cell times at 1e4 to 1e6 (seconds to minutes), the rotation 3 to 5 minutes per call.

**Amendment to the 14o addendum (owner, 2026-10-06 07:50, before any growth block ran; only the baseline had started):** the active set must end as {0, 2, 4, 6}. From {0} that takes three expansions (rounds 2, 3 and 4), from {0, 2, 4} one (the second and third are no-ops), so
the 14o study uses `sector_expansions = 3` for every growth block instead of 2. This replaces the "at most two expansions" of the 10-orbital study, whose {0} starts were capped at Omega 4 (see its results); the 10-orbital {0} starts have not been rerun with 3.
Exact-state caps at 14o, window 0-9 (mHa above FCI): Omega <= 4 / 6 = 59.2 / 58.9 at 1.10 A, 66.5 / 64.8 at 1.50 A, so a cap at 4 costs 0.3 and 1.7 mHa there.

**Second amendment (owner, 2026-10-06 08:00, still before any growth block ran; supersedes the three-expansion amendment):** the sectors grow {0} -> {0, 2, 4} -> {0, 2, 4, 6, 8}, i.e. two expansions that each add every sector within 4 of an active one.
New knob `sector_step` (main.py `--sector_step`, default 2, which is the old behaviour: only the neighbours +-2; round files carry `_step4` when it is not 2). The 14o study uses `sector_expansions = 2`, `sector_step = 4`.
Sector 8 does not exist in the 14o study (seniority set 0-2-4-6, the pilot's UCSF cache), so the sets actually used are {0} -> {0, 2, 4} -> {0, 2, 4, 6} from {0}, and {0, 2, 4} -> {0, 2, 4, 6} -> {0, 2, 4, 6} from {0, 2, 4}; adding sector 8 would need a new senset and caches and a new baseline.

**Third amendment (owner, 2026-10-06 10:00, before any growth block ran):** the 14o study also runs 1e7 shots (budgets 1e4, 1e5, 1e6, 1e7). The baseline block, which had started with three budgets, resumes and adds the fourth.

### 14-orbital results (run 2026-10-06 09:38 to 14:04 EDT; N2 (10e,14o), window 0-9, 1 replicate, 1e4 to 1e7 shots; report `results/n2_14o/sector_growth`, table `experiments/sector_growth_analysis_2026-10-06/sector_growth_14o_table.csv`)

Descriptive, as declared (one replicate: no test). Sector schedule actually used: step 4, two expansions, {0} -> {0, 2, 4} -> {0, 2, 4, 6} at 1.10 and 1.50 A, {0, 2, 4} -> {0, 2, 4, 6} at 2.50 A (the second expansion is a no-op; sector 8 does not exist in the 0-2-4-6 set).
Errors after the final rotation against FCI (mHa).

- **Exact PT, growth against the all-sector baseline: the same energy.** Ratios are 1.00 in almost every cell. Pooled geometric mean over the cells per budget: 0.95 to 0.96 at 1e4, 1.00 to 1.02 at 1e5 and 1e6, 1.00 at 1e7, for all three round-1 shares. The few outliers (1.50 A R = 3 at 1e4: 0.93; 2.50 A: 0.83 at R = 9 1e4, 1.07 to 1.13 at 1e5 and 1e6 for some arms) are single-replicate noise
  (the 2.50 A R = 9 baseline at 1e4 is 57.7 mHa against 47.6 to 47.7 in every growth arm and 47.9 at R = 3). Round-1 share (even, 10 %, 25 %) makes no visible difference.
- **But the diagonalized space is much smaller.** Exact-PT growth diagonalizes 0.30 (1e4), 0.37 (1e5), 0.42 (1e6) and 0.42 (1e7) of the baseline's determinants (geometric mean over geometries and R, even split) at the same error.
  The shots no longer spent on high-seniority states do not buy accuracy here, so the same floor is reached in a space 2.4 to 3.3 times smaller. This is the one gain seen.
- **Uniform over the active sectors against non-adaptive uniform over all states:** growth is far better at low budgets at 1.10 and 1.50 A (ratio 0.46 to 0.60 at 1e4, 0.59 to 0.69 at 1e5, 0.84 to 0.91 at 1e6, 0.96 to 0.98 at 1e7) and equal at 2.50 A (1.00; its initial {0, 2, 4} plus step 4 opens sector 6 in round 2, so almost no state is ever excluded). Dimensions are about the same (0.92 to 0.94).
- **Everything sits on the window floor.** The errors converge to 24.0 (1.10 A), 37.6 (1.50 A) and 40.9 mHa (2.50 A) at 1e7 for both arms and both scorers; window 0-9's confined optimum is 58.9, 64.8 and 58.7 mHa unrotated (37.1 rotated at 1.50 A, from the floor investigation).
  A few mHa of sector effect would sit under that offset, so this testbed can show that growth costs nothing, and how much smaller the space gets, but not whether it improves the energy; a window with a lower floor (2-13) would be the better test of the latter.
- Limits: one replicate, one window, initial sectors read off the exact state, 2.50 A growth almost equals no growth by construction.

### Analysis and figures (added 2026-10-06 after the 14o run; the first reports had no contrast declarations)

- **Declarations.** Both study TOMLs now declare seven `[[ablation]]` sections (growth against no growth at each of the three round-1 shares, round-1 share, rounds inside growth, scorer inside growth, growth-uniform against non-adaptive uniform), each reading its levels from one experiment, as the figures require.
  Two derived columns were added to `sqdlab.analysis.prepare` (and to `config._RUN_COLUMNS`): `sector_growth` (the run used `initial_sectors`; since 2026-10-07 the knob `gradual_sector_growth`, which the 14o TOML's filters now name) and `round1_share` (`none`, `even`, `0.1`, `0.25`; from `first_round_uniform_frac`, else the legacy `first_round_share`). Reports regenerated for both studies; figures in `results/{n2,n2_14o}/sector_growth/figures/ablations/`, tests in `csv/ablation_tests.csv`.
- **Tests agree with the descriptive tables.** 10o (9 units): exact-PT growth is worse at R = 3 (OLS main effect 1.23, 1.32, 1.25 for the three shares; q = 0.028, 0.031, 0.052) and the growth x R = 9 interaction is 0.74 to 0.80 (q <= 0.028), i.e. neutral at R = 9;
  scorer inside growth 0.63 (Wilcoxon q = 0.015, OLS 0.70); growth-uniform against non-adaptive uniform 0.33 (q = 0.002); R = 9 against R = 3 inside growth 0.90 (q = 0.059); round-1 share ns. 14o (3 units, descriptive; the smallest attainable p is 0.25): every fold 0.96 to 1.00 for exact PT, 0.82 for growth-uniform, nothing testable.
- **The report's own `diagnostics/seniority_shot_share` blends the arms** (it averages every experiment with the same scorer and R), so it is not used. `experiments/sector_growth_analysis_2026-10-06/sector_shares_by_arm.py` draws it per arm (`sector_shares_by_arm_{14o,10o}.png`).
  At 1e7 shots the final per-sector shot shares of exact PT are almost the same with and without growth; only the round-1 share changes them visibly at R = 3. So growth changes the early rounds, not the final allocation.
- **Plausible, not tested:** the 2.4 to 3.3 times smaller diagonalized space may come from round 1: without growth round 1 spends 1/R of the budget uniformly over all 466 states and adds many one-off determinants, with growth it spends it on the few states of sector 0. A check would compare the round-1 new-determinant counts (`round_summary` column `new_this_round`) of the two arms.


## Part 3. Larger windows against shots per state (new, 2026-10-06; a tension to design around, nothing implemented)

**The tension.** The window is the dominant error of the 14o pilot (Part 1), so the obvious move is a larger window. But the adaptive scheme allocates shots to UCSF states, and a state only teaches the scorer something once it has been drawn from enough times to show its determinants: the exact-PT scorer and the Good-Turing scorer work from what each state has produced, round 1 spreads shots uniformly over every active state, and `main.py` refuses a run with fewer shots than states (`Fewer shots than UCSFs`).
The number of states grows quickly with the window:

| window | UCSF states (pilot) | singlet CSFs, Omega <= 6 |
|---|---|---|
| 0-9 | 466 | 18,102 |
| 2-11 | 466 | 4,950 |
| 2-13 | 1,486 | 15,730 |
| open shells allowed in all 14 orbitals | not generated | 707,707 |

Already at 2-13 and 1e4 shots with R = 9 the pilot had 1,111 shots in a round for 1,486 states (0.75 per state) and one cell came out at 124.6 mHa against about 40 mHa for its neighbours. A window that carries the open-shell weight (the full 14-orbital one) has far more states than any budget below 1e7 can fund at one shot each, let alone at the tens or hundreds of shots a state needs to be explored.

**Why the scorer does not need every state sampled first.** The exact-PT scorer ranks a state that has never been sampled from the current ground state alone (its total unseen second-order energy); the sampling is needed only to fund the states that rank high. So the real constraint is on how many states are **funded** in a round, not how many exist. (Caveat in Part 4: that same property makes the scorer put almost a whole round into a newly opened group of states.)

**What to do (recommended order; each is a knob, off by default, as in the owner's flags-not-removal rule).**
1. **A minimum number of shots per funded state, `m_min`.** After the weighted allocation of a round, drop every state that got fewer than `m_min` shots and hand its shots to the rest, repeating until none is below. A round then funds at most (round budget) / `m_min` states. This is the smallest change and removes the fractional-shot regime that produced the 124.6 mHa cell. Choose `m_min` from how many determinants a state typically shows (declare it in advance; try 10, 100 and 1000 on 2-13).
2. **Grow the candidate set by orbital window, as sector growth does by seniority.** Start with the states of the smallest window that carries the state (0-9), and open the orbitals outside it (2-13, then 0-13) at the start of later rounds, funding only the states of the newly opened orbitals that the scorer ranks highest. This attacks the window floor directly, because the missing weight sits in open shells of orbital 0 (for 2-13) and in orbitals 10 to 13 (for 0-9) (Part 1), and it keeps round 1 small. It needs the scorer fix of Part 4 first, or the newly opened states will take the whole round.
3. **A prior-ranked round 1.** Instead of uniform over all states, give round 1 to the top `K = (round-1 budget) / m_min` states by a cheap, shot-free prior (the Boltzmann weights of the CSF energies already in `wisdom`, the pair-amplitude energy of the EN-CSF angles, or the expected-open-shells-outside-the-window score of the DMRG ranking in `project-csf-window-ranking`), and let the scorer reach the rest.
4. **Choose the window to fit the budget.** Take the best window by the exact confined optimum (or its DMRG score) among those with at most `K_max = (round-1 budget) / m_min` states, so the window grows with the shot budget instead of being fixed. At 1e4 shots this keeps the window small; at 1e7 it can be the full one.
5. **Explore classes, not states** (group states by their open-shell orbital set, give each class one exploration budget, split it inside the class): a fallback if 1 to 4 are not enough; not recommended first because it adds a grouping to design.

**What to record when testing it:** per round the number of funded states, the distribution of shots per funded state, and the fraction of funded states that add no new determinant (the report's `round_shares` diagnostic already has the last one), against the error and the diagonalized dimension.

## Part 4. Corrections and open caveats (2026-10-06)

- **Round-1 share, what it means.** The share arms are shares of the whole budget spent in round 1. At R = 3 the even split already puts 1/3 there, so 10 % and 25 % are *less* round-1 budget than the even split, not more exploration; at R = 9 the even split is 0.111, so 10 % is about the same as the even split and 25 % is more. Part 2 sentences that read the arms as "more exploration" should be read this way. The figures now state the round-1 share per R in their box.
- **Sector 8.** The seniority set of every run is 0-2-4-6, so no state with Omega = 8 exists and the schedule {0} -> {0, 2, 4} -> {0, 2, 4, 6, 8} ends at {0, 2, 4, 6}. The ground state does have a little weight there (8e-5, 5e-4, 1.6e-3 at 1.10, 1.50 and 2.50 A), but capping at Omega <= 6 instead of 8 costs only 0.05, 0.34 and 0.16 mHa (window 0-9). Baseline and growth have the same cap. Sampling Omega = 8 needs the set 0-2-4-6-8, new caches and a new baseline.
- **The scorer confound (from the 2026-10-06 review of the plan `plan_2026-10-06_unify_first_round_share.md`).** Exact PT without amplitude access scores a never-sampled, newly opened sector by its total unseen second-order energy, so such a sector takes almost the whole round (1.10 A, R = 3, 1e6 shots: 32,796 of 33,333 shots to Omega = 4). "Growth is worse at R = 3" (10o) is therefore confounded with the scorer: the last round cannot correct a sector it has just been flooded with. Bandit scorers at beta = 0 do the opposite (a never-sampled state scores exactly 0). Do not read the growth results as final until a score for unsampled states is chosen on purpose.
- **Floor-dominated testbed.** At 14o with window 0-9 every arm converges to the window floor (24.0, 37.6 and 40.9 mHa at 1e7), so the 14o result can show that growth costs nothing and shrinks the diagonalized space, but not that it improves the energy.
- **The built-in `diagnostics/seniority_shot_share` figure blends arms** (it averages every experiment with the same scorer and R); use `experiments/sector_growth_analysis_2026-10-06/sector_shares_by_arm.py`.
- **Line endings.** My edits had converted `main.py` and `experiments/parameter_sweep_naive_grid_search.py` from CRLF (as in HEAD) to LF, which made `git diff` show about 4,000 lines each; restored 2026-10-06, the diffs are +48/-0 and +53/-2.
- **The round-1 refactor (2026-10-07).** `studies/old_adhoc_and_neg/n2_14o_sector_growth.toml` is now seven `dir` entries (the runs are complete; the recipes are kept as
  comments) and its ablations name `gradual_sector_growth`. Its report and both analysis scripts (which now read `gradual_sector_growth` and the derived
  round-1 share through `sqdlab.analysis.prepare`) give the same numbers as before; the differences are the added columns, `curve_id` tokens, and labels
  and captions that name gradual sector growth. `studies/old_adhoc_and_neg/n2_14o_window2-13_growth.toml` (declared 2026-10-07, cites a Part 5 that this file does not
  contain yet) was written with `sector_expansions = 2`; that line is gone (same active sectors per round). Its first launch (03:07) failed on every
  adaptive call with a duplicated `adaptation` keyword in `main.py` (fixed 2026-10-07); only the no-growth arm has 3 finished configurations.
- **Sweep note.** The sweep's warm-up call used `--nparal 15`, which deadlocked the forkserver pool in the pair selection at 14o twice; the 14o study sets `cores = 6`.

## Part 5. Sector growth in window 2-13 (declared 2026-10-07, before any sampling call succeeded; results below when the runs finish)

Why: window 0-9 sets a 59 to 65 mHa floor that hides any gain of a few mHa (Part 2, 14-orbital results). Window 2-13 was chosen by the cap-free window ranking of
`hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb` (cell "Ranking CSF windows of a fixed size": least expected number of open shells outside the
window, from DMRG BD = 20); at size 12 it ranks 2-13 first at all three geometries. Window 2-13 holds 6 electrons (orbitals 0 and 1 doubly occupied), so seniority 8 cannot
exist in it and the seniority set is 0-2-4-6.

Study `studies/old_adhoc_and_neg/n2_14o_window2-13_growth.toml` (runs in `experiments/N2_14o_sweep_window2-13_growth/`, report in `results/n2_14o/window2-13_growth/`), as run:

- N2 (10e,14o), HF frame, 1.10, 1.50 and 2.50 A; CSF window 2-13, pair window 0-13, seniority set 0-2-4-6; EN-CSF angles, psi_ref seniority 0, sidecar orbital energies,
  no MP2 supplement; exact PT without amplitude access; **R = 3**; 1e5, 1e6, 1e7 shots; **one replicate**, per-state seeding; completion on, split spins off, final analytical
  rotation (20 macro-iterations); a new UCSF cache built by today's code (R-40), 1,486 states per geometry (warm-ups 2026-10-07, 37 to 39 min each, `cores = 6`).
- **Two arms**, paired under per-state seeding: (a) all sectors from round 1; (c) gradual sector growth from {0} at 1.10 and 1.50 A and {0, 2, 4} at 2.50 A, `sector_step = 4`,
  growing every round until every sector is active ({0} -> {0, 2, 4} -> {0, 2, 4, 6}; from {0, 2, 4}: {0, 2, 4, 6} from round 2). Both use the even split: 1/3 of the budget in round 1.
- Exact floors of window 2-13 (best state with open shells confined to the window, seniority <= 6; Part 1; mHa above FCI): unrotated 35.5 / 46.6 / 38.9 at 1.10 / 1.50 / 2.50 A;
  34.2 rotated at 1.50 A (in the pilot's 1e6 rotated frame, so indicative for these runs).

**Amendment (owner, 2026-10-07, before any sampling call succeeded):** the study was declared with R = 9 and four arms (no growth / growth, each with the even split 1/9 and with
0.3333 of the budget in round 1, `first_round_uniform_frac = 0.3333`); the owner reduced it to R = 3 and the two even-split arms above. At R = 3 the even split already puts 1/3 in
round 1, so the 0.3333 arms would repeat (a) and (c). **Pending, not run: the four-arm R = 9 design** (even split 1/9 against 0.3333, with and without growth). Its experiment
blocks and share ablations are kept as comments in the TOML. The first launch (03:07) failed on a `main.py` bug (`adaptation` passed twice to `adaptive_sample`, fixed by the
round-1 refactor session); no sample from it exists.

Reported (descriptive, one replicate, no test; script `experiments/window2-13_growth_analysis_2026-10-07/window2-13_growth_table.py` (deleted on 2026-12-16; last on `main` at `6cdac2bd0`)): per geometry and budget, the error against
FCI after the final rotation and before it, the ratio growth / no growth, the diagonalized dimension of each arm and their ratio, and how far each run sits above the window floor
(unrotated error minus the unrotated floor; at 1.50 A also the rotated error minus 34.2, indicative). The study declares one ablation, `growth_exact_pt`.

**Caveat on the window choice (2026-10-07, offline, no sampling; notebook `gs_seniority_14o.ipynb`, last table, now at caps 4, 6 and 8).** Both DMRG criteria, the cap-free one above and the cap-aware one of the notebook's last table (DMRG BD = 20 weight outside the allowed determinants: seniority at most the effective cap, every open shell inside the window), pick the same window in all 45 (geometry, size, cap) cells. A window keeps its place at every cap with its effective cap, min(cap, electrons in the window, 2 x size - electrons): 2-13 holds 6 electrons, so it stays at seniority <= 6 under cap 8 and is still the size-12 pick. What disagrees is DMRG against the exact state: in 17 of the 45 cells the DMRG pick is not the lowest-floor window and its floor is 2.6 to 8.3 mHa higher, because BD = 20 underestimates the missing weight (2 to 6 times at size 12). At size 12 the lowest floor is 1-12 at 1.10 A and 0-11 at 1.50 and 2.50 A: 32.9 / 41.1 / 34.2 mHa at cap 6 and 32.8 / 39.9 / 32.5 at cap 8, against 35.5 / 46.6 / 38.9 for 2-13. An earlier version of this caveat (same day) said the cap-aware pick moves to 1-12 / 0-11 at cap 8; that was wrong (2-13 had been left out of the cap-8 candidates). Window 2-13 is kept for this study (owner). **Not a relevant issue (owner, 2026-10-07).** Which of the two DMRG criteria picks the window does not matter here: they agree in every cell, and the window-2-13 runs (results below) showed that the unrotated window floor does not predict the reported error after the final rotation.

### Results (run 2026-10-07 10:08 to 13:14 EDT; report `results/n2_14o/window2-13_growth`, table `experiments/window2-13_growth_analysis_2026-10-07/window2-13_growth_table.csv`)

Descriptive, as declared (one replicate, no test). Every sampling and post-processing call exited 0; the six records of the failed 03:07 launch are flagged
`failed_sample` in the load issues (`diagnostics.md` since 2026-10-26; before, `csv/load_issues.csv`) and left out. Errors against FCI in mHa, (a) no growth / (c) growth, exact PT without amplitude access, R = 3, even split.

| geometry | shots | after rotation (a / c) | c / a | before rotation (a / c) | above the unrotated floor (a / c) | dimension (a / c) | dim c / a |
|---|---|---|---|---|---|---|---|
| 1.10 A | 1e5 | 35.9 / 35.6 | 0.99 | 37.8 / 37.6 | 2.3 / 2.1 | 41,942 / 5,769 | 0.14 |
| | 1e6 | 34.7 / 34.6 | 1.00 | 36.5 / 36.4 | 1.0 / 0.9 | 66,577 / 12,711 | 0.19 |
| | 1e7 | **27.2** / 34.5 | **1.27** | 36.2 / 36.2 | 0.7 / 0.7 | 119,467 / 26,323 | 0.22 |
| 1.50 A | 1e5 | 36.2 / 35.8 | 0.99 | 50.4 / 50.2 | 3.8 / 3.6 | 45,844 / 9,059 | 0.20 |
| | 1e6 | 34.9 / 34.8 | 1.00 | 48.7 / 48.7 | 2.1 / 2.1 | 81,524 / 19,076 | 0.23 |
| | 1e7 | 34.7 / 34.6 | 1.00 | 48.4 / 48.4 | 1.8 / 1.8 | 152,985 / 36,430 | 0.24 |
| 2.50 A | 1e5 | 38.2 / 36.7 | 0.96 | 46.6 / 45.6 | 7.7 / 6.7 | 45,068 / 21,731 | 0.48 |
| | 1e6 | 35.0 / 35.0 | 1.00 | 43.4 / 43.4 | 4.5 / 4.5 | 99,937 / 47,762 | 0.48 |
| | 1e7 | 33.7 / 33.7 | 1.00 | 42.0 / 42.0 | 3.1 / 3.2 | 172,535 / 88,057 | 0.51 |

- **Growth against no growth: the same energy, as at window 0-9.** Before the rotation the two arms agree within 0.2 mHa in every cell except 2.50 A at 1e5
  (growth 1.0 mHa lower). After it, c / a is 0.96 to 1.00 in eight of nine cells (geometric mean over geometries 0.98 at 1e5, 1.00 at 1e6).
- **The one exception is a rotation outlier, not a growth effect:** no growth at 1.10 A, 1e7, gains 9.0 mHa in the rotation (36.2 -> 27.2) where every other cell
  gains 1.5 to 2.6 (the growth arm in the same cell: 36.2 -> 34.5). The state is a singlet and above FCI; like every rotation in this study it stopped at the
  20-macro-iteration cap unconverged, so one optimizer run on the largest determinant set (119k) found a better frame. One replicate; not read as a difference between arms.
- **The diagonalized space is 2 to 7 times smaller with growth** (c / a 0.14 to 0.24 at 1.10 and 1.50 A, from {0}; 0.48 to 0.51 at 2.50 A, from {0, 2, 4}), at the same error.
  Round 1 explains it: without growth it spreads 1/3 of the budget uniformly over all 1,486 states (59,855 new determinants at 1.10 A, 1e7), with growth over the
  single sector-0 state (205). Growth is also much faster: the 1.10 and 1.50 A growth sampling took 3 to 5 minutes against about an hour without growth.
- **Still floor-dominated.** Unrotated, both arms sit 0.7 to 1.8 mHa above the window-2-13 floor at 1e7 at 1.10 and 1.50 A, 3.1 at 2.50 A (2.1 to 7.7 at 1e5). At 1.50 A
  the rotated errors are 0.4 to 2.0 mHa above the rotated floor (34.2, pilot frame, indicative). So, as at window 0-9, this testbed shows that growth costs nothing and
  shrinks the space, and cannot show an energy gain: the floor (35.5 / 46.6 / 38.9 mHa unrotated) is 10 to 100 times larger than any difference between the arms.
- **Window 2-13 against window 0-9 (Part 2, 1e7, after rotation):** 34.5 / 34.6 / 33.7 mHa here (growth) against 24.0 / 37.6 / 40.9 there. The lower unrotated floor
  (35.5 against 58.9 at 1.10 A) did not give a lower rotated error at 1.10 A; the rotation gains far more in window 0-9 (about 36 / 28 / 18 mHa at 1.10 / 1.50 / 2.50 A, from samples about 1 mHa above the unrotated floors of Part 1) than in 2-13 (1.6 to 1.8 mHa at 1e7, apart from the outlier).
  Different R (Part 2 pooled R = 3 and 9) and one replicate, so this is indicative only.
- Figures: `results/n2_14o/window2-13_growth/figures/ablations/ablation_growth_exact_pt_en_csf_vs_{shots,dimension}.png`.
- Still pending (declared, not run): the four-arm R = 9 design (round-1 share 1/9 against 0.3333, with and without growth).

## Part 6. Sector growth in window 0-13 with the CSF-span screen (declared 2026-10-08, before any run; results below when the runs finish)

Why: windows 0-9 and 2-13 sit on floors (24 to 65 mHa) that are 10 to 100 times larger than any difference between the arms (Parts 2 and 5), so neither could show
whether growth changes the energy. Window 0-13 allows open shells in every orbital (seniority set 0-2-4-6-8; all 10 electrons are in the window), and its
unscreened floor is 0.002 / 0.011 / 0.033 mHa at 1.10 / 1.50 / 2.50 A. It has 7,099 UCSF states per geometry, which is the shots-per-state problem of Part 3
(1e5 shots at R = 3 give 33,333 round-1 shots, 4.7 per state).

**The screen and why.** About 75 % of the 7,099 states (5,281 to 5,328 per geometry) have exactly zero FCI weight on every determinant of their open-shell
pattern, by point-group symmetry; the FCIDUMPs carry ORBSYM = 1, so the code cannot see the symmetry. `main.py --csf_span_weight_threshold eps`
(`csf_span_screen.py`, off by default; sqdlab knob `csf_span_weight_threshold`, part of the UCSF cache key) takes the ground state of H in the span of all
the CSFs `main.py` builds and keeps only the states with |c_mu|^2 > eps, before the round-1 schedule and the UCSFs (Q-SENSE's epsilon_1 screen over the full
CSF span; Q-SENSE's own singles-and-doubles screen leaves 6 to 42 mHa floors here). It drops the wrong-symmetry states (their weight is solver noise,
at most 1.4e-16) and the allowed ones below eps. **eps = 1e-12** (owner's choice: the smallest of the thresholds 1e-8 to 1e-12 tabulated in
`hamiltonians/N2_at_different_stretch_distances/14o/gs_seniority_14o.ipynb`, section "Ranking states by the CSF-span ground state", table `csf_span_screen.csv`):

| geometry | states kept of 7,099 | kept by seniority 0 / 2 / 4 / 6 / 8 | FCI weight outside the kept patterns | screened floor (mHa) | unscreened floor (mHa) |
|---|---|---|---|---|---|
| 1.10 A | 1,432 | 1 / 19 / 249 / 679 / 484 | 9.0e-6 | 0.045 | 0.002 |
| 1.50 A | 1,544 | 1 / 18 / 259 / 691 / 575 | 9.5e-6 | 0.047 | 0.011 |
| 2.50 A | 1,620 | 1 / 18 / 260 / 695 / 646 | 6.0e-5 | 0.229 | 0.033 |

The screened floor is the lowest eigenvalue of H on every determinant whose open-shell pattern is that of a kept state, unrotated, in mHa above FCI. It is
far below chemical accuracy (1.6 mHa) and below any arm difference seen so far, so in this window the floor no longer hides the arms.

Study `studies/old_adhoc_and_neg/n2_14o_window0-13_growth.toml` (declared 2026-10-07, amended 2026-10-08 with the screen before any sampling; runs in
`experiments/N2_14o_sweep_window0-13_growth/`, report in `results/n2_14o/window0-13_growth/`), as it will be run:

- N2 (10e,14o), HF frame, 1.10, 1.50 and 2.50 A; CSF window 0-13, pair window 0-13, seniority set 0-2-4-6-8; CSF-span screen at 1e-12; EN-CSF angles,
  psi_ref seniority 0, sidecar orbital energies, no MP2 supplement; exact PT without amplitude access; **R = 3**; 1e5, 1e6, 1e7 shots; **one replicate**,
  per-state seeding; completion on, split spins off, final analytical rotation (20 macro-iterations); a new UCSF cache, `cores = 6`.
- **Two arms**, paired under per-state seeding: (a) all sectors from round 1; (c) gradual sector growth from {0} at 1.10 and 1.50 A and {0, 2, 4} at 2.50 A,
  `sector_step = 4`, growing every round until every sector is active ({0} -> {0, 2, 4} -> {0, 2, 4, 6, 8}; from {0, 2, 4}: every sector from round 2).
  Both use the even split: 1/3 of the budget in round 1. At 1e5 the no-growth arm's round 1 gives 33,333 shots to 1,432 to 1,620 states (21 to 23 each).
- Caveat: per-state seeding indexes the random streams by the state's position, so these runs share no streams with the unscreened runs of Parts 2 and 5.

Reported (descriptive, one replicate, no test; script `experiments/window0-13_growth_analysis_2026-10-08/window0-13_growth_table.py` (deleted on 2026-12-16; last on `main` at `6cdac2bd0`), the Part 5 script
with this study's paths and floors): per arm, geometry and budget, the error against FCI before and after the final rotation; the ratio growth / no growth;
the diagonalized dimension of each arm and their ratio; how far each run sits above the screened floor (unrotated error minus the screened floor); the
warm-up cost (wall time and peak memory over the process tree) and the sampling and post-processing wall time per call; and whether the no-growth arm
funds every state (every call exits 0, and per round the number of funded states from the report's `round_metrics`). The question: does growth change
the energy once the window floor is gone? The study declares one ablation, `growth_exact_pt`.

**Amendment (owner, 2026-10-08, during the first warm-up, before any sampling call):** a third condition, non-adaptive uniform sampling over every state
(method `uniform`, the whole budget spread evenly over the 1,432 to 1,620 screened states, no rounds), added to the no-growth experiment as in the window 0-9
baseline (`studies/old_adhoc_and_neg/n2_14o_sector_growth.toml`); same seeds, cache, completion and final rotation as the arms. Reported with the arms: its errors before and
after the rotation, its dimension, and exact PT / uniform (no growth) per geometry and budget; the study declares a second ablation, `exact_pt_vs_uniform`.
Also the same day, wall time only: `max_concurrent` 3 and `cores` 9 in the no-growth experiment (its remaining warm-ups are run from the growth experiments,
`cores = 6`), 3 post-processing jobs per call in every experiment.

### Results (run 2026-10-08 01:10 to 11:27 EDT; report `results/n2_14o/window0-13_growth`, tables `experiments/window0-13_growth_analysis_2026-10-08/window0-13_growth_{table,funded_states,call_times}.csv`)

Descriptive, as declared (one replicate, no test). All 21 calls exited 0 (3 warm-ups, 9 sampling, 9 post-processing); the report's load issues are bookkeeping
only. The warm-ups kept 1,432 / 1,544 / 1,620 states (UCSF cache entries), as declared. Errors against FCI in mHa; (a) no growth, (c) growth, (u) uniform; exact PT
without amplitude access, R = 3, even split.

| geometry | shots | after rotation (a / c / u) | c / a | a / u | before rotation (a / c / u) | above the screened floor, unrotated (a / c) | dimension (a / c / u) | dim c / a |
|---|---|---|---|---|---|---|---|---|
| 1.10 A | 1e5 | 2.37 / 2.36 / 22.4 | 0.99 | 0.11 | 3.26 / 3.25 / 24.5 | 3.21 / 3.21 | 75,273 / 26,824 / 87,965 | 0.36 |
| | 1e6 | 1.13 / 1.07 / 10.9 | 0.94 | 0.10 | 1.56 / 1.53 / 14.1 | 1.52 / 1.48 | 113,993 / 59,554 / 139,310 | 0.52 |
| | 1e7 | **0.54 / 0.57** / 2.63 | 1.06 | 0.20 | 0.92 / 0.96 / 3.52 | 0.87 / 0.91 | 194,224 / 121,932 / 243,725 | 0.63 |
| 1.50 A | 1e5 | 4.81 / 4.27 / 39.9 | 0.89 | 0.12 | 7.85 / 7.37 / 41.3 | 7.81 / 7.32 | 96,228 / 35,585 / 112,965 | 0.37 |
| | 1e6 | 2.13 / 2.14 / 11.6 | 1.00 | 0.18 | 3.53 / 3.63 / 17.5 | 3.48 / 3.58 | 156,543 / 79,809 / 190,221 | 0.51 |
| | 1e7 | **1.09 / 1.41** / 3.51 | 1.29 | 0.31 | 1.77 / 2.38 / 4.98 | 1.73 / 2.33 | 255,798 / 152,405 / 291,742 | 0.60 |
| 2.50 A | 1e5 | 10.1 / 9.87 / 15.7* | 0.97 | 0.65* | 16.0 / 14.8 / 21.5* | 15.7 / 14.5 | 120,599 / 60,912 / 139,709 | 0.51 |
| | 1e6 | 6.53 / 6.53 / 8.87 | 1.00 | 0.74 | 9.65 / 9.65 / 14.1 | 9.42 / 9.42 | 187,879 / 134,558 / 222,005 | 0.72 |
| | 1e7 | 3.58 / 3.67 / 7.37 | 1.02 | 0.49 | 5.67 / 5.73 / 10.7 | 5.44 / 5.50 | 285,802 / 225,980 / 329,927 | 0.79 |

\* The uniform run at 2.50 A, 1e5, is a quintet (<S^2> = 6 before and after the rotation; no spin targeting, README item 4); every other run is a singlet
(|<S^2>| < 1e-13). Bold: below chemical accuracy (1.6 mHa).

- **The window floor is gone, and the error is now set by the budget.** At 1e7, after the rotation, exact PT reaches 0.54 / 1.09 / 3.58 mHa (no growth) and
  0.57 / 1.41 / 3.67 mHa (growth) at 1.10 / 1.50 / 2.50 A, against 34.5 / 34.6 / 33.7 mHa for growth in window 2-13 and 24.0 / 37.6 / 40.9 in window 0-9
  (Parts 2 and 5), 9 to 60 times lower. Both arms are below chemical accuracy at 1.10 A from 1e6 and at 1.50 A at 1e7; 2.50 A stays above it (3.6 mHa at 1e7).
  Unrotated, the runs sit 0.9 / 1.7-2.3 / 5.4-5.5 mHa above the screened floor (0.045 / 0.047 / 0.229 mHa) at 1e7, and the error falls with the budget in every
  cell, so the screen's own floor is not reached anywhere.
- **Growth against no growth: the same energy at 1e5 and 1e6, mixed at 1e7.** After the rotation c / a is 0.89 to 1.00 at 1e5 and 1e6 (geometric mean over
  geometries 0.95 at 1e5, 0.98 at 1e6) and 1.06 / 1.29 / 1.02 at 1e7 (geometric mean 1.12). The 1.50 A, 1e7 gap (1.41 against 1.09 mHa) is already there before
  the rotation (2.38 against 1.77), so it is not a rotation outlier like the window 2-13 cell; one replicate, so it is not read as a difference either. Growth
  diagonalizes 0.36 to 0.79 of the no-growth dimension (smallest ratio at 1e5 and from {0}); against the diagonalized dimension (figure `..._vs_dimension`),
  growth has the lower error at every geometry. This is the first 14o window in which the arms could differ by more than the floor.
- **Exact PT against uniform.** Exact PT is 5 to 10 times better at 1.10 and 1.50 A up to 1e6 (a / u 0.10 to 0.18) and 3 to 5 times better at 1e7 (0.20, 0.31); at
  2.50 A only 1.4 to 2 times (0.49 to 0.74; the 1e5 cell compares with a quintet). Geometric mean of a / u over geometries: 0.20 / 0.24 / 0.31 at 1e5 / 1e6 / 1e7.
  Uniform diagonalizes 1.15 to 1.25 times the no-growth dimension, so exact PT's gain is not a larger space.
- **The no-growth arm funds every state.** Round 1 spreads ceil(N/3) shots evenly over all 1,432 / 1,544 / 1,620 states: 23.3 / 21.6 / 20.6 shots per state at 1e5,
  about 2,000 at 1e7; no call hit "Fewer shots than UCSFs". The scorer then funds 574 to 1,488 states in round 2 and 878 to 1,547 in round 3 (fewer at the smaller
  budgets). With growth, round 1 funds the single sector-0 state at 1.10 and 1.50 A (all 33,334 to 3.3e6 round-1 shots on it) and the 279 states of {0, 2, 4} at
  2.50 A; rounds 2 and 3 fund 167 to 1,479 and 873 to 1,607 states. The scorer-flooding caveat of Part 4 applies to growth here as before.
- **The rotation** stopped at the 20-macro-iteration cap, unconverged, in all 27 runs, and lowered the energy by 0.4 to 5.9 mHa.
- **Cost.** Warm-ups (UCSF construction, `cores = 6`, one at a time): 110.5 / 128.6 / 157.9 min at 1.10 / 1.50 / 2.50 A (6,599 and 7,681 s in `ucsf_generation` at
  1.10 and 1.50 A; the CSF-span screen itself 27 to 30 s), peak 2.45 / 2.46 / 2.87 GB over the process tree; window 2-13 took 37-39 min at 1,486 states, so the
  seniority-8 states cost about 3 to 4 times as much. Most of a warm-up runs on one worker: the EN-CSF angle step (`per_csf_thetas._map_csfs`) cuts the CSF list
  into contiguous chunks and the last chunk (the high-seniority CSFs) runs alone. Sampling (three budgets in parallel per call): no growth 69 / 89 / 95 min, growth
  5.9 / 7.6 / 45.7 min, uniform 1.7 / 1.9 / 4.6 min; post-processing 6 to 27 min per call. Peak memory per sweep 3.8 to 6.7 GB. Wall clock 10 h 17 min, of which
  1 h 37 min idle (07:48 to 09:25, between the last warm-up and the 2.50 A sampling, a monitoring gap).
- **Reporting fixes made during the run (committed: `cfc93f0a`, `abfb8502`).** `sqdlab.report` failed on the first attempt: `sqdlab/legacy/windows.py`, which rebuilds a run's UCSF key to date
  its angles, did not pass `csf_span_weight_threshold`, so no screened entry was found and the all-NaT result then hit a pandas 3 dtype error. The threshold is now part
  of that lookup (test `test_report_angle_window_lookup_finds_screened_cache_entries`). The study's second ablation needed `exploration_first_round` (and the other
  round-1 knobs) in `defined_by`. Open, not fixed: the run records' `num CSFs` is parsed from main.py's output before the screen and reads 7,099 (nothing in sqdlab
  reads it); the all-NaT assignment in `_angle_windows`, which failed for a study whose angle cache entries are all missing, is fixed in `abfb8502`
  (those rows are flagged `angles_cache_entry_not_found`).
- Figures: `results/n2_14o/window0-13_growth/figures/ablations/ablation_{growth_exact_pt,exact_pt_vs_uniform}_en_csf_vs_{shots,dimension}.png` (the uniform curve is
  drawn twice in the `exact_pt_vs_uniform` figures: once as the reference level, once as the report's uniform reference).

### Benchmark (added 2026-10-08 after the runs, owner; report `results/n2_14o/window0-13_growth`, figures `figures/benchmark/error_vs_{shots,dimension}_{headline,variants}_en_csf.png`)

HCI (HF frame, HF seed, epsilon 1e-2 to 1e-4) is computed by the report. UCJ-SQD is not rerun: it works in the full 14-orbital space on the same FCIDUMPs, so the
runs of the window 0-9 study (5 replicates, reps 1-3, 1e4-1e7 shots, split spins off and on) are read as `dir` entries; the curve is reps 3, split spins on, before
any rotation (as in the window 0-9 study). CCSD converged at 1.10 A, converged on an unstable RHF reference at 1.50 A, not converged on an unstable reference at
2.50 A. The headline is sector growth with the even split, as in the window 0-9 study. Errors in mHa (QSENSE after the rotation, UCJ-SQD geometric mean of 5 replicates):

| geometry | shots | growth headline (dim) | UCJ-SQD (dim) | UCJ / headline |
|---|---|---|---|---|
| 1.10 A | 1e5 / 1e6 / 1e7 | 2.36 / 1.07 / 0.57 (27k / 60k / 122k) | 24.6 / 21.0 / 19.6 (6k / 19k / 61k) | 10 / 20 / 34 |
| 1.50 A | 1e5 / 1e6 / 1e7 | 4.27 / 2.14 / 1.41 (36k / 80k / 152k) | 38.4 / 32.4 / 27.3 (11k / 28k / 66k) | 9.0 / 15 / 19 |
| 2.50 A | 1e5 / 1e6 / 1e7 | 9.87 / 6.53 / 3.67 (61k / 135k / 226k) | 47.8 / 28.4 / 16.3 (11k / 42k / 121k) | 4.8 / 4.4 / 4.5 |

- **Against UCJ-SQD:** at the same shot budget the headline is 4.4 to 34 times lower (in window 0-9 it was level with UCJ or worse: 24.0 / 37.6 / 40.9 against
  UCJ split-on 19.6 / 27.3 / 16.3 mHa at 1e7). UCJ-SQD diagonalizes 1.9 to 5.5 times fewer determinants at the same budget, so this is not a dimension-matched comparison.
- **Against HCI at the same dimension:** HCI at epsilon 1e-4 is 0.18 / 0.40 / 0.42 mHa with 32k / 51k / 95k determinants, where the growth headline (interpolated)
  is 2.0 / 3.1 / 7.8 mHa: HCI is 8 to 19 times better at equal dimension (`csv/hci_matched_dimension.csv` at the time; since 2026-10-26 the headline curves' table `tables/<prefix>_hci_matched_dimension.tex`, every curve from `sqdlab.dimension_comparison.compare`). No QSENSE run reaches HCI's error-per-determinant.
- The UCJ-SQD rows have no recorded spin (as in the window 0-9 report). The UCJ directories and the three `<stem>_run.log` CCSD logs (git-ignored) are in the
  main folder (the study's worktree, since removed, reached them through symlinks).

**Sector check of the screen (added 2026-10-08 after the runs, owner).** The span solve starts from the lowest-energy CSF and stays in its symmetry sector;
at 2.50 A that CSF is open-shell (seniority 2), so nothing guaranteed the sector held the span's ground state. Checked after the fact: random-start solves
(3 seeds, 3 lowest states) reach the same energy within 1e-14 Ha at all three geometries (next span state 0.36 / 0.15 / 0.05 Ha higher), and the kept states
include the closed-shell CSF (totally symmetric sector). `csf_span_screen.span_ground_state_in_start_sector` now repeats that check on every screen (one more
solve from a fixed random start; refuses the screen if it finds an energy more than 1e-6 Ha lower) and needs no reference energy; with it the screen keeps the
same 1,432 / 1,544 / 1,620 states in 26-28 s per geometry. It checks the span's ground state, not the exact one; orbital symmetry labels in the FCIDUMPs
(ORBSYM is 1 for every orbital) would make the symmetry filter exact. Tests: `test_a_start_outside_the_ground_sector_is_refused`,
`test_a_start_in_the_ground_sector_passes_with_zero_weight_elsewhere`.
