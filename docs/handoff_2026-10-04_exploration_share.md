# Handoff: (1) the main-text default configuration, (2) the uniform share of the budget (written 2026-10-04)

## Prompt for the new session (paste this)

> Read `docs/handoff_2026-10-04_exploration_share.md`. Do part 1 first: it is analysis of existing data only. Write the decision rule of
> section 1.C into a document before computing the full comparison, then run it, report the recommended default configuration (rounds,
> bandit window, CSF completion between rounds) and the replacements it implies for my manuscript's main-text tables and figures and its
> appendices (section 1.D), and wait for my decision before changing the headline. Then part 2: set up the
> exploration-share experiments at the default I chose, declare their analysis, print the dry-run call counts and a time estimate, and
> wait for my go before launching. Never delete anything. Do not commit raw data. Leave the uncommitted files of other sessions alone.

Both parts use EN-CSF angles only (the owner does not use the MP2 analyses). Both studies: `studies/n2_important_reruns.toml` (N2 1.10,
1.50, 2.50 A, HF frame, Omega 0-2-4-6, n = 5) and `studies/fe2s2_important_reruns.toml` (Fe2S2, CASSCF frame, full set and restricted sets,
n = 10 for EN-CSF). Reports: `python -m sqdlab.report studies/<s>_important_reruns.toml` (and `--energy before`); "rerun = reports only".

---

## Part 1: which R, W and completion setting goes in the main text?

### 1.A The question

The manuscript needs one default configuration of the knobs that are not the subject of a figure: the number of adaptive rounds R, the
bandit sliding window W, and CSF completion between rounds (on/off). The final analytical rotation stays the default. Two criteria, which
may disagree: (a) the configuration that is best overall, across systems and scorers; (b) the configuration that best shows the
differences between scorers and between systems. The current headline (W = 1, completion off, all R) was declared before the data; any
change is a decision of the owner, recorded as such. The default then decides what goes into the manuscript: if W = 3, or 3, 9 or 12
rounds, or completion on, is significantly better by the rule below, the main-text tables and figures should use it, and the other levels
move to the appendices as sensitivity results.

### 1.B The data (no new runs needed)

For EN-CSF angles on the full seniority sets the factorial is complete in both studies (checked 2026-10-04): MLE and Good-Turing deflated
PT have R in {3, 9, 12} x W in {1, 3} x completion {off, on} (12 cells each); exact PT without amplitude access has R x completion (6
cells; it has no window); every cell has all four budgets (1e4 to 1e7), all systems and the full replicate count. Uniform sampling (no R, W
or completion) is the reference. All runs share seeds per (system, replicate) and per-state seeding, so any two configurations pair by
seed. The Fe2S2 restricted sets have R x W with completion off only (a secondary check).

What is already known (`csv/ablation_tests.csv` of both reports; fold = error ratio, paired Wilcoxon p):

| | N2 (15 pairs) | Fe2S2 (10 pairs) |
|---|---|---|
| exact PT, R = 9 / 12 against 3 | 1.09 / 1.09 (ns) | 0.86 / 0.85 (p 0.002) |
| MLE, R = 9 / 12 against 3 | 1.48 / 1.62 (p 0.0002) | 1.35 / 1.29 (p 0.002 / 0.004) |
| Good-Turing, R = 9 / 12 against 3 | 1.25 (p 0.06) / 1.42 (p 0.003) | 0.99 / 1.05 (ns) |
| MLE, W = 3 against 1 | 0.87 (p 0.0002) | 1.15 (p 0.014) |
| Good-Turing, W = 3 against 1 | 1.00 (ns) | 1.18 (p 0.002) |
| completion on against off, R = 9, W = 1 (all scorers) | 1.07 (p 0.67) | 0.84 (8 of 10, p 0.0098) |
| completion, R = 9, W = 3 (bandits) | 1.10 (p 0.14) | 0.79 (p 0.006) |

So the effects point in different directions by scorer and by system; no single knob setting is best everywhere. These results have
been seen; say so in the write-up, and declare the rule before computing the full table (only the R x W x completion interactions are
new).

### 1.C Decision rule (write it down first, then compute)

Unit of comparison: a configuration c = (R, W, completion); W is ignored for exact PT. For every cell (system, scorer, budget) compute the
geometric-mean error over replicates, err(c).

1. Best overall, by regret: regret(c) = err(c) / min over configurations of err in that cell. Rank configurations by the geometric mean of
   the regret over all cells (systems x scorers x budgets), and report the worst-case regret too. Recommend the configuration with the
   lowest geometric-mean regret; if two are within the replicate uncertainty (bootstrap over replicates, paired by seed), prefer the
   cheaper one (smaller R; the runtime of exact PT grows about linearly with R, `csv/runtime_summary.csv`). Give the result per study as
   well as pooled: if N2 and Fe2S2 disagree, say so rather than average it away.
2. Showing the differences: for each configuration, (a) the separation of the scorers: the paired fold between each pair of scorers
   (same seeds) and how many pairs differ at p < 0.05 (Wilcoxon over replicates, BH over the pairs); (b) the gap to uniform sampling and
   to UCJ-SQD; (c) the stability of the scorer ranking across systems and budgets (Kendall's tau). A configuration that is best by 1
   but makes the scorers indistinguishable is not a good main-text default; report both and let the owner choose.
3. Adopting a level other than the current headline (W = 1, completion off; R: the headline shows all three): adopt it as the main-text
   default only if (i) it has the lower geometric-mean regret in step 1, (ii) its paired test against the current level (the
   `rounds_<scorer>`, `window_<scorer>` and `csf_completion_between_rounds*` ablations, or the same test on the new interactions) is
   significant after the BH correction (q < 0.05) pooled over the headline scorers, and (iii) it is not significantly worse for any headline
   scorer in either system. Otherwise keep the current level and report the other as a sensitivity result. For R, which the headline shows
   in full, the same rule picks the single R of the main-text tables (the figures may keep all three).
4. Secondary checks: the Fe2S2 restricted sets (R x W only); the before-rotation energies (`--energy before`); the spin trap at N2
   2.50 A, 1e4 to 1e5 shots (wrong-spin runs, `figures/diagnostics/spin_*`), which depends on R through the diagonalized dimension.

### 1.D Output, including the manuscript replacements

A short document (`docs/investigations/`) with the rule, the regret table, the separation table, the recommendation and its runner-up, and
a manuscript section that turns the recommendation into replacements, starting from `docs/manuscript_outdated_items.md` (which maps every
draft label to a report file at the current headline):

- Main text (`docs/current_rough_draft.tex`, Results L1529-1976): for each item at L1594, L1601, L1629, L1657, L1691, L1725, L1754, L1817 and
  L1903 (the Fe2S2 round-scaling table), the report file at the recommended default and the caption it needs (R, W, completion, n). The H2O
  table (L1850) has no re-run data. If R moves to a single value, the round-scaling table becomes an appendix item.
- Appendices (from L2061): the levels not chosen become the sensitivity results: rounds (`tab:round-scaling`, `tab:fe2s2-round-scaling`,
  `fig:rounds-effect-combined` -> the `ablation_rounds_*` files and the forest), window (`tab:ols-window-all`, "Multi-Armed Bandit
  Optimizations" -> the `ablation_window_*` files), completion (new appendix item -> the `ablation_csf_completion_between_rounds*` files),
  plus the Extended-results items (N2 benchmark tables and figures, the duplicated Fe2S2 section, `tab:fe2s2-sen810`) at the default.
- If the default changes from the current headline, say which figures must be regenerated (the benchmark files follow the
  `[benchmark.qsense]` declaration) and give the exact TOML change (headline experiment and filters) for the owner to approve.

Do not change the headline declaration without the owner's decision; when it changes, the benchmark figures and tables are regenerated
under the same names (the W token in each name follows the data), and `docs/manuscript_outdated_items.md` is updated with the chosen R, W
and completion for the captions.

---

## Part 2: how much of the budget should be uniform? (exploration share)

### 2.A The question

Is there a way to find the optimal proportion of uniform against adaptive sampling, and is there evidence for it? At handoff: no closed
form, and the existing data cannot separate the uniform share from the number of rounds. This part measures it.

### 2.B What is already known

How the budget is split (`utils_sample_reallocation_optimized.adaptive_sample`): `exploration` (e) is spread evenly over every round and
given uniformly to all states; `adaptation` (a) is the scorer-driven pool; `1 - e - a` trusts the prior. With the uniform prior used here
the driver keeps only configurations with `e + a = 1` (`experiments/parameter_sweep_naive_grid_search.py`, the "Dropped ... redundant/invalid
adaptive config(s)" filter), and `adaptive_sample` raises if `e + a > 1`. Round 1 has no score yet, so its adaptive share is uniform too.
The uniform fraction of the whole budget is therefore

    u(e, R) = e + (1 - e) / R.

Every run so far has e = 0, so u = 1/R: 33 % at R = 3, 11 % at R = 9, 8 % at R = 12. "More rounds" has so far meant "less uniform
coverage", and the two cannot be told apart in the current data (the R rows of the table in 1.B).

- The other endpoint, u = 1 (uniform sampling, `method = "uniform"`): Fe2S2 uniform beats both bandit scorers at every R (bandit error over
  uniform 1.2 to 2.3); only exact PT beats it (about 0.5). N2 is the opposite (uniform added 2026-10-04, EN-CSF main experiment, 5
  replicates): every adaptive scorer beats uniform at every R, by far at 1.10 A (adaptive over uniform 0.09 to 0.28) and least at 2.50 A
  (0.54 to 0.97), and the margin shrinks as R grows. So the best uniform share also depends on the system.
- Mechanisms found by the rounds check (`docs/handoff_2026-10-03_rounds_check_and_next_sweeps.md`, "Outcome"): after round 1 only 60 to
  110 of N2's 466 states are funded; R = 9 sits on or below the R = 3 error-against-dimension curve (the loss is a smaller subspace, not a
  worse one); the MLE bandit has an absorbing zero (W = 1, beta = 0, no exploration: a state whose round finds nothing new scores 0 and is
  never funded again). e > 0 funds every state every round, so it also removes the absorbing zero: for MLE, exploration acts on two things
  at once.
- Reading so far: the best uniform share depends on the scorer and the system: low for exact PT and for N2 near equilibrium, high for the
  bandits on Fe2S2 (perhaps close to 1).

Theory, for the write-up: explore-then-commit bandit results say the exploration fraction should shrink as the budget grows, which fits
the R effects being largest at 1e4 shots. Here the arms rot (a state's unseen tail is depleted), so no off-the-shelf formula applies. A
principled method, for after this study and only with the owner's go: estimate each round's energy gain per shot separately for the uniform
pool and the adaptive pool (both are observable from the round history) and move budget toward the better one (a two-pool bandit).

### 2.C Experiments (at the default chosen in part 1)

The grid below is written for R = 9, W = 1, completion off (the current headline). If part 1 picks another default, run the grid at that
R, W and completion instead and recompute the e values of experiment 2.

1. Exploration grid at the default R: e in {0.1, 0.25, 0.5, 0.75}, a = 1 - e. e = 0 (existing runs) and e = 1 (uniform runs) are the
   endpoints and are not rerun. Scorers: exact PT without amplitude access (`method = "en"`, `amp_access = [false]`) and MLE deflated PT;
   Good-Turing optional (about 10 % of the cost). Systems: N2 1.10 and 2.50 A, Fe2S2. Replicates: Fe2S2 10; N2 5 (2 geometries x 5 = 10
   clusters, the minimum for the clustered OLS; the owner asked whether N2 should have 10 here: undecided, ask). Budgets 1e4, 1e5, 1e6 (1e7
   only if the owner wants it: the most expensive budget). Every other knob as the main experiments and the same seeds, so every run pairs
   with its e = 0 run.
2. Rounds at a fixed uniform share u = 1/3: e = (1/3 - 1/R) / (1 - 1/R), i.e. e = 0 at R = 3 (existing), 0.25 at R = 9 (shared with
   experiment 1), 3/11 = 0.2727 at R = 12 (new). The clean answer to "do more rounds help?" with coverage held fixed.

Cost estimate (2026-10-04, medians of the existing runs at R = 9 and 12, sampling plus processing): experiment 1 about 19 CPU-h for N2 and
107 for Fe2S2; experiment 2 (R = 12 arm) about 6 and 35. Total about 170 CPU-h: about 17 h on one chain, about 9 h on two (the last sweeps
ran at about 10x per chain, two chains in parallel). Fe2S2 processes two rotations ("none" and the final one); `pp_rot =
["analytical_max20"]` in the new Fe2S2 blocks saves a little. N2 at 10 replicates would add about 19 CPU-h.

Mechanics (checked 2026-10-04 unless stated):
- `[study] name_knobs` names an experiment by senset, angles, window, completion, enrich, split spins and rotation only; exploration and
  adaptation are not in it. A block that differs from an existing one only in e gets the same name and `load_study` refuses it (verified).
  Give every new block a `suffix`, e.g. `suffix = "expl0.25_R9"` (verified: it loads and names the directory `..._expl0.25_R9`). Do NOT add
  exploration to `name_knobs`: that renames every existing directory.
- Do not give `exploration` and `adaptation` as lists in one block: the driver crosses them, and the pairs with e + a > 1 crash at run
  time. One (e, a) pair per block.
- `rounds` is a list knob; use `rounds = [9]` for experiment 1 and `rounds = [12]` for the experiment-2 arm (or the default R of part 1).
- Dry-run first; the query must match exactly one experiment (use the full name).
- Swap: check `sysctl vm.swapusage` before launching; at most two sweeps at once; interrupting is safe, the same command resumes. The
  chain logs are block-buffered (Python stdout to a file): read progress from each experiment's `sweep_manifest.jsonl`.

### 2.D Analysis to declare before the data (no picking afterwards)

- Per scorer, an `[[ablation]]` with factor `exploration`, reference 0, levels [0, 0.1, 0.25, 0.5, 0.75], filtered to the default R, W and
  completion, EN-CSF, final rotation (blocks: system). Paired by seed against the existing e = 0 runs. Filter by knobs, not by experiment
  names.
- The optimum: per scorer, system and budget, the e with the lowest geometric-mean error, with a bootstrap over replicates for its
  uncertainty; "within the grid", never extrapolated. Show e = 1 (uniform) as the endpoint in the figure.
- Rounds at fixed u: per scorer, an `[[ablation]]` on `rounds` (reference 3, levels [3, 9, 12]) filtered to the u = 1/3 runs (the R = 3
  level is the existing e = 0 data).
- Check that the new runs carry the `exploration` and `adaptation` columns in the run table (`registry.KNOBS` has both).

---

## State at handoff

Commits: `c3c69f67` (R = 12, W = 3, uniform and Fe2S2 n = 10 sweeps), `2cfd409b` (report names carry angle source and window, uniform
reference curves, R and W ablations), `48ddf5e8` (short directory names, `[study] name_knobs`; old to new in each sweep root's
`RENAMED_2026-10-04.json`), `59f5b827` and later (N2 uniform, this handoff). N2 uniform ran 2026-10-04 10:01 to 10:09
(`logs/sweeps_2026-10-04_n2_uniform.log`), all 30 calls exit 0; reports regenerated. The manuscript replacement list is
`docs/manuscript_outdated_items.md`. N2 MP2 orbital energies: the sidecar and the "broken" (closed-shell HF reconstruction) pipelines give
the same one- and two-electron integrals exactly and orbital energies within 1.2e-7 Ha; end to end (3 geometries x MP2 and EN-CSF
angles x uniform and exact PT R = 3, 1e5 shots, the same seed) the energies and dimensions are identical to the last printed digit. Fe2S2 MP2 runs all land on one S = 5 energy (15.78 mHa); not investigated.

Uncommitted files that are not yours: the modified `docs/investigations/` files,
`docs/investigations/2026-10-02_ucj_support_and_preparation_report.md`, `docs/PT_angle_investigation*`,
`experiments/ucj_support_investigation_2026-10-02/`, `hamiltonians/.../14o/gs_seniority_14o.ipynb` and
`utils_gs_sector_seclection_cheating.py`. A separate session owns the N2 (10e,14o) pilot (`studies/n2_14o_pilot.toml`).
