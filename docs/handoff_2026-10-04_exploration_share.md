# Handoff: how much of the budget should be uniform? (exploration-share study, written 2026-10-04)

## Prompt for the new session (paste this)

> Read `docs/handoff_2026-10-04_exploration_share.md`. Set up the two experiments of section C in `studies/n2_important_reruns.toml` and
> `studies/fe2s2_important_reruns.toml` (EN-CSF angles only), declare the analysis of section D before any data exist, print the dry-run call
> counts and a time estimate, and wait for my go before launching. Never delete anything. Do not commit raw data. Leave the uncommitted files
> of other sessions alone.

## A. The question

The owner asked: is there a way to find the optimal proportion of uniform sampling against adaptive sampling, and is there evidence for it?
Short answer at handoff: no closed form, and the existing data cannot separate the uniform share from the number of rounds. This study
measures it.

## B. What is already known (2026-10-03/04, `docs/handoff_2026-10-03_rounds_check_and_next_sweeps.md`, section "Outcome")

How the budget is split (`utils_sample_reallocation_optimized.adaptive_sample`): `exploration` (e) is spread evenly over every round and
given uniformly to all states; `adaptation` (a) is the scorer-driven pool; `1 - e - a` trusts the prior. With the uniform prior used here
the driver keeps only configurations with `e + a = 1` (`experiments/parameter_sweep_naive_grid_search.py`, the "Dropped ... redundant/invalid
adaptive config(s)" filter), and `adaptive_sample` raises if `e + a > 1`. Round 1 has no score yet, so its adaptive share is uniform too.
The uniform fraction of the whole budget is therefore

    u(e, R) = e + (1 - e) / R.

Every run so far has e = 0, so u = 1/R: 33 % at R = 3, 11 % at R = 9, 8 % at R = 12. "More rounds" has so far meant "less uniform
coverage", and the two cannot be told apart in the current data.

Evidence (EN-CSF angles, final rotation; fold = error ratio, Wilcoxon p; `results/*/important_reruns/csv/ablation_tests.csv`):

| | N2 (15 pairs) | Fe2S2 (10 pairs) |
|---|---|---|
| exact PT, R = 9 / 12 against 3 | 1.09 / 1.09 (ns) | 0.86 / 0.85 (p 0.002) |
| MLE, R = 9 / 12 against 3 | 1.48 / 1.62 (p 0.0002) | 1.35 / 1.29 (p 0.002 / 0.004) |
| Good-Turing, R = 9 / 12 against 3 | 1.25 (p 0.06) / 1.42 (p 0.003) | 0.99 / 1.05 (ns) |
| MLE, W = 3 against 1 | 0.87 (p 0.0002) | 1.15 (p 0.014) |
| Good-Turing, W = 3 against 1 | 1.00 (ns) | 1.18 (p 0.002) |

- The other endpoint, u = 1 (uniform sampling, `method = "uniform"`): Fe2S2 uniform beats both bandit scorers at every R (bandit error over
  uniform 1.2 to 2.3); only exact PT beats it (about 0.5). N2 is the opposite (uniform added 2026-10-04, EN-CSF main
  experiment, 5 replicates): every adaptive scorer beats uniform at every R, by far at 1.10 A (adaptive over uniform 0.09 to 0.28) and
  least at 2.50 A (0.54 to 0.97), and the margin shrinks as R grows. So the best uniform share also depends on the system.
- Mechanisms found by the rounds check: after round 1 only 60 to 110 of N2's 466 states are funded; R = 9 sits on or below the R = 3
  error-against-dimension curve (the loss is a smaller subspace, not a worse one); the MLE bandit has an absorbing zero (W = 1, beta = 0, no
  exploration: a state whose round finds nothing new scores 0 and is never funded again). e > 0 funds every state every round, so it also
  removes the absorbing zero: for MLE, exploration acts on two things at once.
- Reading so far: the best uniform share depends on the scorer and the system: low for exact PT and for N2 near equilibrium, high for
  the bandits on Fe2S2 (perhaps close to 1).

Theory, for the write-up: explore-then-commit bandit results say the exploration fraction should shrink as the budget grows, which fits
the R effects being largest at 1e4 shots. Here the arms rot (a state's unseen tail is depleted), so no off-the-shelf formula applies. A
principled method, for after this study and only with the owner's go: estimate each round's energy gain per shot separately for the uniform
pool and the adaptive pool (both are observable from the round history) and move budget toward the better one (a two-pool bandit).

## C. Experiments (EN-CSF angles only; the owner does not need MP2)

1. Exploration grid at fixed R = 9: e in {0.1, 0.25, 0.5, 0.75}, a = 1 - e. e = 0 (the existing R = 9 runs) and e = 1 (the uniform
   runs) are the endpoints and are not rerun. Scorers: exact PT without amplitude access (`method = "en"`, `amp_access = [false]`) and MLE
   deflated PT. Good-Turing is optional (cheap: about 10 % of the cost). Systems: N2 1.10 and 2.50 A (5 replicates), Fe2S2 (10 replicates).
   Budgets 1e4, 1e5, 1e6 (1e7 only if the owner wants it: it is the most expensive budget). Window 1, completion off, every other knob as
   the main experiments, the same seeds, so every run pairs with its e = 0 run.
2. Rounds at a fixed uniform share u = 1/3: e = 0 at R = 3 (existing), e = 0.25 at R = 9 (shared with experiment 1), e = 3/11 = 0.2727 at
   R = 12 (new). This is the clean answer to "do more rounds help?" with coverage held fixed.

Cost estimate (2026-10-04, from the medians of the existing runs at R = 9 and 12, sampling plus processing): experiment 1 about 19 CPU-h
for N2 and 107 for Fe2S2; experiment 2 (R = 12 arm) about 6 and 35. Total about 170 CPU-h, about 17 h on one chain, about 9 h on two (the
last sweeps ran at about 10x per chain, two chains in parallel). Fe2S2 processes two rotations ("none" and the final one); the rotation
ablation does not need "none" here, so `pp_rot = ["analytical_max20"]` in the new Fe2S2 blocks saves a little.

Mechanics to verify, not to assume:
- `[study] name_knobs` names an experiment by senset, angles, window, completion, enrich, split spins and rotation only; exploration and
  adaptation are not in it. A new block that differs from an existing one only in e would get the same name, and `load_study` refuses that.
  Give every new block a `suffix` (for example `suffix = "expl0.25_R9"`); do NOT add exploration to `name_knobs` (that renames every
  existing directory).
- Do not give `exploration` and `adaptation` as lists in one block: the driver crosses them, and the pairs with e + a > 1 crash at run time.
  One (e, a) pair per block.
- `rounds` stays a list knob; for experiment 1 use `rounds = [9]`, for the experiment-2 arm `rounds = [12]`.
- Dry-run first; the query must match exactly one experiment (use the full name).
- Swap: check `sysctl vm.swapusage` before launching; at most two sweeps at once; interrupting is safe, the same command resumes.

## D. Analysis to declare before the data (no picking afterwards)

- Per scorer, an `[[ablation]]` with factor `exploration`, reference 0, levels [0, 0.1, 0.25, 0.5, 0.75], filtered to R = 9, W = 1, completion
  off, EN-CSF, final rotation (blocks: system). Paired by seed against the existing e = 0 runs.
- The optimum: per scorer and budget, the e with the lowest geometric-mean error, with a bootstrap over replicates for its uncertainty;
  state it as "within the grid", never extrapolated. Include e = 1 (uniform) as the endpoint in the figure.
- Rounds at fixed u: per scorer, an `[[ablation]]` on `rounds` (reference 3, levels [3, 9, 12]) filtered to the u = 1/3 runs. Note that
  the R = 3 level is the existing e = 0 data.
- The `exploration` and `adaptation` columns must be in the run table (`registry.KNOBS` has both); check that the new runs carry them.

## State at handoff

Commits `c3c69f67` (sweeps), `2cfd409b` (report names, uniform curves, R and W tests), `48ddf5e8` (short directory names). The N2 uniform
sweep ran 2026-10-04 10:01 to 10:09 (`logs/sweeps_2026-10-04_n2_uniform.log`), all 30 calls exit 0; reports regenerated. Uncommitted files that are not
yours: the modified `docs/investigations/` files, `docs/investigations/2026-10-02_ucj_support_and_preparation_report.md`,
`docs/PT_angle_investigation*`, `experiments/ucj_support_investigation_2026-10-02/`, `hamiltonians/.../14o/gs_seniority_14o.ipynb` and
`utils_gs_sector_seclection_cheating.py`. A separate session owns the N2 (10e,14o) pilot (`studies/n2_14o_pilot.toml`).
