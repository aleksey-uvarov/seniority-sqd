# Handoff: check the rounds result, trim tables, HCI legend, then Fe2S2 replicates 6 to 10 + window 3 + R = 12 (written 2026-10-03)

## Prompt for the new session (paste this)

> Read `docs/solved/handoff_2026-10-03_rounds_check_and_next_sweeps.md`. Do the work in the order it gives: (A) first investigate whether "more adaptive rounds worsen the error" is a bug, with the checks it lists, and report before
> launching anything; (B) remove the three useless tables; (C) give the HCI curves a legend that says what the epsilons are; (D) only after A is settled and I have confirmed the scope questions in section D, set up the
> new sweeps (Fe2S2 replicates 6 to 10, a window-3 variant, R = 12), print the dry-run call counts and a time estimate, and wait for my go before launching. Never delete anything. Do not commit raw data. Leave the
> uncommitted files of other sessions alone.

## State at handoff

Branch `main`, commit `9f648e45` (the 2026-10-02 commits `92b0903b` and `6baa4e8b` are the five-replicate / CSF-completion work). The five-replicate and CSF-completion sweeps are finished and reported
(`docs/solved/handoff_2026-10-01_five_replicates_and_csf_completion.md`, section "Outcome"): every QSENSE curve has n = 5, UCJ n = 5, and the EN-CSF completion experiments (N2, Fe2S2; R = 3 and 9, with and
without amplitude access) have data. A separate session is running the N2 (10e,14o) pilot (`studies/n2_14o_pilot.toml`, `docs/unsolved/handoff_2026-10-02_n2_14o_pilot.md`); do not touch it. Uncommitted files that are not yours: the two modified
`docs/investigations/` files, `docs/unsolved/2026-10-02_ucj_support_and_preparation_report.md`, `docs/solved/PT_angle_investigation*`, `experiments/ucj_support_investigation_2026-10-02/`,
`hamiltonians/.../14o/gs_seniority_14o.ipynb` and `utils_gs_sector_seclection_cheating.py`.

Use `.venv/bin` first on `PATH`. Reports: `python -m sqdlab.report studies/<s>_important_reruns.toml` and the same with `--energy before` (about 30 s each; "rerun = reports only" is the standing rule, and a report rerun is not a sweep).

## A. "More rounds worsen performance": is it a bug? (do this first)

The owner does not believe the result and suspects a bug. What the data say (`results/<s>/important_reruns/csv/headline_curves.csv`, EN-CSF angles, geometric-mean error, ratio R = 9 over R = 3; below 1 means more rounds help):

- N2, the two bandit scorers (MLE `en_bandit_loo`, Good-Turing `en_bandit_loo_goodturing`): R = 9 is worse in almost every cell, up to 2.4x at 10^4 shots and 2.50 A (MLE 1.35 to 1.83x at 1.10 A over all four budgets); the gap closes toward 10^7 shots for Good-Turing.
- N2, exact PT without amplitude access (`en_noamp`): about equal, except at 2.50 A: 2.4x worse at 10^4 shots and 1.5x at 10^5.
- Fe2S2: mixed (0.71 to 1.93), the MLE scorer is worse at 10^7 shots (1.93x), exact PT is slightly better (0.79 to 0.92).
- Clue: the mean diagonalized dimension at equal shots is 10 to 20 percent SMALLER at R = 9 than at R = 3 for all three scorers, including exact PT (N2: 0.80 to 0.92 of the R = 3 value). So more rounds concentrate the same shots on fewer distinct determinants. Whether
  that is the intended effect or an artifact is the question. First look at the error-against-dimension figures (`figures/benchmark/error_vs_dimension_*`): if R = 9 sits on the same error-against-dimension curve as R = 3, the loss is "smaller subspace", not a wrong energy.

Candidate explanations to test, cheapest first (none is established):
1. Accounting: confirm that for every R the shots over all rounds add up to the budget (integer division of shots by R, remainder, round 0 handling), and that `round_metrics.csv` / `round_run_links.csv` show the expected shots per round. Check `exploration = 0.0`: with no uniform scouting only round 0 is uniform, which is 1/3 of the budget at R = 3 but 1/9 at R = 9.
2. Statistical: with `window = 1` (`--en-bandit-window`) the UCB average uses only the last round, and each round at R = 9 has a third of the shots, so the allocation signal is noisier. This also motivates the requested window-3 variant. The `--en_bandit_window` help in `main.py` says it is used for `en_bandit_loo` and `en_bandit_block`: check that `en_bandit_loo_goodturing` really honours it.
3. Seeds: per-state seeding and `seed_salt`. Check that round r does not reuse the RNG stream of round r-1 (duplicate samples would shrink the dimension exactly as seen) and that R = 3 and R = 9 share the seeds as intended.
4. Baselines: run one tiny N2 case (1.10 A, 10^5 shots, 5 replicates) with uniform (non-adaptive) sampling and R = 1, 3, 9 and look at error and dimension. If uniform sampling is flat in R and only the adaptive scorers degrade, the effect is in the scorer, not in the plumbing. R = 1 never fires the UCB (the code warns), so use R = 2 as the smallest.
5. The 2.50 A, 10^4 to 10^5 shot corner is where the scorer-free exact PT also degrades: check whether wrong-spin or discarded rows (see `project_pt_angle_report_review`: discarded EN-CSF rows set the ceiling) change with R.
Report what you find before any sweep is launched: if there is a bug, the new R = 12 runs would be wasted. Do not change sampling code without the owner's go; propose the fix.

## B. Remove three useless tables
`top_configurations` (`sqdlab/tables.py:175`, called at about line 419), `theta_tiers` and `runtime_by_rotation` (`sqdlab/tables.py` around lines 370 to 380; their CSVs are written in `sqdlab/diagnose.py` around lines 80 to 88).
Remove the table generation. Keep a CSV only if something else reads it (check `figures.py`, the docstring of `diagnose.py` says figures read some of them; grep first). Update the table lists in `docs/20_CODE__ARCHITECTURE.md` and the report README text. No new options, no stubs (simplicity rule). Regenerate the four reports to check that nothing else breaks.

## C. HCI legend on every error-against-dimension plot
`hci_curves` in `sqdlab/figures.py` (line 201) labels each curve "HCI, HF seed, HF frame"; the points are the declared thresholds (`hci.csv` columns `eps`, `iteration`, `dim`, `err`). Make the legend entry say in about five words what the epsilons are, for example
"HCI (points: selection threshold $\epsilon$)", and keep seed and frame distinguishable. It must appear in every figure that calls `hci_curves` (`benchmark/error_vs_dimension_*`, `hci_seeds`, any ablation dimension figure that draws HCI).
Look at the regenerated figures, N2 and Fe2S2.

## D. New sweeps (set up only after A is settled; wait for the owner's go to launch)

Owner's decisions (2026-10-03):
1. **10 replicates for the Fe2S2 completion test, not 8.** Reason to give if asked: the clustered OLS needs at least 10 independent clusters (system x seed); Fe2S2 has one system, so only 10 replicates make its OLS inferential. For the Wilcoxon alone, 6 pairs
   already allow p = 0.031 and 8 allow p = 0.0078 (and p about 0.04 even with two losses, if they are the two smallest ranks). Replicates 6 to 10 are new; 1 to 5 stay (deterministic seeds). The ablation pairs completion ON and OFF by seed, so the main EN-CSF experiment needs replicates 6 to 10 too.
   Plan the rule before looking: Fe2S2 only, replicates 6 to 10, both levels, and report both the n = 5 and the n = 10 results (we have already seen the n = 5 result, so say so).
2. **A window-size knob with window = 3**, next to the existing window = 1, and **R = 12 added to the rounds of everyone** (`rounds = [3, 9, 12]`).
3. The owner expects about 10 hours. I (the previous session) think it will be longer; see the cost note.

Mechanics to verify, not to assume:
- `window` already is a knob (`sqdlab/registry.py:446`, `--en-bandit-window`), it applies to the bandit scorers only (`_BANDIT`; the exact-PT `en` method has no window) and it is part of the experiment name (`..._window1_...`). A list inside the existing blocks would rename their directories and orphan their data (same
  reason the completion ablation got its own experiments). So add separate `[[experiment]]` blocks with `window = 3` and `methods = ["en_bandit_loo", "en_bandit_loo_goodturing"]`, and a `[[comparison]]` on `window` for the figure and table (see the TOML for how comparisons are declared).
- `rounds` is a list inside each experiment and is not in the name when it is a list, so `rounds = [3, 9, 12]` keeps the existing directories. The driver resumes at configuration level (`experiments/parameter_sweep_naive_grid_search.py` around line 1091, "already done successfully"), so an existing call should only run the new R = 12 configurations.
  Check with `--dry-run` and on one cheap group, and check whether the pp stage (rotations, the expensive part) re-processes the finished R = 3 and R = 9 samples; if it does, that cost has to be in the estimate.
- Adding R = 12 touches the figures and declarations: line styles are "R ascending is solid then dashed" (a third level needs a third style), the headline declaration says R = 3 and 9 (declared before the data; do not silently change it, ask), the ablation filters read `rounds = [9]`.
- For `window = 3` use a name-safe separate experiment, 5 replicates for N2 and the Fe2S2 plan above, and keep `per_state_seeding`, `seed_salt` and the other knobs identical so the window-1 runs are the paired OFF level.

Cost note (measured 2026-10-02, two chains in parallel while another session was also using the CPU; wall time for replicates 4 and 5 unless stated): N2 EN-CSF 1 h 42, N2 MP2 1 h 33, Fe2S2 EN-CSF full set 2 h 29, Fe2S2 MP2 full set 53 min,
Fe2S2 restricted sets EN-CSF 28 min and MP2 20 min; completion, 5 replicates each: N2 5 h 49, Fe2S2 5 h 45. If sample time scales with R, R = 12 alone adds about +100 percent to every call (3 + 9 becomes 3 + 9 + 12 in the grid), window 3 adds a second copy of the two bandit scorers,
and Fe2S2 replicates 6 to 10 are 2.5 times the replicates 4 and 5 workload. So "everyone, 10 replicates, window 3, R = 12" is well above 10 hours. Before launching, print the dry-run call counts per sweep, turn the table above into an estimate, and put the scope choices to the owner:
- Is window 3 for N2 as well, or Fe2S2 only? Is it also for the completion experiments, the MP2 angles, and the restricted seniority sets?
- Is R = 12 for the restricted seniority sets and the completion experiments too?
- Are replicates 6 to 10 for Fe2S2 only the EN-CSF main experiment plus its completion counterpart (the minimum the ablation needs), or also MP2 and the restricted sets (then their curves read n = 10 and the others n = 5)?
UCJ-SQD stays at 5 replicates (the Fe2S2 UCJ baseline is a placeholder, see `docs/unsolved/2026-10-01_ucj_ansatz_preparation_input_vs_hf.md`).

Run rules from the last session: at most two sweeps at once; check `sysctl vm.swapusage` first (it sat at 14 to 19 GB of 15 to 20 GB with no failed call, the rotation phase is what grows it); interrupting is safe, the same command resumes.
Do not use `$?` after a command substitution to log exit codes (that bug made the last status log say 0 for everything); read each log's per-call "exit N" lines instead. A Monitor that pipes through `cut` shows nothing until the buffer fills; use `grep --line-buffered` only.
Selecting one experiment by substring: after the completion experiments existed, `..._noavo_expl` matched two N2 experiments; add `noenrichrounds` or use `_enrichrounds_perstateseed`, and always `--dry-run` first (a query must match exactly one).

## After the sweeps
Regenerate the four reports, check n for every curve and the legends, look at the new figures (window comparison, R = 12 in the benchmark figures, the completion ablation at n = 10), update `docs/20_CODE__ARCHITECTURE.md`, commit (no raw data; `experiments/` and `results/` are ignored).

## Outcome (2026-10-03/04)
- A, rounds: no bug. Shots per round add up exactly (N2 240, Fe2S2 1120 histories), one seed per (system, replicate) shared by every R and
  scorer, round r draws from its own stream, and a uniform-every-round baseline (N2 1.10/2.50 A, 1e4/1e5, R = 1, 2, 3, 9) is flat in R.
  R = 9 sits on or below the R = 3 error-against-dimension curve: the loss is a smaller subspace. Causes: with exploration = 0 only round 1
  is uniform (1/R of the budget); the MLE bandit's absorbing zero (W = 1, beta = 0) leaves 2-8 funded states in late rounds; N2 2.50 A at
  1e4-1e5 falls into wrong-spin states below ~16k determinants (completion between rounds does not prevent it). Minor, not fixed (would
  change round 1 against existing data): `_distribute_uniform` gives each round's remainder to the same lowest-index states.
- B, C: done (three tables and their CSVs removed; HCI legend "(points: selection threshold epsilon)").
- D, scope (owner): W = 3 for EN-CSF only (N2, Fe2S2; main, completion, Fe2S2 restricted sets); R = 12 everywhere and in the headline
  (dash-dot); Fe2S2 EN-CSF experiments to 10 replicates, MP2 at 5; uniform sampling in the Fe2S2 EN-CSF (10) and MP2 (5) main experiments
  and the headline; exact PT with amplitude access dropped for new runs. Ran 2026-10-03 03:07 to 23:50, 1000 calls, all exit 0.
- Fe2S2 completion ablation (declared: EN-CSF, R = 9, W = 1): n = 5 (seen before) fold 0.80, 5/5, p = 0.0625; replicates 6-10 alone 0.88,
  3/5; n = 10 fold 0.84, 8/10, Wilcoxon p = 0.0098, clustered OLS 0.84 [0.76, 0.93], p = 0.003. W = 3 counterpart: 0.79, 9/10, p = 0.006.
  N2 (n = 5): W = 1 null (1.07, p = 0.67), W = 3 1.10, p = 0.14.
- R = 12 continues the R trend (W = 1): bandits worse than R = 3 (N2 1.4-1.8x, Fe2S2 MLE 1.29x), exact PT flat or better except N2 2.50 A.
  W = 3 against W = 1: N2 MLE 0.80-0.82 at R = 9/12, Fe2S2 bandits 1.0-1.35 (worse).
- Fe2S2 uniform sampling beats both bandit scorers at every R (bandit/uniform error 1.2-2.3); only exact PT beats it (0.47-0.55).
- Every Fe2S2 MP2 run (all scorers, uniform included) reports the same energy, 15.78 mHa above the reference with <S^2> = 30 (S = 5),
  so every MP2 contrast is exactly 1. This predates these runs; not investigated.
