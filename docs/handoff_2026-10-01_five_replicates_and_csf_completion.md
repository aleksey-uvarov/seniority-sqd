# Handoff: five replicates everywhere, and the CSF-completion test (written 2026-10-01)

## Prompt for the new session (paste this)

> Read `docs/handoff_2026-10-01_five_replicates_and_csf_completion.md` and `docs/investigations/2026-10-01_fseventsd_memory_and_sweep_pressure.md`. Launch the sweeps it lists
> for N2 and Fe2S2 (replicates 4 and 5 of every existing QSENSE experiment, and the new CSF-completion experiments, replicates 1 to 5), at most two sweeps at a time, and watch memory.
> When they finish, regenerate the four reports, check that every curve has n = 5 and that the `csf_completion_between_rounds_*` ablations now have data, look at the new figures, and
> commit. Never delete anything. Do not commit raw data.

## State at handoff

Branch `main`, commit `97af5460` plus the commit that adds this file. The TOMLs `studies/{n2,fe2s2}_important_reruns.toml` already declare `replicates = 5` for every QSENSE experiment (UCJ
already had 5). The per-replicate seeds are deterministic (`seed_salt`, per-state seeding), so replicates 1 to 3 are unchanged and 4, 5 are new draws; the restricted-seniority experiments share the
full-set seeds, so they stay paired. Nothing has been launched. Reports take about 30 seconds each, so regenerating is cheap; the sweeps are the expensive part.

The CSF-completion experiments (`enrich_between_rounds = true`, 2 of them: N2 and Fe2S2, EN-CSF angles only) run the same full grid as the EN-CSF main experiment (R = 3 and 9, exact PT with and
without amplitude access, MLE and Good-Turing deflated PT, all four shot budgets); MP2 angles are not tested with completion (decision of 2026-10-02, edited in the TOMLs after the first version of this
file, which had trimmed them). Their OFF level is the existing experiments (same seeds, `noenrichrounds`). They need replicates 1 to 5 because nothing of them exists yet.

## Commands (run from the repo root, `.venv/bin` first on `PATH`; each is resumable, the sweep manifest skips finished calls)

Calls are driver invocations (one per group, replicate and method); each sample call runs the whole shots x rounds grid, and `pp` re-processes the samples (Fe2S2: rotations none and analytical).

N2, replicates 4 and 5 of the main experiments (18 sample + 18 pp calls each):
```
python -m sqdlab.sweep studies/n2_important_reruns.toml "angles-en-csf_thetaref0_nosupmp2_orbene-sidecar_mp2thrsh0.0_noavo_expl" --replicates 4,5
python -m sqdlab.sweep studies/n2_important_reruns.toml "angles-mp2_orbene-sidecar_mp2thrsh0.0_noavo_expl" --replicates 4,5
```
N2, CSF completion (45 + 45 calls):
```
python -m sqdlab.sweep studies/n2_important_reruns.toml "_enrichrounds_perstateseed"
```
Fe2S2, replicates 4 and 5 of the main experiments (6 + 6 calls each) and of the restricted seniority sets (12 + 12 each):
```
python -m sqdlab.sweep studies/fe2s2_important_reruns.toml "sen0-2-4-6-8-10_angles-en-csf_thetaref10_nosupmp2_orbene-diag_h1_mp2thrsh0.0_noavo_expl" --replicates 4,5
python -m sqdlab.sweep studies/fe2s2_important_reruns.toml "sen0-2-4-6-8-10_angles-mp2_orbene-broken_mp2thrsh0.0_noavo_expl" --replicates 4,5
python -m sqdlab.sweep studies/fe2s2_important_reruns.toml "ucsf0-9_angles-en-csf" --replicates 4,5
python -m sqdlab.sweep studies/fe2s2_important_reruns.toml "ucsf0-9_angles-mp2" --replicates 4,5
```
Fe2S2, CSF completion (15 + 15 calls):
```
python -m sqdlab.sweep studies/fe2s2_important_reruns.toml "_enrichrounds_perstateseed"
```
Add `--dry-run` to any of them to print the calls. All of them resolve to exactly one experiment (checked 2026-10-02). Warm-up stages are already cached (0 warm-up calls).

Resources: the machine was memory-starved earlier (a 35 GB `fseventsd`, see the investigation page). Run at most two sweeps at once, check `memory_pressure` / Activity Monitor first, and do not start the
completion sweeps (the largest) until the main ones are done. Interrupting is safe: rerun the same command.

## After the sweeps

1. `python -m sqdlab.report studies/<s>_important_reruns.toml` and the same with `--energy before`, for n2 and fe2s2 (all four in parallel is fine, ~30 s each).
2. Check n = 5 in `csv/headline_curves.csv`, `cells.csv`, the legends, and that `ablations/ablation_csf_completion_between_rounds_en_csf*` exist (they print "no data for ..." until the ON level exists; the `_mp2`
   ablation has no data by design, since MP2 angles are not tested with completion).
3. Look at the SD bands and the replicate points: with five replicates the wide Good-Turing bands at 1e4 shots should tighten or stay; do not enlarge or hide anything.
4. Caveats that still hold: the clustered OLS needs 10 independent clusters (system x seed). N2 has 3 systems x 5 seeds = 15 after this run, so its OLS becomes inferential; Fe2S2 has 1 x 5 = 5, so
   its OLS stays descriptive. At n = 5 pairs the smallest two-sided exact Wilcoxon p is 0.0625, still above 0.05. Wrong-spin rows are still included in every statistic.
5. Update `docs/20_CODE__ARCHITECTURE.md` if the ablation set changes, then commit (no raw data; `experiments/` and `results/` are ignored).

## Outcome (2026-10-02)

All sweeps ran and every call exited 0 (checked from the per-call lines in the sweep logs): replicates 4 and 5 of every QSENSE experiment, then the two EN-CSF completion experiments (N2 45 sample + 45 pp calls, Fe2S2 15 + 15).
Reports regenerated for n2 and fe2s2, `--energy before` too. Every curve in `headline_curves.csv` and every cell in `cells.csv` has n = 5, and the legends say n = 5.
`ablation_csf_completion_between_rounds_en_csf` now has data (it reads the R = 9, no-amplitude-access slice only; the rest of the completion grid is in `cells.csv`):
N2 on/off error fold 1.07, win rate 0.67, Wilcoxon p = 0.67 (15 system x seed pairs), clustered OLS CI 0.96 to 1.19: no detectable effect, with ON worse at 2.50 A for 10^4 to 10^5 shots and equal from 10^6.
Fe2S2 on/off fold 0.80, ON better in all 5 pairs, p = 0.0625 (the smallest possible at 5 pairs), BH q = 0.094, OLS descriptive only; exact PT without amplitude access is about 2x lower at 10^5 shots.
The `_mp2` ablation prints "no data" by design.

## Open items (not part of this run)

- The UCJ preparation question (`docs/investigations/2026-10-01_ucj_ansatz_preparation_input_vs_hf.md`): the Fe2S2 UCJ baseline (`ccsd_reference = "input"` in two frames) is a placeholder.
- H2O re-runs are still not launched.
