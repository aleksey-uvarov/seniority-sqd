# N2 ablation sweeps: Good-Turing scorer, unfunded-round skipping, QSENSE amplitude access (2026-09-19..28)

**Status: superseded by the 2026-09-30 re-runs**, which redo exactly these comparisons (exact PT with and without
amplitude access, MLE and Good-Turing deflated PT) with the deterministic UCSF pair order, the capped psi_ref
self-row and per-state seeding (`studies/{n2,fe2s2}_important_reruns.toml`). The plotting scripts
`experiments/N2_sweep/qsense_amp_ablation_plots{,_stable_HF}.py`, `experiments/Fe2S2_sweep/qsense_amp_ablation_plots.py`
were deleted from `main` on 2026-12-16 and are on tag `investigations-2026-09-30`.
The Good-Turing analysis scripts (`experiments/{N2,Fe2S2}_sweep/en_bandit_goodturing_ablation_{main_effects,
winners_by_shots}.py`) and the launchers that are not on `main` are on tag `investigations-2026-09-30`.

## What was run
- EN-bandit Good-Turing ablation: `en_bandit_loo` vs `en_bandit_loo_goodturing`, crossed with window W and
  `--en_bandit_skip_unfunded`; N2 HF orbitals with the HF (`hf_ref`) and seniority-0 (`sen0_ref`) references.
- QSENSE amplitude-access ablation: `en` with and without `--no_explicit_access_to_qsense_amplitudes`, against
  uniform allocation; HF orbitals (both references) and stabilized RHF orbitals.

## What is known (pilot data, from `docs/31_RESULTS__NEGATIVE_RESULTS.md`)
- Good-Turing vs MLE: Fe2S2 fold 0.65 (win rate 1.0, n = 5, p = 0.0625); no seed-paired comparison against uniform.
  INCONCLUSIVE.
- Skip unfunded: crossed with window and scorer; no written conclusion. INCONCLUSIVE.
- Amplitude access: the privileged weighting did *worse* (fold 1.14 on N2, n = 31, q = 3e-4; 1.37 on Fe2S2). No
  interpretation recorded.
All of these runs predate the deterministic UCSF pair order (CACHE_VERSION 2) and, for en-csf, the self-row cap,
and the 2.50 A en-csf runs end on the wrong spin state (see the 2026-09-24 page).

## Data (not in git)
`experiments/N2_sweep/HF_orbitals_en_csf_{hf,sen0}_ref_en_bandit_goodturing_ablation-sample-only/`,
`experiments/N2_sweep/{HF,stable_HF}_orbitals_en_csf_*_qsense_amp_ablation_sample-only/` on the author's disk;
loaded by `python -m sqdlab.report studies/n2.toml`.
