# Adaptive scorers: the phase-convention bug, and why the approximate scorers lose to uniform (2026-09-01..15)

**Status: closed.** The bug fix is on `main` (`802f1d7a`, `test_suite/test_scorer_gauge.py`), and so is the technical
note the scorer code cites, `docs/adaptive_scorer_gauge_and_floors.md` (phase convention, closed-form LOO, numerical
guards, the Fe2S2 re-run). The investigation's handoff, scratch note and notebooks are on tag
`investigations-2026-09-30`: `docs/old_investigations/{adaptive_scorer_investigation_handoff,HouseMD_approximate_scorers}.md`,
`notebooks/{fe2s2,n2_1_10}_adaptive_scorer_investigation.ipynb`.

## Question
On Fe2S2, the exact Epstein-Nesbet oracle scorer (`en`) roughly halves the SQD error against uniform allocation, but
both practical estimators, deflated PT (`en_bandit_loo`) and block leave-out (`en_bandit_block`), end up *worse than
not adapting at all*. A noisy estimator should degrade toward uniform, not past it. Why?

## Findings
Fe2S2, geometric-mean |dE| vs FCI (mHa), 5 replicates, unrotated (from the investigation handoff):

| orbital energies | uniform | en | loo | block |
|---|---|---|---|---|
| EN_CSF | 0.292 | 0.244 | 0.542 | 0.411 |
| FFP | 2.687 | 1.203 | 2.961 | 2.957 |
| ROHF5 | 2.750 | 1.308 | 3.470 | 3.102 |

1. **Phase-convention bug** (the real cause of the "noise floor"). `Helm_between_SDs` orders spin orbitals
   interleaved (a0 b0 a1 b1 ...) while PyCI uses the alpha string then the beta string; the two Hamiltonians differ by
   a +-1 sign per determinant. `en` and the old `en_bandit_loo` contracted PyCI's eigenvector with Helm elements:
   max|Hc - E0 c| = 0.159 Ha at any tolerance; 84% of oracle couplings^2 off by more than 10%. Fixed in `802f1d7a`
   (`pyci_to_interleaved_phase`). An earlier diagnosis blamed float64 round-off (the HouseMD note); that was wrong.
2. **`loo` has a closed form**, q_d = c_d^2 (h_dd - E0) / (1 - c_d^2): no coupling sum, no phase dependence.
3. **Block leave-out's signal does not exist at double precision** for 1-10 determinant batches (~1e-13 Ha at any
   tolerance).
4. **After the fix** (Fe2S2 re-run, regime C, 2026-09-14): `en` improves modestly at 1e4-1e5 shots with 9 rounds
   (all sectors, 1e5: 0.325 +- 0.011 -> 0.289 +- 0.006 mHa) and beats uniform at 1e7 shots in every regime
   (0.022 vs 0.036 mHa); `loo` loses to uniform in every cell; no method ranking changed. Zero is an absorbing
   state for the oracle-free scorers (round-9 zero-score fraction: loo 99.2%, block 99.6%).

## Decision
Keep the fix and the closed-form `loo`; treat `loo` and `block` as failed against uniform in the tested scope
(`docs/31_RESULTS__NEGATIVE_RESULTS.md` A1-A3). The Good-Turing scorer and `--en_bandit_skip_unfunded` were added
afterwards to break the absorbing zero (see the 2026-09-27 page). Every `en`/`en_bandit_loo` result before
2026-09-14 used the wrong couplings (bug ledger R-2).

## Reproduce
    git checkout investigations-2026-09-30
    # notebooks/fe2s2_adaptive_scorer_investigation.ipynb loads the Fe2S2 round histories from experiments/Fe2S2_sweep/
    python -m pytest -q test_suite/test_scorer_gauge.py        # on main: the gauge identities the fix rests on

## Data (not in git)
`experiments/Fe2S2_sweep/` (live, regime C) and `experiments/Fe2S2_sweep_pre_phasefix/` (regimes A/B and the
notebook's pre-fix outputs), on the author's disk; 6.1M round-history rows from 1,872 runs.
