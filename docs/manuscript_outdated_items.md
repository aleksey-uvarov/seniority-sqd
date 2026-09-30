# Which manuscript tables and figures are outdated (2026-09-29)

Basis: the captions in `docs/current_rough_draft.tex`, the settings each experiment on disk actually covers (`results/*/csv/cells.csv`), and the code
regimes of the data (`sqdlab/legacy/history.py`, annotated in memory for this audit). I did **not** trace each image file back to its notebook, so an item's
data source is inferred from its stated conditions; check the ones marked (inferred).

What the data on disk is: no experiment has R = 4, 12 or 27 for N2 or Fe2S2 (R in {3, 9}, plus 15 for the Fe2S2 DMRG frame and 27 only for H2O), no N2 data has
Omega_max = 4 (all N2 is `0-2-4-6`), and beta > 0 exists only for H2O. Every run predates the UCSF-order fix (2026-09-25, pair order was a random draw). The scorer
gauge fix (2026-09-14) matters for `en` (oracle EN) and `en_bandit_loo` (deflated EN): the N2 HF/DMRG sweeps, the Fe2S2 CASSCF/DMRG/ROHF sweeps and all of H2O are
regime A (pre-fix, split round tolerance) for those scorers; only the newer Fe2S2 `en_per_csf_orbene` and the N2 amp-ablation sweeps are regime C (gauge-fixed).

## Certainly outdated: the numbers cannot survive, whatever the re-runs give

**A. Protocols that no data on disk and no planned re-run covers** (R = 4/12/15/27 for N2 or Fe2S2, Omega_max = 4, W = 3, beta > 0 for N2/Fe2S2):

| Item | Why |
|---|---|
| `tab:n2-dual-axis`, `fig:n2-convergence` | Omega_max = 4, oracle R = 3, W = 3 oracle-free scorers |
| `fig:summary-all` | W = 3, averaged over stretches and rounds |
| `tab:n2-seniority-cutoff` | needs Omega_max = 4 |
| `tab:round-scaling`, `fig:n2-rounds-forest` | N2 R = 27, Omega_max = 4 |
| `tab:n2-rotation` | Omega_max = 4, R = 3 against R = 4 (the caption already says it is not a pure rotation effect) |
| `tab:beta-collapse`, `fig:beta-collapse` | N2, W = 3, beta > 0 |
| `tab:ols-window-all` (and the missing `tab:ols-window-n2-full`) | window sensitivity is W = 3 against 1, out of scope for the re-runs; the N2 beta sweep is not on disk |
| `tab:fe2s2-round-scaling` (both copies), `fig:fe2s2-rounds-forest` | R = 4 to 12, and R = 9/15 against 3 with a 4-round base |
| The whole "R = 4, n = 3" set: `tab:n2-sen6-dual-axis`, `tab:n2-sen6-scorers`, `tab:n2-sen6-dims`, `tab:n2-sen6-*` figures `fig:n2-sen6-shots/dim`, `tab:fe2s2-rotated-headline`/`-scorers` (second copies, L2875 and L3004), `Fe2S2_rotated_senset*` figures (L2855-2983) | R = 4 exists nowhere on disk; 3 replicates |

**B. Numbers that exist on disk but were produced before the gauge fix** (`en`, `en_bandit_loo`; regime A) and before the UCSF fix (all methods):
`tab:fe2s2-rotated-headline`/`-scorers` (first copies, L1754, L1817, R = 3, n = 5, DMRG frame), `fig:fe2s2-full-sen-shots`, `fig:fe2s2-seniority-restriction`,
`fig:fe2s2-seniority-dimension-comparison`, `fig:fe2s2-seniority-full-comparison` (first copies), the two N2 DMRG convergence figures (L1594, L1601), `tab:h2o-sen4`,
`tab:fe2s2-sen810`, `Fe2S2_09_per_seniority_nss.pdf`, `N2_unrotated_vs_rotated_*` and `Fe2S2_rotated_vs_canonical_*` (inferred: "exact EN scorer").

## Probably outdated: will be replaced by the re-runs; the qualitative statement may survive

- `tab:ucj-reps` (N2 UCJ against reps): UCJ does not depend on either fix, so the numbers may stand, but the UCJ baseline is regenerated (best reps, `-f`) and the
  table becomes per system/frame/source.
- `tab:software`: regenerate at the end (the report writes it from the running environment).
- The text around all of the above ("saturates at 14 mHa", "descends through chemical accuracy by 1e6", fold values quoted in the prose): those come from the tables and figures above.

## Not outdated (not sweep results)

`fig:pipeline`, `fig:csf-pair-rotation`, `fig:allocation-lattice`, the algorithm boxes, `tab:casci_crosscheck`, `tab:fe2s2-causal` (Hamiltonian construction),
`tab:fe2s2-senweights` (FCI weights, deterministic), and `tab:dmrg-rotation-logs`, `tab:rotation-logs`, `tab:fci-rotation-logs` (frame optimization; they change only if a frame is re-rotated).

## Defects in the draft independent of data

- Two versions of the Fe2S2 section coexist and share labels: `tab:fe2s2-rotated-headline`, `tab:fe2s2-rotated-scorers`, `tab:fe2s2-round-scaling`,
  `fig:fe2s2-sen-8-10`, `fig:fe2s2-sen-6-8-10`, `fig:fe2s2-seniority-restriction`, `fig:fe2s2-dim-*`, `fig:fe2s2-seniority-dimension-comparison` and
  `fig:fe2s2-seniority-full-comparison` are each defined twice (R = 3, n = 5 at L1594-1917; R = 4, n = 3 at L2565-3010).
- Five figures still have the label `fig:placeholder` and captions "Caption" / "N2 (10e10o)" (L1594, L1601, L3042, L3752, L3759).
- `tab:ols-window-n2-full` is referenced (L3328) and not defined.
