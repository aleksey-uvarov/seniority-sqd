# HCI's selection score against exact energy lowerings (2026-11-30)

Question (owner): why is HCI worse than SQuAD on [2Fe-2S] (10e,10o) but better on N2 (10e,10o)? How useful is
HCI's score for proposed determinants in each system?

## Answer (replicate 1, 10 orbitals, SQuAD before rotation)

- **N2: HCI's score is nearly exact; SQuAD loses on its own additions.** From SQuAD's own state, HCI's top n captures
  97-100 % of the best possible single-determinant lowering; SQuAD's next round captures 97-99 % in round 1, then
  41 % / 14 % (1.10 A) and 84 % / 4 % (2.50 A) in rounds 2 / 3. At equal count, any score's top n ends 14-28x below
  SQuAD's own next round from round 2 on. Consistent with `docs/unsolved/2026-10-30_why_hci_is_smaller.md` (N2 = composition).
- **[2Fe-2S]: HCI's score is the weak part.** From the same states, HCI's top n captures 99 / 95 / 75 % (recall of the
  exact top n 62 / 55 / 40 %); SQuAD's rounds capture 99 / 98 / 81 % and end 1.0-1.24x below HCI's top n.
- **Cause: HCI takes the largest single parent, max_i |H_ai c_i|, not the signed sum.** Ranking by |sum_i H_ai c_i|
  without any denominator recovers 99.2-99.9 % on [2Fe-2S]; adding the denominator to the max does not help (77-99 %).
  At rounds 2-3, 55 % of [2Fe-2S]'s best candidates have |sum| > 2 max (many parents add up).
- **The same holds from HCI's own singlet iterates, and grows as HCI converges.** [2Fe-2S] (AF seed), iterations 1 / 2 / 3:
  HCI's top n captures 94 / 62 / 20 %, |sum| 99.9 / 96.6 / 88 %, EN-PT2 100 %. N2 1.10 A: 100 / 99 / 50 %;
  N2 2.50 A: 100 / 100 / 98 %. The iteration-3 steps are small (98 and 138 dets) and move the energy by < 5 uHa
  (matched step 0.057 vs 0.053 mHa on [2Fe-2S]), so the 20 % and 50 % show HCI's tail ranking, not an energy loss.
- **EN-PT2 (CIPSI) ranks like the exact lowering everywhere** (Spearman 1.00, recall 0.99-1.00, captured 1.000).
  CIPSI from the AF seed beats HCI 3.6-4.4x at equal size and SQuAD at a smaller size: 0.050 mHa at 16,506 dets
  (<S^2> 0.00, no spin control) against SQuAD's 0.098 mHa at 18,700. SQuAD's exact-PT scorer sums the same EN-PT2
  terms over a sector, which fits its edge over HCI on [2Fe-2S] (interpretation, not tested separately).
- **Not the cause:** pair non-additivity (median ratio 1.00 everywhere, 95th percentile <= 1.08 in [2Fe-2S], spin partners
  included); determinants reachable only through a new one (at most 0.52 mHa summed over 11,910 pairs, N2 round 1; 0.0008
  mHa on [2Fe-2S]); spin completion (at most 2x per determinant at a fixed count, same ranking).
- **Verdict rule (declared before the runs):** HCI's score explains the [2Fe-2S] gap if (a) from SQuAD's own state at a
  matched count SQuAD's additions beat HCI's top n on [2Fe-2S] but not on N2: met (1.0-1.24x vs 14-28x the other way
  from round 2); (b) CIPSI or completed HCI closes it: CIPSI does (EN-PT2's top n 1.04-1.9x below SQuAD's round),
  completion does not (completed HCI 3.71 / 0.489 / 0.145 mHa vs not completed 3.86 / 0.520 / 0.142).
- **Refutation test, already run:** if the max over parents were not the cause, CIPSI (signed sum) would not beat HCI
  on the [2Fe-2S] trajectories from the same seed; it does (AF seed, 3.6-4.4x).

Caveats: one SQuAD replicate (sampling is random); 10 orbitals; the [2Fe-2S] "HF" seed of the report's HCI is the aufbau
determinant 11.2 Ha above FCI (known, same document, line 598), so EN-PT2 has no valid denominator from it and CIPSI
from that seed fails (0.68 mHa at 33,205 dets); read [2Fe-2S] HCI/CIPSI from the AF seed.

## Results tables (replicate 1; printed by `figures_selection_score_study.py`, copy in `logs/figures_and_tables.txt`)

### Matched step: error (mHa) after adding the reference's own step size n, from each reference state

| system | reference | dets | n | SQuAD next round | HCI score, compl. | EN-PT2, compl. | exact, compl. | HCI score, not compl. | EN-PT2, not compl. | exact, not compl. |
|---|---|---|---|---|---|---|---|---|---|---|
| N$_2$ 1.10 Å | SQuAD round 1 | 23 | 700 | 1.855 | 0.685 | 0.639 | 0.639 | 0.632 | 0.608 | 0.608 |
| N$_2$ 1.10 Å | SQuAD round 2 | 723 | 2754 | 1.114 | 0.040 | 0.034 | 0.034 | 0.023 | 0.017 | 0.017 |
| N$_2$ 1.10 Å | SQuAD round 3 | 3477 | 471 | 0.960 | 0.079 | 0.061 | 0.061 | 0.073 | 0.048 | 0.049 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 1 | 196 | 4662 | – | 0.066 | 0.066 | 0.066 | 0.066 | 0.066 | 0.066 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 2 | 4858 | 2618 | – | 0.003 | 0.002 | 0.002 | 0.002 | 0.001 | 0.001 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 3 | 7476 | 138 | – | 0.003 | 0.003 | 0.003 | 0.003 | 0.002 | 0.002 |
| N$_2$ 2.50 Å | SQuAD round 1 | 56 | 1411 | 4.979 | 4.545 | 4.535 | 4.535 | 4.995 | 4.847 | 4.847 |
| N$_2$ 2.50 Å | SQuAD round 2 | 1467 | 4089 | 0.971 | 0.035 | 0.031 | 0.031 | 0.030 | 0.025 | 0.025 |
| N$_2$ 2.50 Å | SQuAD round 3 | 5556 | 590 | 0.934 | 0.068 | 0.050 | 0.050 | 0.069 | 0.043 | 0.043 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 1 | 184 | 3446 | – | 26.214 | 26.212 | 26.212 | 10.205 (S²=6.00) | 10.435 (S²=6.00) | 10.435 (S²=6.00) |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 2 | 3630 | 4296 | – | 0.105 | 0.108 | 0.108 | 0.102 | 0.103 | 0.103 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 3 | 7926 | 684 | – | 0.007 | 0.006 | 0.006 | 0.005 | 0.004 | 0.004 |
| [2Fe-2S] | SQuAD round 1 | 252 | 3180 | 3.660 | 3.709 | 3.531 | 3.531 | 3.855 (S²=0.41) | 2.161 (S²=0.41) | 2.161 (S²=0.41) |
| [2Fe-2S] | SQuAD round 2 | 3432 | 8130 | 0.395 | 0.489 | 0.329 | 0.329 | 0.520 | 0.246 | 0.247 |
| [2Fe-2S] | SQuAD round 3 | 11562 | 6172 | 0.118 | 0.145 | 0.063 | 0.063 | 0.142 | 0.044 | 0.044 |
| [2Fe-2S] | singlet HCI (AF seed) it. 1 | 13292 | 9966 | – | 0.094 | 0.056 | 0.056 | 0.115 | 0.044 | 0.046 |
| [2Fe-2S] | singlet HCI (AF seed) it. 2 | 23258 | 1294 | – | 0.059 | 0.042 | 0.042 | 0.059 | 0.035 | 0.035 |
| [2Fe-2S] | singlet HCI (AF seed) it. 3 | 24552 | 98 | – | 0.057 | 0.053 | 0.053 | 0.056 | 0.047 | 0.047 |

### Ranking: Spearman ρ (resolved lowerings) / recall of the exact top n / exact lowering captured by the score's top n

| system | reference | HCI score (max) | max, with denominator | |sum|, no denominator | EN-PT2 (sum, with denominator) | EN-PT2 + PT3 |
|---|---|---|---|---|---|---|
| N$_2$ 1.10 Å | SQuAD round 1 | 0.97 / 0.94 / 1.000 | 0.97 / 0.94 / 1.000 | 1.00 / 0.96 / 1.000 | 1.00 / 1.00 / 1.000 | 0.76 / 0.88 / 0.999 |
| N$_2$ 1.10 Å | SQuAD round 2 | 0.95 / 0.87 / 0.997 | 0.95 / 0.87 / 0.997 | 1.00 / 0.98 / 1.000 | 1.00 / 1.00 / 1.000 | 0.83 / 0.94 / 0.998 |
| N$_2$ 1.10 Å | SQuAD round 3 | 0.91 / 0.73 / 0.977 | 0.91 / 0.72 / 0.975 | 1.00 / 0.93 / 0.999 | 1.00 / 1.00 / 1.000 | 0.91 / 0.94 / 0.999 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 1 | 0.88 / 0.98 / 1.000 | 0.87 / 0.98 / 1.000 | 1.00 / 1.00 / 1.000 | 1.00 / 1.00 / 1.000 | 0.91 / 0.90 / 0.997 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 2 | 0.84 / 0.77 / 0.986 | 0.83 / 0.75 / 0.984 | 1.00 / 0.96 / 1.000 | 1.00 / 1.00 / 1.000 | 0.94 / 0.94 / 0.998 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 3 | 0.78 / 0.33 / 0.502 | 0.78 / 0.18 / 0.394 | 1.00 / 0.90 / 0.987 | 1.00 / 0.99 / 1.000 | 0.96 / 0.94 / 0.998 |
| N$_2$ 2.50 Å | SQuAD round 1 | 0.97 / 0.91 / 1.000 | 0.97 / 0.91 / 1.000 | 1.00 / 0.97 / 1.000 | 1.00 / 1.00 / 1.000 | 0.57 / 0.80 / 0.886 |
| N$_2$ 2.50 Å | SQuAD round 2 | 0.91 / 0.83 / 0.999 | 0.91 / 0.84 / 0.999 | 1.00 / 0.98 / 1.000 | 1.00 / 1.00 / 1.000 | 0.78 / 0.90 / 0.998 |
| N$_2$ 2.50 Å | SQuAD round 3 | 0.85 / 0.80 / 0.970 | 0.85 / 0.79 / 0.968 | 1.00 / 0.97 / 0.999 | 1.00 / 1.00 / 1.000 | 0.87 / 0.98 / 1.000 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 1 | 0.95 / 0.93 / 1.000 | 0.95 / 0.93 / 1.000 | 1.00 / 0.99 / 1.000 | 1.00 / 1.00 / 1.000 | 0.39 / 0.71 / 0.467 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 2 | 0.88 / 0.85 / 1.000 | 0.88 / 0.85 / 1.000 | 1.00 / 0.98 / 1.000 | 1.00 / 1.00 / 1.000 | 0.75 / 0.88 / 0.986 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 3 | 0.80 / 0.68 / 0.982 | 0.79 / 0.66 / 0.984 | 1.00 / 0.96 / 1.000 | 1.00 / 1.00 / 1.000 | 0.92 / 0.95 / 0.996 |
| [2Fe-2S] | SQuAD round 1 | 0.47 / 0.62 / 0.990 | 0.51 / 0.58 / 0.986 | 0.99 / 0.89 / 0.999 | 1.00 / 1.00 / 1.000 | 0.43 / 0.87 / 0.997 |
| [2Fe-2S] | SQuAD round 2 | 0.61 / 0.55 / 0.954 | 0.62 / 0.56 / 0.963 | 0.99 / 0.90 / 0.998 | 1.00 / 1.00 / 1.000 | 0.67 / 0.94 / 0.998 |
| [2Fe-2S] | SQuAD round 3 | 0.62 / 0.40 / 0.752 | 0.61 / 0.40 / 0.771 | 0.99 / 0.90 / 0.992 | 1.00 / 1.00 / 1.000 | 0.84 / 0.95 / 0.998 |
| [2Fe-2S] | singlet HCI (AF seed) it. 1 | 0.69 / 0.54 / 0.935 | 0.68 / 0.54 / 0.953 | 0.99 / 0.94 / 0.999 | 1.00 / 1.00 / 1.000 | 0.82 / 0.94 / 0.998 |
| [2Fe-2S] | singlet HCI (AF seed) it. 2 | 0.63 / 0.34 / 0.621 | 0.62 / 0.35 / 0.704 | 0.99 / 0.76 / 0.966 | 1.00 / 1.00 / 1.000 | 0.92 / 0.94 / 0.997 |
| [2Fe-2S] | singlet HCI (AF seed) it. 3 | 0.61 / 0.14 / 0.200 | 0.60 / 0.41 / 0.495 | 0.98 / 0.63 / 0.882 | 1.00 / 1.00 / 1.000 | 0.94 / 1.00 / 1.000 |

### Total energies: errors (mHa) of variational, +PT2, +PT2+PT3

| system | reference | variational | + EN-PT2 | + EN-PT2 + PT3 | intruders skipped |
|---|---|---|---|---|---|
| N$_2$ 1.10 Å | SQuAD round 1 | 41.4779 | -6.2161 | 4.9429 | 0 |
| N$_2$ 1.10 Å | SQuAD round 2 | 1.8546 | -0.0764 | 0.0717 | 0 |
| N$_2$ 1.10 Å | SQuAD round 3 | 1.1136 | -0.0119 | 0.0267 | 0 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 1 | 5.0165 | -0.5605 | 0.7269 | 0 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 2 | 0.0658 | -0.0067 | 0.0038 | 0 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 3 | 0.0034 | -0.0002 | 0.0001 | 0 |
| N$_2$ 2.50 Å | SQuAD round 1 | 155.2349 | 79.3510 | 113.6351 | 0 |
| N$_2$ 2.50 Å | SQuAD round 2 | 4.9788 | 0.0682 | 0.4786 | 0 |
| N$_2$ 2.50 Å | SQuAD round 3 | 0.9708 | 0.0677 | 0.0531 | 0 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 1 | 221.9403 | -37.7984 | 293.7783 | 0 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 2 | 26.2135 | 6.9697 | 10.0347 | 0 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 3 | 0.1055 | -0.0022 | 0.0092 | 0 |
| [2Fe-2S] | SQuAD round 1 | 39.9937 | 8.3712 | 4.6120 | 0 |
| [2Fe-2S] | SQuAD round 2 | 3.6605 | 1.1691 | 0.8167 | 0 |
| [2Fe-2S] | SQuAD round 3 | 0.3953 | 0.0836 | 0.0606 | 0 |
| [2Fe-2S] | singlet HCI (AF seed) it. 1 | 0.8231 | 0.2058 | 0.1533 | 0 |
| [2Fe-2S] | singlet HCI (AF seed) it. 2 | 0.0944 | 0.0159 | 0.0108 | 0 |
| [2Fe-2S] | singlet HCI (AF seed) it. 3 | 0.0586 | 0.0100 | 0.0062 | 0 |

### Pairs among the 300 best single additions: median [5 %, 95 %] of ΔE(i and j) / (ΔE(i) + ΔE(j))

| system | reference | same configuration | other, H_ij ≠ 0 | other, H_ij = 0 |
|---|---|---|---|---|
| N$_2$ 1.10 Å | SQuAD round 1 | 0.994 [0.937, 1.016] (427) | 1.000 [0.977, 1.018] (3830) | 1.000 [1.000, 1.000] (40593) |
| N$_2$ 1.10 Å | SQuAD round 2 | 1.000 [0.963, 1.003] (633) | 0.997 [0.975, 1.014] (2030) | 1.000 [1.000, 1.000] (42187) |
| N$_2$ 1.10 Å | SQuAD round 3 | 0.994 [0.968, 1.002] (291) | 0.999 [0.979, 1.014] (1889) | 1.000 [1.000, 1.000] (42670) |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 1 | 0.996 [0.946, 1.005] (430) | 0.997 [0.970, 1.020] (2803) | 1.000 [1.000, 1.000] (41617) |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 2 | 1.000 [0.964, 1.002] (459) | 0.999 [0.979, 1.011] (2411) | 1.000 [1.000, 1.000] (41980) |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 3 | 1.000 [0.986, 1.000] (434) | 0.998 [0.983, 1.005] (1360) | 1.000 [1.000, 1.000] (43056) |
| N$_2$ 2.50 Å | SQuAD round 1 | 0.976 [0.885, 1.191] (326) | 0.999 [0.927, 1.137] (3779) | 1.000 [0.996, 1.004] (40745) |
| N$_2$ 2.50 Å | SQuAD round 2 | 0.998 [0.941, 1.031] (942) | 1.000 [0.956, 1.042] (1832) | 1.000 [0.998, 1.002] (42076) |
| N$_2$ 2.50 Å | SQuAD round 3 | 0.996 [0.961, 1.019] (228) | 1.002 [0.970, 1.032] (2557) | 1.000 [0.999, 1.001] (42065) |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 1 | 0.992 [0.801, 1.026] (587) | 0.999 [0.877, 1.077] (3457) | 1.000 [0.989, 1.007] (40806) |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 2 | 0.997 [0.925, 1.011] (387) | 1.000 [0.969, 1.039] (3011) | 1.000 [1.000, 1.000] (41452) |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 3 | 1.000 [0.953, 1.002] (397) | 1.000 [0.982, 1.024] (1833) | 1.000 [1.000, 1.000] (42620) |
| [2Fe-2S] | SQuAD round 1 | 0.999 [0.997, 1.042] (6582) | 1.001 [0.998, 1.045] (1818) | 1.000 [0.998, 1.001] (36450) |
| [2Fe-2S] | SQuAD round 2 | 1.000 [0.991, 1.077] (1554) | 1.008 [0.999, 1.057] (2570) | 1.000 [0.991, 1.009] (40726) |
| [2Fe-2S] | SQuAD round 3 | 1.000 [0.997, 1.064] (374) | 1.001 [0.991, 1.026] (2548) | 1.000 [0.999, 1.001] (41928) |
| [2Fe-2S] | singlet HCI (AF seed) it. 1 | 1.000 [0.997, 1.075] (1590) | 1.001 [0.992, 1.017] (1708) | 1.000 [0.999, 1.001] (41552) |
| [2Fe-2S] | singlet HCI (AF seed) it. 2 | 1.000 [0.998, 1.060] (446) | 1.000 [0.991, 1.017] (2044) | 1.000 [1.000, 1.000] (42360) |
| [2Fe-2S] | singlet HCI (AF seed) it. 3 | 1.000 [0.997, 1.063] (414) | 1.000 [0.990, 1.017] (1908) | 1.000 [1.000, 1.000] (42528) |

### Enabling pairs (j coupled only to i): count, extra lowering, share HCI would pick next step

| system | reference | pairs | Σ extra lowering (mHa) | largest (mHa) | share of Σ with HCI score > ε |
|---|---|---|---|---|---|
| N$_2$ 1.10 Å | SQuAD round 1 | 11910 | 0.5215 | 0.0084 | 1.000 |
| N$_2$ 1.10 Å | SQuAD round 2 | 573 | 0.0000 | 0.0000 | 0.355 |
| N$_2$ 1.10 Å | SQuAD round 3 | 93 | 0.0000 | 0.0000 | 0.000 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 1 | 7494 | 0.0290 | 0.0026 | 0.992 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 2 | 2112 | 0.0000 | 0.0000 | 0.471 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 3 | 166 | 0.0000 | 0.0000 | 0.000 |
| N$_2$ 2.50 Å | SQuAD round 1 | 10462 | 2.9341 | 0.0524 | 0.998 |
| N$_2$ 2.50 Å | SQuAD round 2 | 406 | 0.0003 | 0.0000 | 0.442 |
| N$_2$ 2.50 Å | SQuAD round 3 | 134 | 0.0000 | 0.0000 | 0.000 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 1 | 11180 | 118.8074 | 8.2630 | 1.000 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 2 | 2455 | 0.0683 | 0.0063 | 0.991 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 3 | 140 | 0.0000 | 0.0000 | 0.000 |
| [2Fe-2S] | SQuAD round 1 | 10800 | 0.0008 | 0.0000 | 0.071 |
| [2Fe-2S] | SQuAD round 2 | 1604 | 0.0000 | 0.0000 | 0.000 |
| [2Fe-2S] | SQuAD round 3 | 120 | 0.0000 | 0.0000 | 0.000 |
| [2Fe-2S] | singlet HCI (AF seed) it. 1 | 0 | – | – | – |
| [2Fe-2S] | singlet HCI (AF seed) it. 2 | 2 | 0.0000 | 0.0000 | 0.000 |
| [2Fe-2S] | singlet HCI (AF seed) it. 3 | 0 | – | – | – |

### SQuAD's next-round additions against the exact top n (n = what SQuAD added)

| system | round | added | recall of the exact top n | exact lowering captured | HCI score's top n captures |
|---|---|---|---|---|---|
| N$_2$ 1.10 Å | 1 | 700 | 0.64 | 0.973 | 1.000 |
| N$_2$ 1.10 Å | 2 | 2754 | 0.50 | 0.411 | 0.997 |
| N$_2$ 1.10 Å | 3 | 471 | 0.05 | 0.140 | 0.977 |
| N$_2$ 2.50 Å | 1 | 1411 | 0.80 | 0.986 | 1.000 |
| N$_2$ 2.50 Å | 2 | 4089 | 0.56 | 0.838 | 0.999 |
| N$_2$ 2.50 Å | 3 | 590 | 0.05 | 0.042 | 0.970 |
| [2Fe-2S] | 1 | 3180 | 0.78 | 0.994 | 0.990 |
| [2Fe-2S] | 2 | 8130 | 0.78 | 0.976 | 0.954 |
| [2Fe-2S] | 3 | 6172 | 0.51 | 0.805 | 0.752 |

### Parent interference |sum_i H_ai c_i| / max_i |H_ai c_i| over the exact top n (1 = one parent)

| system | reference | median [5 %, 95 %] | share < 0.5 (cancel) | share > 2 (add up) |
|---|---|---|---|---|
| N$_2$ 1.10 Å | SQuAD round 1 | 1.00 [0.71, 1.77] | 0.01 | 0.02 |
| N$_2$ 1.10 Å | SQuAD round 2 | 1.60 [0.67, 3.41] | 0.02 | 0.28 |
| N$_2$ 1.10 Å | SQuAD round 3 | 1.84 [0.89, 3.88] | 0.01 | 0.43 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 1 | 1.58 [0.22, 3.22] | 0.11 | 0.24 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 2 | 2.95 [1.13, 6.09] | 0.01 | 0.76 |
| N$_2$ 1.10 Å | singlet HCI (HF seed) it. 3 | 5.04 [3.44, 10.00] | 0.00 | 1.00 |
| N$_2$ 2.50 Å | SQuAD round 1 | 1.00 [0.19, 1.84] | 0.16 | 0.01 |
| N$_2$ 2.50 Å | SQuAD round 2 | 1.05 [0.31, 2.67] | 0.13 | 0.12 |
| N$_2$ 2.50 Å | SQuAD round 3 | 1.00 [0.49, 2.41] | 0.05 | 0.09 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 1 | 1.09 [0.31, 2.11] | 0.12 | 0.07 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 2 | 1.40 [0.38, 3.26] | 0.07 | 0.26 |
| N$_2$ 2.50 Å | singlet HCI (HF seed) it. 3 | 1.95 [1.11, 3.96] | 0.00 | 0.48 |
| [2Fe-2S] | SQuAD round 1 | 1.56 [0.51, 2.47] | 0.05 | 0.11 |
| [2Fe-2S] | SQuAD round 2 | 2.14 [0.26, 3.80] | 0.11 | 0.55 |
| [2Fe-2S] | SQuAD round 3 | 2.13 [0.50, 4.18] | 0.05 | 0.55 |
| [2Fe-2S] | singlet HCI (AF seed) it. 1 | 2.03 [0.50, 4.70] | 0.05 | 0.51 |
| [2Fe-2S] | singlet HCI (AF seed) it. 2 | 2.92 [1.55, 5.21] | 0.00 | 0.84 |
| [2Fe-2S] | singlet HCI (AF seed) it. 3 | 3.25 [2.05, 5.11] | 0.00 | 0.96 |

### Predicted / actual lowering per step, median [min, max] over steps lowering > 1e-7 Ha

| system | trajectory | steps | sum of EN-PT2 of the added | sum of largest-parent EN-PT2 |
|---|---|---|---|---|
| N$_2$ 1.10 Å | squad | 50 | 1.01 [0.97, 1.17] | 0.38 [0.07, 5.31] |
| N$_2$ 1.10 Å | hci_hf_any_spin | 4 | 1.11 [1.02, 1.52] | 0.33 [0.12, 1.52] |
| N$_2$ 1.10 Å | cipsi_hf_any_spin | 4 | 1.12 [1.03, 1.52] | 0.36 [0.27, 1.52] |
| N$_2$ 1.10 Å | hci_hf_singlet_completed | 4 | 1.12 [1.03, 1.52] | 0.33 [0.11, 1.52] |
| N$_2$ 1.10 Å | cipsi_hf_singlet_completed | 4 | 1.12 [1.05, 1.52] | 0.32 [0.14, 1.52] |
| N$_2$ 2.50 Å | squad | 25 | 0.98 [0.50, 1.08] | 1.63 [0.17, 69.18] |
| N$_2$ 2.50 Å | hci_hf_any_spin | 5 | 0.98 [0.46, 16.74] | 2.40 [0.52, 16.74] |
| N$_2$ 2.50 Å | cipsi_hf_any_spin | 5 | 0.93 [0.62, 22.22] | 0.89 [0.27, 22.22] |
| N$_2$ 2.50 Å | hci_hf_singlet_completed | 5 | 1.02 [0.74, 17.80] | 0.71 [0.31, 17.80] |
| N$_2$ 2.50 Å | cipsi_hf_singlet_completed | 5 | 1.05 [0.75, 23.41] | 0.73 [0.22, 23.41] |
| [2Fe-2S] | squad | 10 | 0.94 [0.74, 0.95] | 0.17 [0.11, 0.64] |
| [2Fe-2S] | hci_hf_any_spin | 22 | 0.68 [0.00, 0.96] | 0.22 [0.00, 0.80] |
| [2Fe-2S] | cipsi_hf_any_spin | 24 | 0.58 [0.00, 0.98] | 0.27 [0.00, 1.99] |
| [2Fe-2S] | hci_hf_singlet_completed | 7 | 0.75 [0.00, 0.98] | 0.10 [0.00, 0.44] |
| [2Fe-2S] | cipsi_hf_singlet_completed | 7 | 0.07 [0.00, 0.97] | 0.06 [0.00, 0.68] |
| [2Fe-2S] | hci_af_any_spin | 15 | 0.52 [0.22, 0.96] | 0.24 [0.08, 0.91] |
| [2Fe-2S] | cipsi_af_any_spin | 15 | 0.50 [0.24, 0.94] | 0.43 [0.12, 5.78] |
| [2Fe-2S] | hci_af_singlet_completed | 5 | 0.89 [0.80, 0.96] | 0.21 [0.17, 0.50] |
| [2Fe-2S] | cipsi_af_singlet_completed | 4 | 0.88 [0.80, 0.97] | 0.40 [0.32, 0.48] |

Figures (`figures/`): `trajectories_error_against_dimension.png`, `<system>_selection_curves_from_each_reference_state.png`,
`<system>_predicted_against_actual_lowering_per_step.png`, `scores_against_exact_single_lowering_squad_round_2.png`,
`ranking_summary_exact_lowering_captured.png`, `pt2_against_pt3_total_energies.png`, `pair_lowering_against_sum_of_singles.png`,
`enabling_pairs_against_hci_next_step.png`.

## What HCI's score is here

PyCI `add_hci` (the report's HCI, `experiments/fe2s2_hci_seed_comparison.grow_pyci_hci`) adds a determinant a when
|H_ai c_i| > eps for ANY single determinant i of the current state: the largest single term, no sum over parents (signs
ignored), no energy denominator. Not first-order PT. The report's HCI takes the lowest root of any spin, unrotated.

## Design

- Systems: N2 1.10 A, N2 2.50 A, [2Fe-2S] (10e,10o), one replicate.
- SQuAD: the headline run, replicate 1 (exact PT, eps1 = 1e-12 Ha, eps2 = 1e-3 Ha; b = 1e4 for N2, 1e3 for [2Fe-2S]),
  its stored per-round psi_0 (`round_psi0_*.npz`, before rotation, FCIDUMP orbitals), symlinked in `squad_round_states/`.
- Scores of a candidate a outside the set, from a state psi_0 = sum_i c_i |i> with energy E_0:
  - HCI score max_i |H_ai c_i| (Ha);
  - EN-PT2 r_a^2 / (H_aa - E_0), r_a = sum_i H_ai c_i: CIPSI's criterion (same r_a as SQuAD's exact-PT scorer);
  - "EN-PT2 of the largest parent" (max_i |H_ai c_i|)^2 / (H_aa - E_0): HCI's score on an energy scale;
  - EN-PT3 per candidate t_a sum_{b != a} H_ab t_b, t = r / (E_0 - H_aa) (its sum is E3 of the EN series);
  - exact single lowering: E_0 minus the lowest root after adding a alone and rediagonalizing (bordered secular
    equation in the eigenbasis of H on the set; equal to dense rediagonalization, checked).
- Spin completion ablation (owner): "completed" = every determinant of the chosen determinants' spatial configurations
  is added and the lowest singlet of H + 1 Ha S^2 is solved (SQuAD's and the singlet-HCI option's convention);
  "not completed" = no completion, lowest root of any spin (the report's plain HCI). SQuAD itself always completes
  (spin targeting needs S^2-closed sets), so it has no "not completed" arm.
- CIPSI growth: at each iteration it adds as many determinants (largest EN-PT2) as HCI chose at that iteration, from the
  same seed, so both reach similar sizes per iteration.
- HCI eps, one per system and seed, the converged plain-HCI size nearest SQuAD's final size
  (`choose_hci_thresholds.log`): N2 1.10 A 5e-5 (5,692 vs 6,165), N2 2.50 A 1.5e-4 (6,382 vs 6,804), [2Fe-2S] HF seed
  1e-4 (20,104 vs 18,700), AF seed 7e-5 (16,840).
- Reference states ("both", owner): SQuAD's psi_0 at rounds 1, 2, 3, and the singlet-HCI iterates (HF seed for N2, AF seed
  for [2Fe-2S]) nearest in size to those rounds. From each:
  1. matched step: add the top n of each order (HCI score, EN-PT2, exact single lowering), completed or not, and
     rediagonalize, for n = (1/16 ... 2) x the reference's own step (SQuAD's next round, HCI's next iteration);
  2. ranking of every candidate by each score against its exact single lowering;
  3. pairs among the 300 best single additions: exact lowering of both together against the sum of the two alone;
  4. "enabling" pairs: i among the 50 best, j coupled to i but to nothing in the set (j alone lowers nothing);
  5. EN-PT2 and EN-PT3 totals.
- Roots below psi_0: SQuAD's [2Fe-2S] round 1 state (the 252-determinant seniority-10 sector) is 24 mHa above the lowest
  root of its own set (a high-spin root: direct exchange alone is ferromagnetic). The exact lowerings remove the roots
  below psi_0 before rediagonalizing, so they follow psi_0's root; elsewhere nothing is removed (see logs).

- Plain (any-spin) HCI trajectories are PyCI's own loop (the calls of `grow_pyci_hci`), with the states captured. My
  solver reproduced it on N2 but not on [2Fe-2S] HF seed: there the report's HCI selects with high-spin roots
  (<S^2> = 2.28, 6.92, 5.17, 3.08 at iterations 2-5) and at iteration 4 (11,469 dets) the two lowest roots are degenerate
  (gap < 1e-7 Ha), so the vector, and the next selection, depends on the eigensolver (mine: 12,325 dets at iteration 5,
  PyCI's 12,240). The any-spin CIPSI trajectory uses my solver and has the same ambiguity.
  First [2Fe-2S] attempt, stopped at this check: `logs/fe2s2_stopped_at_the_pyci_check.log`. The N2 results were produced
  before this change; their plain-HCI trajectories matched PyCI's to 1e-13 Ha, so they are the same.

## Checks (in the runner, every system)

- FCI singlet energy = PyCI's lowest root (to 1e-8 Ha); SQuAD's stored energies recomputed from the stored vectors.
- My HCI growth reproduces PyCI's `grow_pyci_hci` and `grow_pyci_hci_singlet` (sizes exactly, energies to 1e-13 Ha).
- Exact single and pair lowerings against dense rediagonalization of the set plus the candidate(s), 9 cases per
  reference state with at most 4,000 determinants and no removed roots (agreement 1e-13 Ha).

## Files

- `selection_scores.py` numerics; `run_selection_score_study.py <system>` one system; `figures_selection_score_study.py`
  figures + the tables below; `choose_hci_thresholds.py` the eps scan.
- `results/<system>/`: `trajectories.npz`, `reference_*.npz`, `provenance.json` (git HEAD, versions, settings, wall time).
- `logs/`, `figures/`.
- Cost: [2Fe-2S] took 3.8 h (13,720 s) and a 26 GB peak memory footprint (6.8 GB resident). The singlet-HCI iterates
  dominate: the dense eigenbasis of 23-25k dets for the exact lowerings (2,274 s at it. 2, 9,349 s at it. 3, under
  memory pressure). N2: 474 s (1.10 A), 554 s (2.50 A).
