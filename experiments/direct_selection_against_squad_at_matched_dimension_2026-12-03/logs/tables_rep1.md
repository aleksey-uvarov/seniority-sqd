### Matched step from SQuAD's own psi_0 (error after the step, mHa; direct = whole configurations in EN-PT2 order)

| system | rep | round | reference dets | SQuAD added | SQuAD | direct added (<= / >=) | direct (<= / >=) | SQuAD / direct(>=) |
|---|---|---|---|---|---|---|---|---|
| N$_2$ 1.10 Å | 1 | 1 | 23 | 700 | 1.855 | 699 / 705 | 0.641 / 0.639 | 2.9 |
| N$_2$ 1.10 Å | 1 | 2 | 723 | 2754 | 1.114 | 2741 / 2761 | 0.034 / 0.034 | 33.2 |
| N$_2$ 1.10 Å | 1 | 3 | 3477 | 471 | 0.960 | 471 / 471 | 0.061 / 0.061 | 15.7 |
| N$_2$ 2.50 Å | 1 | 1 | 56 | 1411 | 4.979 | 1406 / 1412 | 4.535 / 4.535 | 1.1 |
| N$_2$ 2.50 Å | 1 | 2 | 1467 | 4089 | 0.971 | 4083 / 4103 | 0.031 / 0.031 | 31.4 |
| N$_2$ 2.50 Å | 1 | 3 | 5556 | 590 | 0.934 | 590 / 590 | 0.050 / 0.050 | 18.9 |
| [2Fe-2S] | 1 | 1 | 252 | 3180 | 3.660 | 3180 / 3180 | 3.531 / 3.531 | 1.0 |
| [2Fe-2S] | 1 | 2 | 3432 | 8130 | 0.395 | 8126 / 8146 | 0.330 / 0.329 | 1.2 |
| [2Fe-2S] | 1 | 3 | 11562 | 6172 | 0.118 | 6160 / 6180 | 0.063 / 0.063 | 1.9 |

### Every round: how often the direct step (<= SQuAD's count) ends lower; matched-trajectory end point

| system | rep | rounds | direct (<=) lower | SQuAD final dets / error (mHa) | direct trajectory (total <= SQuAD after every round) dets / error (mHa) |
|---|---|---|---|---|---|
| N$_2$ 1.10 Å | 1 | 54 | 54 | 6165 / 0.1399 | 6162 / 0.0047 |
| N$_2$ 2.50 Å | 1 | 25 | 25 | 6804 / 0.5562 | 6789 / 0.0110 |
| [2Fe-2S] | 1 | 12 | 6 | 18700 / 0.0983 | 18688 / 0.0461 |

### SQuAD's newly drawn determinants by initial residual r_a = <a|H|psi_0> (summed over rounds)

| system | rep | drawn new | nonzero r_a | zero: no H connection | zero: zero-coefficient parents only | zero: cancellation | completion-only dets (nonzero / zero r_a) | largest |r_a| called zero / smallest nonzero (Ha) |
|---|---|---|---|---|---|---|---|---|
| N$_2$ 1.10 Å | 1 | 1895 | 1837 | 54 | 0 | 4 | 4143 / 104 | 2.3e-17 / 1.3e-09 |
| N$_2$ 2.50 Å | 1 | 3294 | 3242 | 52 | 0 | 0 | 3298 / 156 | 0.0e+00 / 1.2e-09 |
| [2Fe-2S] | 1 | 7024 | 7024 | 0 | 0 | 0 | 11424 / 0 | 0.0e+00 / 7.4e-08 |

### Energy change (mHa) of each group of drawn determinants, completed to whole configurations, rounds with any zero-r_a draw

| system | rep | round | nonzero group: dets / ΔE | zero group: dets / ΔE | together: dets / ΔE | together − sum |
|---|---|---|---|---|---|---|
| N$_2$ 1.10 Å | 1 | 1 | 552 / -39.6121 | 148 / 2.84e-11 | 700 / -39.6233 | -0.0112 |
| N$_2$ 2.50 Å | 1 | 1 | 1345 / -150.2356 | 66 / 5.68e-11 | 1411 / -150.2561 | -0.0204 |
| N$_2$ 2.50 Å | 1 | 2 | 4001 / -4.0080 | 120 / -9.29e-07 | 4089 / -4.0080 | -0.0000 |

### Classical work per round, median [max] over rounds (same r_a vector feeds SQuAD's Eq. 9/12 and the direct ranking)

| system | rep | candidates scored | nonzero terms H_ai c_i | residual (s) | rank + group (s) |
|---|---|---|---|---|---|
| N$_2$ 1.10 Å | 1 | 10281 [12644] | 1884217 [2035780] | 0.034 [0.054] | 0.492 [0.631] |
| N$_2$ 2.50 Å | 1 | 23279 [24746] | 2878297 [2983135] | 0.041 [0.076] | 1.322 [1.562] |
| [2Fe-2S] | 1 | 44888 [55384] | 10061219 [10093454] | 0.134 [0.223] | 7.780 [8.657] |
