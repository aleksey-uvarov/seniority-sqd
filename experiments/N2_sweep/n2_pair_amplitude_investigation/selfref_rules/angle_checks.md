# Self-reference rule angle checks (theta_oracle = oracle_raw)

## saddle frame, 1.10 A   (E_FCI = -109.04823164; HF rows n = 25; rows with oracle weight c1^2 + c2^2 > 0.0001: 181 of 3475)

| rule | HF rows: mean / max abs(d sin^2) | HF sign agree | weighted rows: mean / max | sign agree | tiers direct/donor/discarded | direct rows changed vs cap | donor rows changed vs cap | note |
|---|---|---|---|---|---|---|---|---|
| cap (default) | 0.0012 / 0.0112 | 100% | 0.0057 / 0.2422 | 91% | 32/3061/382 | 0 | 0 |  |
| raw + seed cap (= arm A) | 0.0012 / 0.0112 | 100% | 0.0057 / 0.2422 | 91% | 32/3061/382 | 0 | 0 |  |
| raw | 0.0012 / 0.0112 | 100% | 0.0057 / 0.2422 | 91% | 32/3061/382 | 0 | 0 |  |
| mp2 | 0.0006 / 0.0060 | 100% | 0.0059 / 0.2422 | 91% | 32/3061/382 | 25 | 2770 |  |
| mp2, seed cap (G1-iso) | 0.0006 / 0.0060 | 100% | 0.0056 / 0.2422 | 91% | 32/3061/382 | 25 | 0 |  |
| e0 hf_mp2 | 0.0009 / 0.0090 | 100% | 0.0057 / 0.2422 | 91% | 32/3061/382 | 25 | 2770 |  |
| e0 E_FCI (diag.) | 0.0007 / 0.0064 | 100% | 0.0056 / 0.2422 | 91% | 32/3061/382 | 25 | 2770 |  |
| e0 E_FCI+0.1 | 0.0012 / 0.0111 | 100% | 0.0057 / 0.2422 | 91% | 32/3061/382 | 25 | 2770 |  |
| e0 E_FCI+0.3 | 0.0028 / 0.0277 | 100% | 0.0064 / 0.2422 | 91% | 32/3061/382 | 25 | 2770 |  |

## saddle frame, 1.50 A   (E_FCI = -108.92301972; HF rows n = 25; rows with oracle weight c1^2 + c2^2 > 0.0001: 221 of 3475)

| rule | HF rows: mean / max abs(d sin^2) | HF sign agree | weighted rows: mean / max | sign agree | tiers direct/donor/discarded | direct rows changed vs cap | donor rows changed vs cap | note |
|---|---|---|---|---|---|---|---|---|
| cap (default) | 0.0119 / 0.1297 | 100% | 0.0353 / 0.9928 | 80% | 36/3245/194 | 0 | 0 |  |
| raw + seed cap (= arm A) | 0.0119 / 0.1297 | 100% | 0.0353 / 0.9928 | 80% | 36/3245/194 | 0 | 0 |  |
| raw | 0.0119 / 0.1297 | 100% | 0.0353 / 0.9928 | 80% | 36/3245/194 | 0 | 0 |  |
| mp2 | 0.0020 / 0.0230 | 100% | 0.0323 / 0.9928 | 80% | 36/3245/194 | 25 | 2770 |  |
| mp2, seed cap (G1-iso) | 0.0020 / 0.0230 | 100% | 0.0342 / 0.9928 | 80% | 36/3245/194 | 25 | 0 |  |
| e0 hf_mp2 | 0.0061 / 0.0649 | 100% | 0.0327 / 0.9928 | 80% | 36/3245/194 | 25 | 2770 |  |
| e0 E_FCI (diag.) | 0.0017 / 0.0168 | 100% | 0.0315 / 0.9928 | 80% | 36/3245/194 | 25 | 2770 |  |
| e0 E_FCI+0.1 | 0.0040 / 0.0417 | 100% | 0.0320 / 0.9928 | 80% | 36/3245/194 | 25 | 2770 |  |
| e0 E_FCI+0.3 | 0.0148 / 0.1566 | 100% | 0.0366 / 0.9928 | 80% | 36/3245/194 | 25 | 2770 |  |

## saddle frame, 2.50 A   (E_FCI = -108.75703369; HF rows n = 25; rows with oracle weight c1^2 + c2^2 > 0.0001: 245 of 3475)

| rule | HF rows: mean / max abs(d sin^2) | HF sign agree | weighted rows: mean / max | sign agree | tiers direct/donor/discarded | direct rows changed vs cap | donor rows changed vs cap | note |
|---|---|---|---|---|---|---|---|---|
| cap (default) | 0.0668 / 0.3354 | 68% | 0.0678 / 0.9949 | 65% | 58/3223/194 | 0 | 0 | sign differs from oracle: 2->5, 2->6, 3->5, 3->6, 3->7, 4->5, 4->6, 4->7 |
| raw + seed cap (= arm A) | 0.1471 / 0.7965 | 68% | 0.0760 / 0.9949 | 65% | 58/3223/194 | 5 | 0 | sign differs from oracle: 2->5, 2->6, 3->5, 3->6, 3->7, 4->5, 4->6, 4->7 |
| raw | 0.1471 / 0.7965 | 68% | 0.1115 / 0.9949 | 65% | 58/3223/194 | 5 | 480 | sign differs from oracle: 2->5, 2->6, 3->5, 3->6, 3->7, 4->5, 4->6, 4->7 |
| mp2 | 0.0225 / 0.1672 | 100% | 0.0612 / 0.9949 | 81% | 58/3223/194 | 25 | 2770 |  |
| mp2, seed cap (G1-iso) | 0.0225 / 0.1672 | 100% | 0.0633 / 0.9949 | 69% | 58/3223/194 | 25 | 0 |  |
| e0 hf_mp2 | 0.0614 / 0.3205 | 100% | 0.0605 / 0.9949 | 81% | 58/3223/194 | 25 | 2770 |  |
| e0 E_FCI (diag.) | 0.0274 / 0.2014 | 100% | 0.0646 / 0.9949 | 81% | 58/3223/194 | 25 | 2770 |  |
| e0 E_FCI+0.1 | 0.0235 / 0.1867 | 100% | 0.0623 / 0.9949 | 81% | 58/3223/194 | 25 | 2770 |  |
| e0 E_FCI+0.3 | 0.0117 / 0.1338 | 100% | 0.0528 / 0.9949 | 81% | 58/3223/194 | 25 | 2770 |  |

## stable frame, 2.50 A   (E_FCI = -108.72671532; HF rows n = 25; rows with oracle weight c1^2 + c2^2 > 0.0001: 135 of 3475)

| rule | HF rows: mean / max abs(d sin^2) | HF sign agree | weighted rows: mean / max | sign agree | tiers direct/donor/discarded | direct rows changed vs cap | donor rows changed vs cap | note |
|---|---|---|---|---|---|---|---|---|
| cap (default) | 0.1772 / 0.9968 | 84% | 0.2118 / 0.9975 | 62% | 105/3176/194 | 0 | 0 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
| raw + seed cap (= arm A) | 0.1813 / 0.9968 | 84% | 0.2118 / 0.9975 | 62% | 105/3176/194 | 1 | 0 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
| raw | 0.1813 / 0.9968 | 84% | 0.2156 / 0.9975 | 62% | 105/3176/194 | 1 | 68 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
| mp2 | 0.1669 / 0.9990 | 84% | 0.2075 / 0.9997 | 62% | 105/3176/194 | 25 | 2770 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
| mp2, seed cap (G1-iso) | 0.1669 / 0.9990 | 84% | 0.2118 / 0.9990 | 62% | 105/3176/194 | 25 | 0 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
| e0 hf_mp2 | 0.1683 / 0.9977 | 84% | 0.2047 / 0.9984 | 62% | 105/3176/194 | 25 | 2770 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
| e0 E_FCI (diag.) | 0.1659 / 0.9987 | 84% | 0.2066 / 0.9994 | 62% | 105/3176/194 | 25 | 2770 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
| e0 E_FCI+0.1 | 0.1643 / 0.9985 | 84% | 0.2049 / 0.9992 | 62% | 105/3176/194 | 25 | 2770 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
| e0 E_FCI+0.3 | 0.1700 / 0.9974 | 84% | 0.2060 / 0.9982 | 62% | 105/3176/194 | 25 | 2770 | sign differs from oracle: 2->7, 2->8, 3->6, 3->9 |
