"""Pooled tests for the tractable arms: geometric mean of all (cell, replicate) ratios per family and R, bootstrap over
seeds (a seed = one (group, replicate): it carries every shots value and both R), sign tests, and a check of how much the
'same seed' pairing reduces the spread."""
import sys, itertools
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import numpy as np, pandas as pd
from math import comb
HERE = __file__.rsplit("/", 1)[0]
rng = np.random.default_rng(20261117)
ref = pd.read_pickle(f"{HERE}/records.pkl")
ref = ref[ref.arm == "reference"]

def binom_two_sided(k, n):
    p = sum(comb(n, i) for i in range(n + 1) if comb(n, i) <= comb(n, k)) / 2 ** n
    return min(1.0, p)

for arm in ["tractable__two_state_lowering_vs_own_csf", "tractable__fermi_level_distance", "uniform_shots_over_active_states"]:
    j = pd.read_pickle(f"{HERE}/pairs_{arm}.pkl")
    j["lr"] = np.log(j.ratio)
    j["unit"] = j.group + "/" + j.rep.astype(str)
    print("\n" + "=" * 100 + f"\n{arm}: ratio = error(arm) / error(reference), after rotation")
    for fam in ["fe2s2_10o", "n2_10o"]:
        for R in (3, 5, "both"):
            s = j[(j.family == fam)] if R == "both" else j[(j.family == fam) & (j.R == R)]
            gm = np.exp(s.lr.mean())
            units = sorted(s.unit.unique())
            per_unit = s.groupby("unit").lr.mean()
            groups = sorted(s.group.unique())  # bootstrap over seeds, stratified by group (own 3 seeds each)
            # (vectorised version)
            sums = s.groupby("unit").lr.sum(); cnts = s.groupby("unit").lr.count()
            boots = []
            for _ in range(10000):
                tot = n = 0
                for g in groups:
                    us = [u for u in units if u.startswith(g + "/")]
                    pick = rng.choice(us, size=len(us), replace=True)
                    tot += sums.loc[pick].sum(); n += cnts.loc[pick].sum()
                boots.append(tot / n)
            lo, hi = np.exp(np.percentile(boots, [2.5, 97.5]))
            # exact range over all multisets when only 3 seeds
            n_up = int((s.ratio > 1).sum()); n_all = len(s)
            seeds_up = int((per_unit > 0).sum())
            # t interval on seed means (cluster level)
            m, sd, k = per_unit.mean(), per_unit.std(ddof=1), len(per_unit)
            from scipy import stats
            tcrit = stats.t.ppf(0.975, k - 1)
            tlo, thi = np.exp(m - tcrit * sd / np.sqrt(k)), np.exp(m + tcrit * sd / np.sqrt(k))
            print(f"  {fam} R={R}: n ratios {n_all}; GM {gm:.3f}; bootstrap 95% over {k} seeds [{lo:.3f}, {hi:.3f}];"
                  f" t-interval on {k} seed means [{tlo:.3f}, {thi:.3f}]; ratios > 1: {n_up} of {n_all}"
                  f" (sign test p = {binom_two_sided(n_up, n_all):.3f}, treats ratios as independent);"
                  f" seeds with GM > 1: {seeds_up} of {k}; per-seed GMs: {' '.join(f'{np.exp(v):.3f}' for v in per_unit.values)}")
    # pairing check: SD of log paired ratio within a cell vs sqrt(2) * SD of log reference error within a cell (reps 1-3)
    r3 = ref[ref.rep <= 3].copy(); r3["le"] = np.log(r3.err_after_mHa)
    CELL = ["family", "group", "shots", "R"]
    sd_ref = r3.groupby(CELL).le.std(ddof=1)
    sd_pair = j.groupby(CELL).lr.std(ddof=1)
    j["le_arm"] = np.log(j.err_after_mHa_arm)
    sd_arm = j.groupby(CELL).le_arm.std(ddof=1)
    # correlation between log error of arm and of reference across replicates within a cell (centered)
    j["le_ref"] = np.log(j.err_after_mHa_ref)
    cen = j.copy()
    cen["a"] = cen.le_arm - cen.groupby(CELL).le_arm.transform("mean")
    cen["b"] = cen.le_ref - cen.groupby(CELL).le_ref.transform("mean")
    for fam in ["fe2s2_10o", "n2_10o"]:
        c = cen[cen.family == fam]
        rho = (c.a * c.b).sum() / np.sqrt((c.a ** 2).sum() * (c.b ** 2).sum())
        rms = lambda x: float(np.sqrt((x ** 2).mean()))
        print(f"  pairing check {fam}: RMS within-cell SD of log error: reference {rms(sd_ref.xs(fam, level='family')):.3f},"
              f" arm {rms(sd_arm.xs(fam, level='family')):.3f}; of the paired log ratio {rms(sd_pair.xs(fam, level='family')):.3f};"
              f" unpaired expectation sqrt(ref^2 + arm^2) = {np.sqrt(rms(sd_ref.xs(fam, level='family'))**2 + rms(sd_arm.xs(fam, level='family'))**2):.3f};"
              f" within-cell correlation of log errors across seeds rho = {rho:.2f}")
