"""Apply the pre-registered decision rule of the self-reference-rule study to results.jsonl.

A rule "fixes the self-reference problem" if, at saddle 2.50 A,
  (1) its SQD ground state is a singlet (<S^2> < 0.1) in EVERY seed at 1e5, 1e6 and 1e7 shots;
  (2) it beats F (cap) by more than the seed spread at 1e6 and at 1e7 shots:
        mean_err(F) - mean_err(rule) > max(sd(F), sd(rule))      (sd = sample sd over the 5 seeds, error in mHa);
  (3) it is no worse than A at 1.10 A beyond the seed spread, at every shot count:
        mean_err(rule) - mean_err(A) <= max(sd(A), sd(rule)).
Preference: mp2 over e0 unless e0 wins clearly (there: e0 passes and mp2 does not, or both pass and e0's mean error
is lower than mp2's by more than the seed spread at 1e6 and 1e7 shots).  G1 vs G1i (mp2 with / without the seeding
change) says whether the donor seeding dominates the effect.

    python study_amplitudes/selfref_rule_decision.py            # saddle frame results (main);
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
EXP = os.path.join(ROOT, "experiments/N2_sweep/oracle_fci_angles")
RULES = {"G1": "mp2", "G2": "e0 (E_HF + MP2)", "G2d": "e0 (E_FCI, diagnostic)", "G1i": "mp2, direct rows only", "Ab": "raw everywhere"}
SHOTS = [10_000, 100_000, 1_000_000, 10_000_000]


def cell(rows, geom, arm, shots):
    r = [x for x in rows if x["geom"] == geom and x["arm"] == arm and x["shots"] == shots]
    e = np.array([x["err_mHa"] for x in r])
    return dict(n=len(r), mean=e.mean() if len(e) else np.nan, sd=e.std(ddof=1) if len(e) > 1 else np.nan,
                singlets=sum(1 for x in r if x["S2"] is not None and x["S2"] < 0.1))


def judge(rows, arm):
    res = {}
    ok1 = all(cell(rows, "n2_2_50", arm, n)["singlets"] == cell(rows, "n2_2_50", arm, n)["n"] == 5
              for n in SHOTS[1:])
    res["(1) singlet in every seed from 1e5"] = ok1
    ok2, det2 = True, []
    for n in SHOTS[2:]:
        f, g = cell(rows, "n2_2_50", "F", n), cell(rows, "n2_2_50", arm, n)
        gain, spread = f["mean"] - g["mean"], max(f["sd"], g["sd"])
        det2.append(f"{n:.0e}: F-G = {gain:+.3f} vs spread {spread:.3f}")
        ok2 &= gain > spread
    res["(2) beats F beyond spread at 1e6, 1e7  [" + "; ".join(det2) + "]"] = ok2
    ok3, det3 = True, []
    for n in SHOTS:
        a, g = cell(rows, "n2_1_10", "A", n), cell(rows, "n2_1_10", arm, n)
        worse, spread = g["mean"] - a["mean"], max(a["sd"], g["sd"])
        det3.append(f"{n:.0e}: G-A = {worse:+.3f} vs spread {spread:.3f}")
        ok3 &= worse <= spread
    res["(3) no worse than A at 1.10 A beyond spread  [" + "; ".join(det3) + "]"] = ok3
    return res


def main():
    rows = [json.loads(l) for l in open(os.path.join(EXP, "results.jsonl"))]
    out = ["# Decision rule, saddle frame (2.50 A main, 1.10 A control)\n"]
    verdict = {}
    for arm in ("G1", "G2", "G2d"):
        r = judge(rows, arm)
        verdict[arm] = all(r.values())
        out.append(f"## {arm}: {RULES[arm]}  ->  {'FIXES the problem' if verdict[arm] else 'does NOT fix it'}")
        out += [f"- {'PASS' if v else 'FAIL'}  {k}" for k, v in r.items()]
        out.append("")
    out.append("## G1 vs G1i (does the donor seeding dominate?), 2.50 A saddle, error mHa mean +- sd (singlets/5)")
    for n in SHOTS:
        a, b = cell(rows, "n2_2_50", "G1", n), cell(rows, "n2_2_50", "G1i", n)
        out.append(f"- {n:.0e}: G1 {a['mean']:.3f} +- {a['sd']:.3f} ({a['singlets']}/5)   G1i {b['mean']:.3f} +- {b['sd']:.3f} "
                   f"({b['singlets']}/5)")
    e0_clear = all(cell(rows, "n2_2_50", "G1", n)["mean"] - cell(rows, "n2_2_50", "G2", n)["mean"] >
                   max(cell(rows, "n2_2_50", "G1", n)["sd"], cell(rows, "n2_2_50", "G2", n)["sd"])
                   for n in SHOTS[2:])
    if verdict["G1"] and verdict["G2"]:
        pref = "e0 (G2): both pass and e0 wins clearly at 1e6 and 1e7" if e0_clear else "mp2 (G1): both pass, e0 does not win clearly"
    elif verdict["G1"]:
        pref = "mp2 (G1): passes, and is simpler (no new parameter)"
    elif verdict["G2"]:
        pref = "e0 (G2): passes, mp2 does not"
    else:
        pref = "no rule passes the pre-registered rule"
    out.append("\n## Preference: " + pref)
    text = "\n".join(out)
    with open(os.path.join(EXP, "selfref_decision.md"), "w") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
