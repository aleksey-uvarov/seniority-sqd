"""
selfref_rule_angle_checks.py
============================

Angle-level (no sampling) comparison of the --theta_selfref_rule variants against the oracle
angles, from the CSVs written by generate_angle_conditions.py.

Per (frame, geometry) and per rule it reports, against theta_oracle (oracle_raw):
  * on the HF CSF's own rows (the sampled CSF that is psi_ref; 25 rows):  mean / max |sin^2 t - sin^2 t_oracle|
    and the fraction of rows whose sign(theta) equals sign(theta_oracle);
  * the same two metrics on every row with real oracle weight  c1^2 + c2^2 > 1e-4  (the count is printed;
    the other rows are ratios of numbers below 1e-3 and are excluded);
  * tier counts and how many donor / direct rows change value relative to the default rule (cap);
  * a check that every self-reference theta lies strictly inside (-pi/2, pi/2), and the rows whose sign
    differs from the oracle's.
It also writes the per-row table of the HF rows (pair, V, E_Phi' - E_Phi, E_Phi' - E_FCI, theta per rule,
theta_oracle).

Usage (repo root, after generate_angle_conditions.py):
    python experiments/N2_sweep/n2_pair_amplitude_investigation/selfref_rule_angle_checks.py
Output: selfref_rules/  (angle_checks_summary.csv, hf_rows_<frame>_<mol>.csv, angle_checks.md)
"""

from __future__ import annotations

import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
IN_ROOT = os.path.join(HERE, "angle_conditions")
OUT = os.path.join(HERE, "selfref_rules")

CASES = [("saddle", "n2_1_10"), ("saddle", "n2_1_50"), ("saddle", "n2_2_50"), ("stable", "n2_2_50")]
GEOM_LABEL = {"n2_1_10": "1.10 A", "n2_1_50": "1.50 A", "n2_2_50": "2.50 A"}
WEIGHT_THRESHOLD = 1e-4
RULES = [  # (label, condition folder)
    ("cap (default)", "en_csf"),
    ("raw + seed cap (= arm A)", "en_csf_selfrow_rule_raw_seedcap"),
    ("raw", "en_csf_selfrow_rule_raw"),
    ("mp2", "en_csf_selfrow_rule_mp2"),
    ("mp2, seed cap (G1-iso)", "en_csf_selfrow_rule_mp2_seedcap"),
    ("e0 hf_mp2", "en_csf_selfrow_rule_e0_hf_mp2"),
    ("e0 E_FCI (diag.)", "en_csf_selfrow_rule_e0_fci"),
    ("e0 E_FCI+0.1", "en_csf_selfrow_rule_e0_fci_plus_0p1"),
    ("e0 E_FCI+0.3", "en_csf_selfrow_rule_e0_fci_plus_0p3"),
]
HF_OCC = "2" * 5 + "0" * 5


def load(frame, cond, mol):
    path = os.path.join(IN_ROOT, frame, cond, f"{frame}_{mol}_{cond}.csv")
    if not os.path.exists(path):
        return None
    with open(path) as f:
        return {(r["occ_csf"], int(r["i"]), int(r["a"])): r for r in csv.DictReader(f)}


def metrics(theta, oracle, keys):
    d = np.array([abs(np.sin(theta[k]) ** 2 - np.sin(oracle[k]) ** 2) for k in keys])
    sg = np.array([np.sign(theta[k]) == np.sign(oracle[k]) for k in keys])
    return float(d.mean()), float(d.max()), float(sg.mean())


def main():
    os.makedirs(OUT, exist_ok=True)
    summary, md = [], []
    for frame, mol in CASES:
        oracle_rows = load(frame, "oracle_raw", mol)
        base_rows = load(frame, "en_csf", mol)
        if oracle_rows is None or base_rows is None:
            print(f"[skip] {frame}/{mol}: oracle_raw or en_csf missing")
            continue
        e_fci = json.load(open(os.path.join(IN_ROOT, frame, "oracle_raw", f"manifest_{mol}.json")))["E_fci"]
        theta_or = {k: float(r["theta"]) for k, r in oracle_rows.items()}
        weight = {k: float(r["c1"]) ** 2 + float(r["c2"]) ** 2 for k, r in oracle_rows.items()}
        keys_all = sorted(theta_or)
        keys_w = [k for k in keys_all if weight[k] > WEIGHT_THRESHOLD]
        keys_hf = [k for k in keys_all if k[0] == HF_OCC]
        theta_base = {k: float(r["theta"]) for k, r in base_rows.items()}
        tables = {}
        md.append(f"\n## {frame} frame, {GEOM_LABEL[mol]}   (E_FCI = {e_fci:.8f}; HF rows n = {len(keys_hf)}; "
                  f"rows with oracle weight c1^2 + c2^2 > {WEIGHT_THRESHOLD:g}: {len(keys_w)} of {len(keys_all)})\n")
        md.append("| rule | HF rows: mean / max abs(d sin^2) | HF sign agree | weighted rows: mean / max | sign agree | "
                  "tiers direct/donor/discarded | direct rows changed vs cap | donor rows changed vs cap | note |")
        md.append("|---|---|---|---|---|---|---|---|---|")
        for label, cond in RULES:
            rows = load(frame, cond, mol)
            man_path = os.path.join(IN_ROOT, frame, cond, f"manifest_{mol}.json")
            if rows is None:
                refused = json.load(open(man_path)).get("refused") if os.path.exists(man_path) else None
                md.append(f"| {label} | REFUSED / missing | | | | | | | {refused or 'not generated'} |")
                continue
            th = {k: float(r["theta"]) for k, r in rows.items()}
            tables[cond] = th
            assert set(th) == set(theta_or), f"{cond}: row set differs from oracle_raw"
            hf_ok = all(abs(th[k]) < np.pi / 2 for k in keys_hf)              # strictly inside (-pi/2, pi/2)
            tiers = {t: sum(1 for r in rows.values() if r["tier"] == t) for t in ("direct", "donor", "discarded")}
            chg = {t: sum(1 for k, r in rows.items() if r["tier"] == t and abs(th[k] - theta_base[k]) > 1e-12)
                   for t in ("direct", "donor")}
            mh = metrics(th, theta_or, keys_hf)
            mw = metrics(th, theta_or, keys_w)
            flips = [k for k in keys_hf if np.sign(th[k]) != np.sign(theta_or[k])]
            note = ("" if hf_ok else "SELF-REF THETA OUTSIDE (-pi/2, pi/2)! ") + \
                   (f"sign differs from oracle: {', '.join(f'{k[1]}->{k[2]}' for k in flips)}" if flips else "")
            summary.append(dict(frame=frame, geometry=mol, rule=label, condition=cond,
                                hf_rows=len(keys_hf), hf_mean_dsin2=mh[0], hf_max_dsin2=mh[1], hf_sign_agree=mh[2],
                                weighted_rows=len(keys_w), w_mean_dsin2=mw[0], w_max_dsin2=mw[1], w_sign_agree=mw[2],
                                direct=tiers["direct"], donor=tiers["donor"], discarded=tiers["discarded"],
                                direct_rows_changed_vs_cap=chg["direct"], donor_rows_changed_vs_cap=chg["donor"],
                                selfref_theta_inside_pm_half_pi=hf_ok,
                                hf_rows_sign_differs_from_oracle=";".join(f"{k[1]}->{k[2]}" for k in flips)))
            md.append(f"| {label} | {mh[0]:.4f} / {mh[1]:.4f} | {mh[2]:.0%} | {mw[0]:.4f} / {mw[1]:.4f} | {mw[2]:.0%} | "
                      f"{tiers['direct']}/{tiers['donor']}/{tiers['discarded']} | {chg['direct']} | {chg['donor']} | {note} |")

        # per-row table of the HF rows
        hf_sorted = sorted(keys_hf, key=lambda k: -abs(theta_or[k]))
        path = os.path.join(OUT, f"hf_rows_{frame}_{mol}.csv")
        with open(path, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["pair", "V=<Phi|H|Phi'>", "Ephi'-Ephi", "Ephi'-E_FCI", "theta_oracle"] +
                       [f"theta[{lab}]" for lab, c in RULES if c in tables])
            for k in hf_sorted:
                r = base_rows[k]
                V, dE, e_ia = float(r["H_ref_csf_ia"]), float(r["E_csf_ia"]) - float(r["E_csf"]), float(r["E_csf_ia"])
                w.writerow([f"{k[1]}->{k[2]}", f"{V:.6f}", f"{dE:.6f}", f"{e_ia - e_fci:.6f}", f"{theta_or[k]:.6f}"] +
                           [f"{tables[c][k]:.6f}" for lab, c in RULES if c in tables])
        print(f"[done] {frame}/{mol} -> {path}")

    with open(os.path.join(OUT, "angle_checks_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    with open(os.path.join(OUT, "angle_checks.md"), "w") as f:
        f.write("# Self-reference rule angle checks (theta_oracle = oracle_raw)\n" + "\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
