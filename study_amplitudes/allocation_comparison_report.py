"""Per (arm, allocation, geometry, shots) table + the two questions of the MP2-vs-en-csf comparison.

Reads results.jsonl of the PAIRED runs (per-state seeding, same seeds 11..55 in every arm):
    <frame dir>/paired_uniform/results.jsonl            uniform allocation
    <frame dir>/paired_adaptive_en_noamp_9rounds/results.jsonl   9 adaptive rounds, `en` scorer, no qSense amplitudes
and writes <frame dir>/allocation_comparison.md.

Per cell: error vs singlet FCI (mHa, mean +- sd over seeds), singlet fraction (ground state <S^2> < 0.1), lowest-singlet
error (of the 6 lowest roots of the same subspace; n/a = none of them is a singlet), mean dimension; for adaptive
runs also the shot fractions of the FINAL round by the states' leading seniority and how many states were funded.

Questions (per geometry and shots, both allocations):
  (a) does F beat M?  paired differences d_s = err_M(seed s) - err_F(seed s); "F wins" when mean(d) > 0 and
      |mean(d)| > sd(d)/sqrt(n) * 2 (about 2 standard errors of the paired difference), "M wins" symmetrically, else tie.
      Whether adaptive changes the ranking = whether that verdict differs between the two allocations.
  (b) how close is U to the best arm?  best = the arm with the lowest mean error among F, M, C, U, D at that
      (geometry, shots, allocation) EXCLUDING the oracle C (a reference, not a method); reported as U - best in mHa
      and as a ratio, with the best arm's name.
"""
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
EXP = os.path.join(ROOT, "experiments/N2_sweep/oracle_fci_angles")
SHOTS = [10_000, 100_000, 1_000_000, 10_000_000]
ARMS = ["F", "M", "U", "D", "C", "A"]
ALLOCS = {"uniform": "paired_uniform", "adaptive": "paired_adaptive_en_noamp_9rounds"}
GEOM = {"n2_1_10": "1.10 A", "n2_1_50": "1.50 A", "n2_2_50": "2.50 A"}


def load(frame_dir):
    out = {}
    for alloc, sub in ALLOCS.items():
        path = os.path.join(frame_dir, sub, "results.jsonl")
        if os.path.exists(path):
            out[alloc] = [json.loads(l) for l in open(path)]
    return out


def cell(rows, geom, arm, shots):
    return sorted((r for r in rows if r["geom"] == geom and r["arm"] == arm and r["shots"] == shots),
                  key=lambda r: r["seed"])


def write_csvs(frame_dir, data):
    """allocation_comparison_cells.csv (one row per arm/allocation/geometry/shots) and
    allocation_comparison_seeds.csv (one row per run)."""
    import csv
    secs = ["0", "2", "4", "6"]
    with open(os.path.join(frame_dir, "allocation_comparison_seeds.csv"), "w", newline="") as f1, \
            open(os.path.join(frame_dir, "allocation_comparison_cells.csv"), "w", newline="") as f2:
        w1, w2 = csv.writer(f1), csv.writer(f2)
        w1.writerow(["allocation", "geometry", "arm", "shots", "seed", "err_mHa", "S2", "is_singlet", "err_lowest_singlet_mHa",
                     "n_dets", "final_round_funded_states"] + [f"final_round_shot_frac_sen{k}" for k in secs])
        w2.writerow(["allocation", "geometry", "arm", "shots", "n_seeds", "err_mHa_mean", "err_mHa_sd", "singlet_fraction",
                     "err_lowest_singlet_mHa_mean", "n_seeds_with_singlet_root", "n_dets_mean", "funded_states_mean"] +
                    [f"final_round_shot_frac_sen{k}_mean" for k in secs])
        for alloc, rows in data.items():
            for geom in GEOM:
                for arm in ARMS:
                    for n in SHOTS:
                        c = cell(rows, geom, arm, n)
                        if not c:
                            continue
                        for r in c:
                            fr = r.get("final_round") or {}
                            fr_ = fr.get("frac", {})
                            w1.writerow([alloc, geom, arm, n, r["seed"], r["err_mHa"], r["S2"],
                                         int(r["S2"] is not None and r["S2"] < 0.1), r.get("err_singlet_mHa"), r["n_dets"],
                                         fr.get("funded_states")] + [fr_.get(k) for k in secs])
                        e = np.array([r["err_mHa"] for r in c])
                        es = [r["err_singlet_mHa"] for r in c if r.get("err_singlet_mHa") is not None]
                        frs = [r["final_round"] for r in c if r.get("final_round")]
                        w2.writerow([alloc, geom, arm, n, len(c), e.mean(), e.std(ddof=1) if len(c) > 1 else 0.0,
                                     sum(1 for r in c if r["S2"] is not None and r["S2"] < 0.1) / len(c),
                                     np.mean(es) if es else None, len(es), np.mean([r["n_dets"] for r in c]),
                                     np.mean([f["funded_states"] for f in frs]) if frs else None] +
                                    [np.mean([f["frac"].get(k, 0.0) or 0.0 for f in frs]) if frs else None for k in secs])


def main():
    frame_dir = EXP
    data = load(frame_dir)
    lines = []
    for geom in GEOM:
        for alloc, rows in data.items():
            if not any(r["geom"] == geom for r in rows):
                continue
            lines.append(f"\n### {GEOM[geom]}, {alloc} allocation (paired seeds; error = E_SQD - E_FCI[singlet], mHa)\n")
            extra = " final-round shot fraction by seniority 0/2/4/6 (funded states) |" if alloc == "adaptive" else ""
            lines.append("| arm | shots | n | error mHa mean +- sd | singlet | lowest-singlet error mHa | dims |" + extra)
            lines.append("|---|---|---|---|---|---|---|" + ("---|" if extra else ""))
            for arm in ARMS:
                for n in SHOTS:
                    c = cell(rows, geom, arm, n)
                    if not c:
                        continue
                    e = np.array([r["err_mHa"] for r in c])
                    es = [r["err_singlet_mHa"] for r in c if r.get("err_singlet_mHa") is not None]
                    sing = sum(1 for r in c if r["S2"] is not None and r["S2"] < 0.1)
                    row = (f"| {arm} | {n:.0e} | {len(c)} | {e.mean():.3f} +- {e.std(ddof=1) if len(c) > 1 else 0:.3f} | "
                           f"{sing}/{len(c)} | {('%.3f' % np.mean(es)) + ('' if len(es) == len(c) else f' ({len(es)}/{len(c)})') if es else 'n/a'} "
                           f"| {np.mean([r['n_dets'] for r in c]):.0f} |")
                    if alloc == "adaptive":
                        fr = [r.get("final_round") for r in c if r.get("final_round")]
                        if fr:
                            secs = ["0", "2", "4", "6"]
                            m = [np.mean([f["frac"].get(s_, 0.0) or 0.0 for f in fr]) for s_ in secs]
                            row += f" {'/'.join(f'{x:.2f}' for x in m)} ({np.mean([f['funded_states'] for f in fr]):.0f}) |"
                        else:
                            row += " n/a |"
                    lines.append(row)

    lines.append("\n## (a) F vs M: paired per-seed difference d = err_M - err_F (mHa); positive = F better\n")
    lines.append("| geometry | allocation | shots | mean d +- se | verdict |")
    lines.append("|---|---|---|---|---|")
    verdicts = {}
    for geom in GEOM:
        for alloc, rows in data.items():
            for n in SHOTS:
                f, m = cell(rows, geom, "F", n), cell(rows, geom, "M", n)
                if not f or not m or [r["seed"] for r in f] != [r["seed"] for r in m]:
                    continue
                d = np.array([b["err_mHa"] - a["err_mHa"] for a, b in zip(f, m)])
                se = d.std(ddof=1) / np.sqrt(len(d))
                v = "F wins" if d.mean() > 2 * se else "M wins" if d.mean() < -2 * se else "tie"
                verdicts[(geom, alloc, n)] = v
                lines.append(f"| {GEOM[geom]} | {alloc} | {n:.0e} | {d.mean():+.3f} +- {se:.3f} | {v} |")
    changed = [(g, n) for (g, a, n) in verdicts if a == "uniform" and (g, "adaptive", n) in verdicts
               and verdicts[(g, "uniform", n)] != verdicts[(g, "adaptive", n)]]
    lines.append("\nRanking changes between uniform and adaptive: " +
                 (", ".join(f"{GEOM[g]} {n:.0e}" for g, n in changed) if changed else "none (where both were run)"))

    lines.append("\n## (b) U against the best non-oracle arm (F, M, U, D)\n")
    lines.append("| geometry | allocation | shots | U error | best arm | best error | U - best (mHa) | U / best |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for geom in GEOM:
        for alloc, rows in data.items():
            for n in SHOTS:
                means = {a: np.mean([r["err_mHa"] for r in cell(rows, geom, a, n)]) for a in ("F", "M", "U", "D")
                         if cell(rows, geom, a, n)}
                if "U" not in means or len(means) < 2:
                    continue
                best = min(means, key=means.get)
                lines.append(f"| {GEOM[geom]} | {alloc} | {n:.0e} | {means['U']:.3f} | {best} | {means[best]:.3f} | "
                             f"{means['U'] - means[best]:+.3f} | {means['U'] / means[best]:.2f} |")
    write_csvs(frame_dir, data)
    text = "\n".join(lines)
    with open(os.path.join(frame_dir, "allocation_comparison.md"), "w") as fh:
        fh.write(text)
    print(text)


if __name__ == "__main__":
    main()
