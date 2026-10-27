"""Per-iteration micro-CASSCF energies from sweep records: how much of the 20-iteration gain is in the first k."""
import glob, json, re, sys, csv
import numpy as np

ITER = re.compile(r"\[micro-CASSCF\] iter (\d+): E=(-?\d+\.\d+)")
roots = sys.argv[1:]
rows = []
for root in roots:
    for path in glob.glob(f"{root}/**/param_sweep_results*.jsonl", recursive=True):
        if "sampleonly" in path:
            continue
        with open(path) as fh:
            for line in fh:
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                text = json.dumps(rec)
                energies = [float(e) for _, e in ITER.findall(text.replace("\\n", "\n"))]
                if len(energies) < 2:
                    continue
                e = np.array(energies)
                cfg = rec.get("config", {})
                rows.append(dict(path=path, shots=cfg.get("shots"), n_iter=len(e),
                                 gain_total_mHa=1e3 * (e[0] - e[-1]),
                                 left_after_5_mHa=1e3 * (e[min(4, len(e) - 1)] - e[-1]),
                                 left_after_10_mHa=1e3 * (e[min(9, len(e) - 1)] - e[-1]),
                                 last_step_mHa=1e3 * (e[-2] - e[-1])))
out = "/private/tmp/claude-501/-Users-rodrigo-Desktop-my-repos-seniority-sqd/cbae7e53-64f1-4b76-8151-ef4040ef8c64/scratchpad/rotation/rotation_convergence.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
a = {k: np.array([r[k] for r in rows], float) for k in rows[0] if k != "path"}
print(f"records {len(rows)}; n_iter values {sorted(set(a['n_iter'].astype(int)))}")
for k in ("gain_total_mHa", "left_after_5_mHa", "left_after_10_mHa", "last_step_mHa"):
    q = np.percentile(a[k], [0, 50, 90, 100])
    print(f"{k:20s} min {q[0]:.4f} median {q[1]:.4f} p90 {q[2]:.4f} max {q[3]:.4f}")
