import re, glob
import pandas as pd
pd.set_option("display.width", 250)
ROOT = "/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/"
T = pd.read_csv("timings.csv", low_memory=False)
T = T[T.kind == "sample"]
rows = []
for exp in ["N2_14o_sweep_end_to_end_2026-10-21", "Fe2S2_sweep_end_to_end_2026-10-21", "N2_sweep_end_to_end_2026-10-22"]:
    for f in glob.glob(ROOT + exp + "/*/*/replicate_1/en/**/scorer_diagnostics*_scoreren_*.csv", recursive=True):
        arm = f.split(exp + "/")[1].split("/")[0]
        if not ("residual_norm_1e-6" in arm or "all_states" in arm):
            continue
        if False:
            continue
        d = pd.read_csv(f)
        rs = pd.read_csv(f.replace("scorer_diagnostics", "round_summary"))
        shots = int(re.search(r"_shots(\d+)_", f).group(1)); R = int(re.search(r"_rounds(\d+)_", f).group(1))
        geo = re.search(r"scorer_diagnostics_(\w+?)_ccpvdz|scorer_diagnostics_(fe2s2)", f)
        cand = d.groupby("round").candidates.sum()
        # scorer in round r uses psi0 of round r-1 (bag after round r-1)
        bag_prev = rs.set_index("round").cumulative_unique_dets.shift(1)
        work = sum(cand[r] * bag_prev[r] for r in cand.index)
        rows.append(dict(exp=exp[:10], arm=arm[-40:], file=f.split("/")[-1][:40], shots=shots, R=R,
                         cand_total=int(cand.sum()), cand_by_round="/".join(str(int(c)) for c in cand),
                         bag_by_round="/".join(str(int(b)) for b in rs.cumulative_unique_dets), work=work, path=f))
D = pd.DataFrame(rows)
print(D.drop(columns=["path"]).sort_values(["exp", "file", "arm", "R", "shots"]).to_string(index=False))
D.to_csv("pt_cost.csv", index=False)
