import glob, sys
import pandas as pd
sys.path.insert(0, ".")
from load import run_dir
pd.set_option("display.width", 250)
def history(source, family, group, rep, shots, R):
    d = run_dir(source, family, group, rep)
    fs = glob.glob(f"{d}/Results_*/round_history_*_shots{shots}_*_rounds{R}_*.csv")
    assert len(fs) == 1, (source, family, group, rep, shots, R, fs)
    return pd.read_csv(fs[0]), fs[0]
if __name__ == "__main__":
    for src in ["reference", "admitted_only_rebuild", "fixed_reference"]:
        h, f = history(src, "fe2s2_10o", "fe2s2", 1, 10000, 5)
        print("=====", src, f.split("/")[-1][-120:])
        print(list(h.columns))
        for r, g in h.groupby("round"):
            s = g.admission_support_residual_norm
            print(f" round {r}: rows {len(g)} active {int(g.active.sum())} funded {(g.shots_round_total > 0).sum()} "
                  f"scored {s.notna().sum()} above1e-6 {(s > 1e-6).sum()} active&scored {(g.active.astype(bool) & s.notna()).sum()} "
                  f"shots {int(g.shots_round_total.sum())} seen>0 {(g.seen_count > 0).sum()}")
