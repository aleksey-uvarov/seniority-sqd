"""Phase 1: final error after the rotation, psi_0 angles against fixed closed-shell angles, paired by replicate.
usage: phase1_compare.py <psi0 sweep root> <admission-study sweep root> <FCI cache dir of a 14o report>"""
import glob, re, json, sys, numpy as np, pandas as pd
new, old, fci_dir = sys.argv[1:4]
fci = {}
for f in glob.glob(f"{fci_dir}/*.npz"):
    m = json.loads(str(np.load(f)["meta"])); fci[re.search(r"n2_(\d_\d\d)", m["fcidump"]).group(1).replace("_", ".")] = m["energy"]
def load(root, arm_glob, label):
    out = []
    for f in glob.glob(f"{root}/*{arm_glob}/*/replicate_*/*/**/param_sweep_results*full*.jsonl", recursive=True):
        g, rep, meth = re.search(r"/(\d\.\d\d)/replicate_(\d)/(\w+)/Results", f).groups()
        for line in open(f):
            d = json.loads(line)
            c = d["config"]
            if c.get("adaptive_n_rounds", 3) != 3 or d.get("status") not in (None, "success", "ok"): continue
            ri = d.get("rotation_info") or {}
            e = ri.get("E_after", d.get("calculated_ground_state_energy"))
            if e is None: continue
            out.append(dict(arm=label, geom=g, rep=int(rep), method=meth, shots=int(c["shots"]), err=1e3*(e-fci[g]),
                            dim=int(d["Total SDs (pre-split-spins)"]), S2=(d.get("spin_info") or {}).get("S2")))
    df = pd.DataFrame(out)
    return df.drop_duplicates(["geom", "rep", "method", "shots"], keep="last") if len(df) else df
B = load(new, "angleref_previous_round_psi0", "psi0 {0}")
C = load(new, "residual_norm_1e-6_sectors0", "fixed {0}")
A = pd.concat([load(old, "residual_norm_1e-6", "fixed (study)"), load(old, "residual_norm_1e-6_sectors0-2-4", "fixed (study)")])
key = ["geom", "rep", "method", "shots"]
for ref_name, ref in (("fixed, admission study (seed {0}; {0,2,4} at 2.50)", A), ("fixed, seed {0} (2.50 only)", C)):
    m = B.merge(ref, on=key, suffixes=("_psi0", "_fixed"))
    m["r"] = np.log(m.err_psi0 / m.err_fixed); m["d"] = m.dim_psi0 / m.dim_fixed
    g = m.groupby(["geom", "method", "shots"]).agg(n=("rep", "size"), err_fixed=("err_fixed", "mean"), err_psi0=("err_psi0", "mean"),
          ratio=("r", lambda x: float(np.exp(x.mean()))), lo=("r", lambda x: float(np.exp(x.min()))), hi=("r", lambda x: float(np.exp(x.max()))),
          dim_ratio=("d", "mean"))
    print(f"\n=== final error after rotation, psi0 angles / {ref_name}: geometric-mean ratio [min, max] over replicates")
    print(g.round(3).to_string())
for lab, df in (("psi0", B), ("fixed{0}", C), ("study", A)):
    if "S2" in df and len(df): print(lab, "non-singlet finals:", int((df.S2.fillna(0).abs() > 1e-6).sum()), "of", len(df))
