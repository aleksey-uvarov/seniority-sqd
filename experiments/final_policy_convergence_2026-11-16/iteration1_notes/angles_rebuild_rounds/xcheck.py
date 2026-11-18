# cross-check derived CSV rows against raw jsonl records (E_after, E_before, dim, seed)
import sys, csv, json
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
import glob
tot = bad = 0; cache = {}
for f in sorted(glob.glob(MAIN + "/results/fe2s2/angle_cap_magnitudes/raw/*.csv") + glob.glob(MAIN + "/results/n2/angle_cap_magnitudes/raw/*.csv")):
    n = nb = 0; maxd = 0.0
    for row in csv.DictReader(open(f)):
        if row["kind"] != "pp" or row["method_dir"] != "en": continue
        p = MAIN + "/" + row["jsonl"]
        if p not in cache: cache[p] = [json.loads(l) for l in open(p) if l.strip()]
        r = cache[p][int(row["line"]) - 1]
        ok = (abs(float(row["E_after"]) - r["rotation_info"]["E_after"]) < 1e-9 and abs(float(row["E_before"]) - r["rotation_info"]["E_before"]) < 1e-9
              and int(float(row["dim"])) == int(r["Total SDs (pre-split-spins)"]) and int(row["seed"]) == r["config"]["seed"] and int(row["shots"]) == r["config"]["shots"]
              and int(row["rounds"]) == r["config"]["adaptive_n_rounds"])
        eref = float(row["E_ref"]); g = row["system"]
        maxd = max(maxd, abs(eref - EREF[g if g in EREF else "fe2s2"]))
        n += 1; nb += (not ok)
    print(f.split("/raw/")[1][:55], "pp rows (method en):", n, "mismatch:", nb, "max |E_ref - used|:", maxd)
