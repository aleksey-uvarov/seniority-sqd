import sys, glob, csv
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
def summ(root, group, rep, R, s):
    fs = glob.glob(f"{root}/{group}/replicate_{rep}/en/*/round_summary_*_shots{s}_uniform_*_rounds{R}_*.csv")
    if len(fs) != 1: return f"<{len(fs)} files>"
    rows = list(csv.DictReader(open(fs[0])))
    out = []
    for r in rows:
        if not r.get("rebuild_rebuilt"): out.append(f"r{r['round']}: n_adm={r['n_admitted']} (no rebuild)"); continue
        tot = int(r["rebuild_direct"]) + int(r["rebuild_donor"])
        out.append(f"r{r['round']}: n_adm={r['n_admitted']} cand={r['n_candidates']} rebuilt={r['rebuild_rebuilt']} angles(direct+donor)={tot} capped={r['rebuild_capped']} ({int(r['rebuild_capped'])/tot:.2f}) discarded={r['rebuild_discarded']}")
    return " | ".join(out)
for s in (10000000, 100000):
    for R in (3, 5):
        print(f"Fe2S2 rep 1 R={R} shots={s:.0e}")
        print("   pi/4:", summ(FE_E2E + SUF_PSI0, "fe2s2", 1, R, s))
        for cap in ("fifth_pi", "sixth_pi", "third_pi"):
            print(f"   {cap}:", summ(FE_CAP, f"fe2s2_anglecap-{cap}", 1, R, s))
for R in (3,):
    print(f"N2 2.50 A rep 1 R={R} shots=1e7")
    print("   pi/4:", summ(N2_E2E + SUF_PSI0, "2.50", 1, R, 10000000))
    for cap in ("fifth_pi", "third_pi"):
        print(f"   {cap}:", summ(N2_CAP, f"2.50_anglecap-{cap}", 1, R, 10000000))
