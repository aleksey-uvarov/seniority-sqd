import sys, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
for name, root in [("FE_CAP", FE_CAP), ("FE_E2E psi0", FE_E2E + SUF_PSI0), ("FE_E2E fixed", FE_E2E + SUF_FIX),
                   ("N2_CAP", N2_CAP), ("N2_E2E psi0", N2_E2E + SUF_PSI0), ("N2_E2E fixed", N2_E2E + SUF_FIX)]:
    rows = load_tree(root)
    print("==", name, "records:", len(rows))
    cnt = collections.Counter()
    for r in rows:
        cnt[(r["group"], r["rep"], r["stamp"], r["R"], cap_of(r), r["cfg"].get("en_csf_angle_reference"), r["cfg"].get("en_csf_angle_donor_source"), r["cfg"].get("en_csf_angle_cap"), r["seed"])] += 1
    for k in sorted(cnt, key=str):
        shots = sorted(r["shots"] for r in rows if (r["group"], r["rep"], r["stamp"], r["R"]) == k[:4])
        print("  ", k, "n=", cnt[k], "shots=", ["%.0e" % s for s in shots])
