import sys, json, collections
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from lib import *
first = True
for name, root in [("FE_CAP", FE_CAP), ("FE_E2E psi0", FE_E2E + SUF_PSI0), ("FE_E2E fixed", FE_E2E + SUF_FIX),
                   ("N2_CAP", N2_CAP), ("N2_E2E psi0", N2_E2E + SUF_PSI0), ("N2_E2E fixed", N2_E2E + SUF_FIX)]:
    recs = [json.loads(l) for l in open(root + "/sweep_manifest.jsonl") if l.strip()]
    if first:
        print("manifest keys:", [k for k in recs[0] if k != "argv"]); first = False
        print({k: (v if k != "argv" else "...") for k, v in recs[0].items()})
    print("==", name, len(recs))
    c = collections.Counter()
    for r in recs:
        argv = r.get("argv", [])
        def arg(flag):
            return argv[argv.index(flag) + 1] if flag in argv else None
        tkey = next((k for k in r if "time" in k or "date" in k or "start" in k), None)
        if r.get("method") not in ("en", "uniform"):
            continue
        c[(r.get("stage"), r.get("method"), str(r.get(tkey))[:13] if tkey else None, r.get("git_commit", "")[:8], r.get("git_dirty"), arg("--shots"), arg("--adaptive-n-rounds"), arg("--en-csf-angle-cap-magnitude"))] += 1
    for k in sorted(c, key=str):
        print("  ", k, c[k])
