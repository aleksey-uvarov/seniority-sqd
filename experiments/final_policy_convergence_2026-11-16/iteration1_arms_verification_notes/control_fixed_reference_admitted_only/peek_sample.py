import glob, json, sys
sys.path.insert(0, ".")
from load import run_dir
def sample_records(source, family, group, rep):
    d = run_dir(source, family, group, rep)
    out = []
    for f in sorted(glob.glob(f"{d}/Results_*/param_sweep_results*sampleonly*.jsonl")):
        for line in open(f):
            if line.strip():
                out.append(json.loads(line))
    return out
if __name__ == "__main__":
    for src in ["reference", "admitted_only_rebuild", "fixed_reference"]:
        recs = sample_records(src, "n2_10o", "1.50", 1)
        print("=====", src, len(recs), "records; keys:", [k for k in recs[0] if k != "config"])
        r = [x for x in recs if x["config"]["shots"] == 10000 and x["config"]["adaptive_n_rounds"] == 5][0]
        print("status", r["status"], "read_only", r["config"].get("read_only"), "sample_only", r["config"].get("sample_only"))
        print("theta_tiers:", json.dumps(r.get("theta_tiers")))
        print("theta_tiers_rebuilt:", json.dumps(r.get("theta_tiers_rebuilt")))
        for l in (r.get("stderr") or "").split("\n"):
            if any(t in l for t in ["THETA", "ADMISSION", "angle", "rebuild", "donor"]) or l.startswith("[TIMING] ucsf") or "psi0" in l.lower():
                print("   ", l[:330])
