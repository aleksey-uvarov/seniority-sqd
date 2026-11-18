"""Read raw post-processing records (param_sweep_results*.jsonl, read_only records) of the pair-order study, fifth_pi (and quarter_pi)
arms, 10 orbitals. Writes orders_raw.json in this folder. Read-only on the repo."""
import glob, json, os, sys
from pathlib import Path
DATA = Path("/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments/cheap_pair_excitation_orders_2026-11-15/end_to_end")
OUT = Path(__file__).resolve().parent / "orders_raw.json"
FCI = {("n2_10o","1.10"): -109.04823164388019, ("n2_10o","1.50"): -108.92301971830987, ("n2_10o","2.50"): -108.75703369194126,
       ("fe2s2_10o","fe2s2"): -116.51718030417177}
rows = []
for arm_dir in sorted(DATA.glob("*_10o__*__*")):
    parts = arm_dir.name.split("__")
    family, cap, rule = parts[0], parts[1], parts[2]
    rseed = parts[3] if len(parts) > 3 else ""
    for run_dir in sorted(arm_dir.glob("*/replicate_*/en")):
        geometry, replicate = run_dir.parts[-3], int(run_dir.parts[-2].split("_")[1])
        # sampling records
        samp = {}
        for path in glob.glob(str(run_dir / "Results_*" / "param_sweep_results*.jsonl")):
            for line in open(path):
                r = json.loads(line); c = r["config"]
                if c.get("read_only"): continue
                samp[(c.get("shots"), c.get("adaptive_n_rounds"))] = (r.get("status"), r.get("execution_time"), c.get("seed"), c.get("flat_sampling_within_each_state"), c.get("en_csf_angle_cap_magnitude"))
        for path in glob.glob(str(run_dir / "Results_*" / "Results_*" / "param_sweep_results*.jsonl")):
            for line in open(path):
                r = json.loads(line); c = r["config"]
                if not c.get("read_only"): continue
                rot = r.get("rotation_info") or {}
                s = samp.get((c.get("shots"), c.get("adaptive_n_rounds")), (None,)*5)
                rows.append(dict(family=family, cap=cap, rule=rule, rseed=rseed, geometry=geometry, replicate=replicate,
                                 shots=int(c["shots"]), rounds=c.get("adaptive_n_rounds"), seed=c.get("seed"), status=r.get("status"),
                                 flat=c.get("flat_sampling_within_each_state"), capmag=c.get("en_csf_angle_cap_magnitude"),
                                 E_after=rot.get("E_after"), E_before=rot.get("E_before"), n_macro=rot.get("n_macro"), converged=rot.get("converged"),
                                 S2_after=rot.get("S2_after"), dim=r.get("Total SDs (pre-split-spins)"), samp_status=s[0], samp_seed=s[2],
                                 file=os.path.relpath(path, DATA), E_FCI=FCI[(family, geometry)]))
json.dump(rows, open(OUT, "w"))
print(len(rows), "records ->", OUT)
import collections
cnt = collections.Counter((r["family"], r["cap"], r["rule"], r["rseed"]) for r in rows)
for k, v in sorted(cnt.items()): print(k, v)
print("status:", collections.Counter(r["status"] for r in rows), "rounds:", collections.Counter(r["rounds"] for r in rows))
