"""Config-dict diff (sampling records and post-processing records) and command diff, arm vs stored reference."""
import glob, json, os, re, shlex, sys
from collections import Counter
sys.path.insert(0, ".")
from load import run_dir, GROUPS, ARMS
PATHKEYS = {"cache_dir", "read_from", "input_molecule"}

def recs(source, family, group, rep, stage):
    d = run_dir(source, family, group, rep)
    pat = f"{d}/Results_*/param_sweep_results*sampleonly*.jsonl" if stage == "sample" else f"{d}/Results_*/Results_*/param_sweep_results*.jsonl"
    out = {}
    for f in sorted(glob.glob(pat)):
        for line in open(f):
            if line.strip():
                r = json.loads(line); c = r["config"]
                out[(int(c["shots"]), int(c["adaptive_n_rounds"]))] = c
    return out

for arm in ["reference_rerun", "admitted_only_rebuild", "fixed_reference"]:
    for stage in ["sample", "pp"]:
        diffs = Counter(); n = 0; molname = Counter()
        for family, groups in GROUPS.items():
            for group in groups:
                for rep in ([1] if arm == "reference_rerun" else [1, 2, 3]):
                    a = recs(arm, family, group, rep, stage); r = recs("reference", family, group, rep, stage)
                    assert set(a) == set(r), (arm, family, group, rep, stage, len(a), len(r))
                    for k in a:
                        n += 1
                        ca, cr = a[k], r[k]
                        for key in sorted(set(ca) | set(cr)):
                            va, vr = ca.get(key, "<absent>"), cr.get(key, "<absent>")
                            if key == "input_molecule":
                                molname[os.path.basename(str(va)) == os.path.basename(str(vr))] += 1
                            if key in PATHKEYS:
                                continue
                            if va != vr:
                                diffs[(key, str(va)[:60], str(vr)[:60])] += 1
        print(f"== {arm} / {stage}: {n} records; FCIDUMP basename equal: {dict(molname)}")
        for (key, va, vr), cnt in sorted(diffs.items()):
            print(f"     {key}: arm={va} | reference={vr}   in {cnt} records")
        if not diffs:
            print("     no differing non-path config key")

# command diff from the logs (first line), sample jobs: flags as a dict
def flags(cmd):
    toks = shlex.split(cmd); out = {}; i = 0
    while i < len(toks):
        t = toks[i]
        if t.startswith("--"):
            if i + 1 < len(toks) and not toks[i + 1].startswith("--"):
                out[t] = toks[i + 1]; i += 2
            else:
                out[t] = True; i += 1
        else:
            i += 1
    return out
print()
L = f"{ARMS}/logs/end_to_end"
for arm in ["admitted_only_rebuild", "fixed_reference"]:
    diffs = Counter(); n = 0
    for family, groups in GROUPS.items():
        for group in groups:
            for rep in [1, 2, 3]:
                fa = flags(open(f"{L}/{arm}__{family}__{group}__replicate_{rep}__sample.log").readline())
                fr = flags(open(f"{L}/reference_rerun__{family}__{group}__replicate_1__sample.log").readline())
                n += 1
                for key in sorted(set(fa) | set(fr)):
                    if key in ("--output-dir", "--cache-dir"):
                        continue
                    if key == "--seed" and rep != 1:
                        continue
                    if fa.get(key, "<absent>") != fr.get(key, "<absent>"):
                        diffs[(key, str(fa.get(key, "<absent>")), str(fr.get(key, "<absent>")))] += 1
    print(f"== command flags, {arm} sample logs vs reference_rerun replicate-1 sample log (same family/group; seed compared at replicate 1 only): {n} logs")
    for k, c in sorted(diffs.items()):
        print("     ", k, "in", c, "logs")
# cache dirs used
for arm in ["reference_rerun", "admitted_only_rebuild", "fixed_reference"]:
    cd = Counter()
    for f in glob.glob(f"{L}/{arm}__*__sample.log"):
        cd[flags(open(f).readline()).get("--cache-dir", "").split("iteration1_runs/")[-1]] += 1
    print(arm, "cache dirs:", dict(cd))
