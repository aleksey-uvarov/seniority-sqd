"""Attack on R1 outside 10 orbitals: are stored UCSF lists the whole M_S = 0 set of their label in the 14- and 16-orbital
caches? Light: manifest offsets + the first determinant of each entry through a memory map (no full load)."""
import sys
sys.dont_write_bytecode = True
import os, json, time
from math import comb
from collections import Counter
import numpy as np
ROOT = "/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments"
t0 = time.time()
dirs = []
for dp, dn, fn in os.walk(ROOT):
    if dp[len(ROOT):].count(os.sep) > 6:
        dn[:] = []; continue
    if os.path.basename(dp).startswith("ucsf__"):
        dn[:] = []
        if "manifest.json" in fn and "dets.npy" in fn:
            dirs.append(dp)
summ = Counter(); examples = {}
for dp in sorted(dirs):
    if time.time() - t0 > 80:
        print("TIME LIMIT before", dp[-80:]); break
    m = json.load(open(os.path.join(dp, "manifest.json"))); kf = m["key_fields"]
    n, N = kf["n_spatialmo"], kf["nelec"]
    if n == 10:
        continue
    off = np.asarray(m["offsets"]); ne = m["n_entries"]
    dets = np.load(os.path.join(dp, "dets.npy"), mmap_mode="r")
    first = np.asarray(dets[off[:-1]]).astype(np.int8)
    s = (first[:, 0::2] != first[:, 1::2]).sum(1)
    whole = np.array([comb(n - int(x), (N - int(x)) // 2) * comb(int(x), int(x) // 2) for x in s])
    stored = np.diff(off)
    short = int((stored < whole).sum()); longer = int((stored > whole).sum())
    extra = {k: kf[k] for k in kf if k not in ("molecule_fingerprint", "cache_version", "kind", "nelec", "n_spatialmo", "l_pair_ex", "l_single_spin_coupling",
                                                "orbene_source", "mo_energy_fingerprint", "avo", "theta_ref_seniority", "supplement_en_by_mp2", "pair_amplitude_source", "en_csf_angle_cap")}
    key = (n, N, json.dumps(extra, sort_keys=True), ne, "whole" if short == 0 and longer == 0 else f"SHORT in {short} of {ne} labels")
    summ[key] += 1
    if short and key not in examples:
        frac = stored.sum() / whole.sum()
        examples[key] = (os.path.relpath(dp, ROOT)[:90], f"stored {int(stored.sum())} of {int(whole.sum())} determinants ({frac:.3%})",
                         f"median stored/whole per label {np.median(stored / whole):.3g}, min {np.min(stored / whole):.3g}")
for k, v in sorted(summ.items(), key=lambda kv: str(kv[0])):
    print(v, k)
    if k in examples:
        print("     e.g.", examples[k])
print("s", round(time.time() - t0, 1))
