import os, json, glob, sys
from math import comb
from collections import Counter
import numpy as np
ROOT = "/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments"
for dp in sorted(glob.glob(ROOT + "/Fe2S2_sweep/ucsf_cache/ucsf__fe2s2_10e10o_casscf_FCIDUMP_20260827__*")):
    m = json.load(open(dp + "/manifest.json")); kf = m["key_fields"]
    n, N = kf["n_spatialmo"], kf["nelec"]
    dets = np.load(dp + "/dets.npy").astype(np.int8); co = np.load(dp + "/coeffs.npy")
    off = m["offsets"]
    a = dets[:, 0::2]; b = dets[:, 1::2]
    c = Counter(); zero = 0; mincoef = []
    for i in range(m["n_entries"]):
        lo, hi = off[i], off[i + 1]
        s = int((a[lo] != b[lo]).sum())
        exp = comb(n - s, (N - s) // 2) * comb(s, s // 2)
        c[(s, hi - lo, exp)] += 1
        zero += int((co[lo:hi] == 0).sum())
        mincoef.append(np.abs(co[lo:hi]).min())
    print(os.path.basename(dp)[-60:], "mtime", __import__("time").strftime("%Y-%m-%d", __import__("time").localtime(os.path.getmtime(dp + "/dets.npy"))),
          "cache_version", m.get("cache_version"), "keys", {k: kf[k] for k in kf if k not in ("molecule_fingerprint",)})
    for k, v in sorted(c.items()):
        print("   seniority", k[0], "stored length", k[1], "whole-set length", k[2], "labels", v, "" if k[1] == k[2] else "<-- SHORT")
    print("   exact-zero coefficients:", zero, " min |coeff| over entries: min", min(mincoef), "median", np.median(mincoef))
# also: any exact-zero / tiny coefficients in a passing en-csf cache (n2 no-cap 2.50)
dp = glob.glob(ROOT + "/but_why_2026-10-29/followup_2026-10-30/n2_10o_no_seniority_cap/ucsf_cache/ucsf__n2_2_50*")[0]
co = np.load(dp + "/coeffs.npy")
print("n2 2.50 no-cap cache: n coeff", co.size, "exact zeros", int((co == 0).sum()), "|c|<1e-13", int((np.abs(co) < 1e-13).sum()), "|c|<1e-8", int((np.abs(co) < 1e-8).sum()))
