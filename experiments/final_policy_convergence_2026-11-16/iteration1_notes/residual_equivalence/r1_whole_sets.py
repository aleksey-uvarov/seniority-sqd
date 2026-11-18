"""R1: every stored UCSF list of a 10-orbital cache == the label's whole M_S = 0 determinant set; lists disjoint.
Read-only: loads manifest.json + dets.npy of each cache folder."""
import os, sys, json, time, glob
from math import comb
import numpy as np

ROOT = "/Users/rodrigo/Desktop/my_repos/seniority-sqd/experiments"
t0 = time.time()
dirs = []
for dp, dn, fn in os.walk(ROOT):
    depth = dp[len(ROOT):].count(os.sep)
    if depth > 6:
        dn[:] = []
        continue
    base = os.path.basename(dp)
    if base.startswith("ucsf__"):
        dn[:] = []
        if "manifest.json" in fn and "dets.npy" in fn:
            dirs.append(dp)
print("cache dirs found (all sizes):", len(dirs), "walk s", round(time.time() - t0, 1))
want = sys.argv[1] if len(sys.argv) > 1 else "10"
rows = []
seen_fingerprint = {}
for dp in sorted(dirs):
    m = json.load(open(os.path.join(dp, "manifest.json")))
    kf = m["key_fields"]
    n = kf["n_spatialmo"]; N = kf["nelec"]
    if str(n) != want:
        continue
    offsets = m["offsets"]
    dets = np.load(os.path.join(dp, "dets.npy"), mmap_mode="r")
    dets = np.asarray(dets).astype(np.int8)
    a = dets[:, 0::2]; b = dets[:, 1::2]
    openm = (a != b).astype(np.int64) @ (1 << np.arange(a.shape[1], dtype=np.int64))
    key = (dets.astype(np.int64) @ (1 << np.arange(dets.shape[1], dtype=np.int64)))
    nel = dets.sum(1); ms = a.sum(1) - b.sum(1)
    n_entries = m["n_entries"]
    bad_len = bad_pattern = bad_dup = bad_ms = bad_nel = 0
    labels = []
    for i in range(n_entries):
        lo, hi = offsets[i], offsets[i + 1]
        pat = openm[lo:hi]
        if not np.all(pat == pat[0]):
            bad_pattern += 1
        s = int(bin(int(pat[0])).count("1"))
        expect = comb(n - s, (N - s) // 2) * comb(s, s // 2)
        if hi - lo != expect:
            bad_len += 1
        if len(np.unique(key[lo:hi])) != hi - lo:
            bad_dup += 1
        if np.any(ms[lo:hi] != 0):
            bad_ms += 1
        if np.any(nel[lo:hi] != N):
            bad_nel += 1
        labels.append(int(pat[0]))
    dup_labels = n_entries - len(set(labels))
    overlap = len(key) - len(np.unique(key))
    sens = sorted(set(bin(l).count("1") for l in labels))
    rows.append((os.path.relpath(dp, ROOT), n, N, n_entries, len(key), bad_len, bad_pattern, bad_dup, bad_ms, bad_nel, dup_labels, overlap, sens,
                 kf.get("seniority_spec"), kf.get("mp2_ampld_thrsh"), kf.get("lowest_mo_ucsf"), kf.get("highest_mo_ucsf"), kf.get("pair_amplitude_source")))
print("caches checked with n_spatialmo ==", want, ":", len(rows), "elapsed s", round(time.time() - t0, 1))
from collections import Counter
summ = Counter()
for r in rows:
    name = os.path.basename(r[0]).rsplit("__", 1)[0]
    fail = any(r[5:12])
    summ[(name.split("__")[1], r[1], r[2], r[3], r[4], tuple(r[12]), str(r[13]), r[14], r[15], r[16], "FAIL" if fail else "ok")] += 1
    if fail:
        print("FAIL", r)
for k, v in sorted(summ.items()):
    print(v, k)
print("total failing caches:", sum(1 for r in rows if any(r[5:12])))
