"""For the FCI weight on p = 0 determinants of the cached UCSFs: which pair moves (lead occupation -> determinant occupation)
would be needed, and are those (CSF, i, a) rows discarded (theta = 0) or not selected at all?"""
import sys, json, itertools
import numpy as np, pandas as pd
from pyscf.fci import cistring
fci_npz, cache_dir, pair_csv = sys.argv[1:4]
norb, nel = 14, 5
strs = cistring.make_strings(range(norb), nel); na = len(strs)
addr = np.full(1 << norb, -1, dtype=np.int64); addr[strs] = np.arange(na)
w = np.load(fci_npz)["civec"].reshape(-1) ** 2
dets = np.load(f"{cache_dir}/dets.npy"); coeffs = np.load(f"{cache_dir}/coeffs.npy")
offsets = json.load(open(f"{cache_dir}/manifest.json"))["offsets"]
occ = (dets[:, 0::2] > .5).astype(int) + (dets[:, 1::2] > .5).astype(int)
pw = 1 << np.arange(norb)
idx = addr[(dets[:, 0::2] > .5) @ pw] * na + addr[(dets[:, 1::2] > .5) @ pw]
pairs = pd.read_csv(pair_csv, dtype={"occ_csf": str})
rows = {(o, int(i), int(a)): t for o, i, a, t in zip(pairs.occ_csf, pairs.i, pairs.a, pairs.tier)}
lead_occs = set(pairs.occ_csf)
out = []
for k in range(len(offsets) - 1):
    sl = slice(offsets[k], offsets[k + 1]); cc = coeffs[sl]
    lead = occ[sl][np.argmax(np.abs(cc))]; ls = "".join(map(str, lead))
    zero = np.where(cc == 0)[0]
    for j in zero:
        ww = w[idx[sl][j]]
        if ww < 1e-9: continue
        o = occ[sl][j]
        I = [p for p in range(norb) if lead[p] == 2 and o[p] == 0]; A = [p for p in range(norb) if lead[p] == 0 and o[p] == 2]
        other = [p for p in range(norb) if lead[p] != o[p] and p not in I + A]
        if other or len(I) != len(A):
            cause = "not a pure pair move"
        else:
            tiers = []
            for perm in itertools.permutations(A):
                tiers.append([rows.get((ls, i, a), "not_selected") for i, a in zip(I, perm)])
            # reachable if some assignment uses only nonzero-angle rows
            if any(all(t in ("direct", "donor", "pool") for t in ts) for ts in tiers): cause = "rows nonzero (product cancels?)"
            elif any(all(t != "not_selected" for t in ts) for ts in tiers): cause = "needs a discarded row"
            else: cause = "needs a not-selected pair" if ls in lead_occs else "lead CSF not in pair table"
        out.append(dict(ucsf=k, lead_sen=int((lead == 1).sum()), n_pairs=len(I), w=float(ww), cause=cause))
df = pd.DataFrame(out)
print("total p=0 FCI weight (w > 1e-9 dets):", df.w.sum())
print(df.groupby("cause").w.agg(["sum", "count"]))
print(df.groupby(["lead_sen", "n_pairs"]).w.agg(["sum", "count"]))
