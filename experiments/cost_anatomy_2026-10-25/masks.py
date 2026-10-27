import sys, numpy as np
path = sys.argv[1]
masks = {}
with open(path) as f:
    for line in f:
        if '&END' in line.upper() or line.strip() == '/': break
    for line in f:
        parts = line.split()
        if len(parts) != 5: continue
        v = abs(float(parts[0].replace('D', 'E'))); i, j, k, l = (int(x) for x in parts[1:])
        if i == 0: continue
        idx = [x - 1 for x in (i, j, k, l) if x > 0]
        m = 0
        for p in idx: m ^= 1 << p
        if m == 0: continue
        masks[m] = max(masks.get(m, 0.0), v)
vals = np.array(list(masks.values()))
w = np.array([bin(m).count('1') for m in masks])
for tol in (0, 1e-10, 1e-6, 1e-4, 1e-3):
    keep = vals > tol
    print(f"tol {tol:g}: {keep.sum()} masks (weight 2: {(keep & (w == 2)).sum()} of 120, weight 4: {(keep & (w == 4)).sum()} of 1820)")
