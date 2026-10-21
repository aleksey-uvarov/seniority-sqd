"""Variational energy (HF frame, no rotation) of a run's final set S, of S + the p = 0 determinants with FCI weight > 1e-9
(spin-completed), and of S + the same number of the heaviest unsampled p > 0 determinants of admitted UCSFs (control)."""
import sys, json, itertools, time
import numpy as np, pandas as pd, pyci
from pyscf.fci import cistring
fcidump, fci_npz, cache_dir, ucsf_states_csv, sampled_csv = sys.argv[1:6]
norb, nel = 14, 5
strs = cistring.make_strings(range(norb), nel); na = len(strs)
addr = np.full(1 << norb, -1, dtype=np.int64); addr[strs] = np.arange(na)
z = np.load(fci_npz); w = z["civec"].reshape(-1) ** 2; E_fci = json.loads(str(z["meta"]))["energy"]
pw = 1 << np.arange(norb)
def to_idx(rows): return addr[(rows[:, 0::2] > .5) @ pw] * na + addr[(rows[:, 1::2] > .5) @ pw]
def complete(idx):
    out = set()
    for t in np.unique(idx):
        aa, bb = int(strs[t // na]), int(strs[t % na]); dbl, opn = aa & bb, aa ^ bb
        o = [i for i in range(norb) if (opn >> i) & 1]
        for up in itertools.combinations(o, len(o) // 2):
            m = sum(1 << i for i in up); out.add(int(addr[dbl | m] * na + addr[dbl | (opn & ~m)]))
    return np.fromiter(out, dtype=np.int64)
dets = np.load(f"{cache_dir}/dets.npy"); coeffs = np.load(f"{cache_dir}/coeffs.npy")
offsets = json.load(open(f"{cache_dir}/manifest.json"))["offsets"]
cidx = to_idx(dets); ucsf_of = np.full(na * na, -1); p_of = np.zeros(na * na)
for k in range(len(offsets) - 1):
    sl = slice(offsets[k], offsets[k + 1]); cc = coeffs[sl] ** 2; ucsf_of[cidx[sl]] = k; p_of[cidx[sl]] = cc / cc.sum()
adm_states = pd.read_csv(ucsf_states_csv)["first_active_round"].notna().to_numpy()
S = complete(to_idx(pd.read_csv(sampled_csv, sep=r"\s+", header=None).to_numpy()))
inS = np.zeros(na * na, bool); inS[S] = True
has = ucsf_of >= 0; adm = np.zeros(na * na, bool); adm[has] = adm_states[ucsf_of[has]]
zero_add = np.where(~inS & has & (p_of == 0) & (w > 1e-9))[0]
zero_add = np.setdiff1d(complete(zero_add), S)
cand = np.where(~inS & adm & (p_of > 0))[0]
ctrl_add = np.setdiff1d(complete(cand[np.argsort(-w[cand])][: len(zero_add)]), S)
ham = pyci.hamiltonian(fcidump)
def energy(idx):
    t = time.time(); wfn = pyci.fullci_wfn(ham.nbasis, nel, nel)
    for i in idx: wfn.add_det(np.array([[int(strs[i // na])], [int(strs[i % na])]], dtype=np.uint64))
    op = pyci.sparse_op(ham, wfn); e, _ = op.solve(n=1, tol=1e-9)
    return float(e[0]), len(wfn), time.time() - t
res = {"run": sampled_csv.split("/")[-1][:80], "E_fci": E_fci}
for name, idx in (("S", S), ("S+unreachable_p0", np.concatenate([S, zero_add])), ("S+control_heaviest_reachable", np.concatenate([S, ctrl_add]))):
    e, n, dt = energy(idx)
    added = np.setdiff1d(idx, S)
    res[name] = dict(err_mHa=1e3 * (e - E_fci), ndets=n, added=int(len(added)), fci_weight_added=float(w[added].sum()), seconds=round(dt))
    print(name, res[name], flush=True)
print(json.dumps(res))
