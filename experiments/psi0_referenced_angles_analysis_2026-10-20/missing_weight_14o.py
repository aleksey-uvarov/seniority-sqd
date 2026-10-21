"""Where is the FCI weight that a sector-admission run's final determinant set misses? (N2 14o, window 0-13, shot-free)

Partition of the singlet FCI weight sum |c_FCI(d)|^2 = 1:
  in_set          d in the diagonalized set (sampled set, spin-completed as --enrich_samples does)
  admitted_unseen d in the support of an admitted UCSF, never sampled  -> the sampling distribution (angles) is the lever
  not_admitted    d in the support of a cached UCSF that was never admitted -> admission is the lever
  outside         d in no cached UCSF (screened out by the CSF-span screen, or seniority > 8) -> the state set is the lever
For admitted_unseen, also: the UCSF sampling probability p(d) = coeff^2 of d's UCSF, the shots that UCSF got, and the expected
number of hits shots * p(d). Expected hits < 1 means the sampler's distribution, not luck, kept d out.
"""
import sys, json, glob, itertools
import numpy as np, pandas as pd
from pyscf.fci import cistring

fci_npz, cache_dir, ucsf_states_csv, sampled_csv, out_json = sys.argv[1:6]
norb, nel = 14, 5
strs = cistring.make_strings(range(norb), nel)
addr = np.full(1 << norb, -1, dtype=np.int64); addr[strs] = np.arange(len(strs))
na = len(strs)
c = np.load(fci_npz)["civec"].reshape(-1); w = c ** 2
pw = 1 << np.arange(norb)


def rows_to_index(rows):
    a = (rows[:, 0::2] > 0.5) @ pw; b = (rows[:, 1::2] > 0.5) @ pw
    return addr[a] * na + addr[b], a, b


def spin_complete(a, b):
    out = set()
    for aa, bb in set(zip(a.tolist(), b.tolist())):
        dbl, opn = aa & bb, aa ^ bb
        o = [i for i in range(norb) if (opn >> i) & 1]
        for up in itertools.combinations(o, len(o) // 2):
            m = sum(1 << i for i in up)
            out.add(int(addr[dbl | m] * na + addr[dbl | (opn & ~m)]))
    return np.fromiter(out, dtype=np.int64)


dets = np.load(f"{cache_dir}/dets.npy"); coeffs = np.load(f"{cache_dir}/coeffs.npy")
offsets = json.load(open(f"{cache_dir}/manifest.json"))["offsets"]
ucsf_of = np.full(na * na, -1, dtype=np.int64); p_of = np.zeros(na * na)
idx_cache, _, _ = rows_to_index(dets)
for k in range(len(offsets) - 1):
    sl = slice(offsets[k], offsets[k + 1])
    cc = coeffs[sl] ** 2
    ucsf_of[idx_cache[sl]] = k; p_of[idx_cache[sl]] = cc / cc.sum()

st = pd.read_csv(ucsf_states_csv)
st["k"] = np.arange(len(st))
admitted = st["first_active_round"].notna().to_numpy()
shots = st["shots_total"].fillna(0).to_numpy()

samp = pd.read_csv(sampled_csv, sep=r"\s+", header=None).to_numpy()
sidx, sa, sb = rows_to_index(samp)
in_set = np.zeros(na * na, bool); in_set[spin_complete(sa, sb)] = True
sampled_only = np.zeros(na * na, bool); sampled_only[sidx] = True

has_ucsf = ucsf_of >= 0
adm = np.zeros(na * na, bool); adm[has_ucsf] = admitted[ucsf_of[has_ucsf]]
cat = {"in_set": in_set, "admitted_unseen": ~in_set & adm, "not_admitted": ~in_set & has_ucsf & ~adm,
       "outside": ~in_set & ~has_ucsf}
sen = np.array([bin(int(x)).count("1") for x in (np.repeat(strs, na) ^ np.tile(strs, na))])
rec = {"run": sampled_csv.split("/")[-1][:90], "n_set": int(in_set.sum()), "n_sampled": int(sampled_only.sum()),
       "admitted_states": int(admitted.sum()),
       "dets_in_admitted_supports": int(adm.sum())}
for name, m in cat.items():
    rec[f"w_{name}"] = float(w[m].sum())
    rec[f"w_{name}_by_seniority"] = {int(s): float(w[m & (sen == s)].sum()) for s in range(0, 11, 2) if w[m & (sen == s)].sum() > 1e-7}
m = cat["admitted_unseen"]
hits = shots[ucsf_of[m]] * p_of[m]
ww = w[m]
rec["admitted_unseen_weight_with_expected_hits_below_1"] = float(ww[hits < 1].sum())
rec["admitted_unseen_weight_with_expected_hits_below_0.1"] = float(ww[hits < 0.1].sum())
rec["admitted_unseen_weight_with_p_zero"] = float(ww[p_of[m] == 0].sum())
rec["admitted_unseen_weight_with_p_below_1e-9"] = float(ww[p_of[m] < 1e-9].sum())
# FCI weight that no number of shots can reach: in a cached UCSF's support with p = 0, admitted or not
rec["w_unreachable_p_zero_all_ucsfs"] = float(w[has_ucsf & (p_of == 0)].sum())
# top missed determinants: FCI weight vs sampling probability
top = np.argsort(-ww)[:20]
rec["top_missed_admitted"] = [dict(w_fci=float(ww[t]), p_ucsf=float(p_of[m][t]), shots_on_ucsf=float(shots[ucsf_of[m][t]]),
                                   expected_hits=float(hits[t]), seniority=int(sen[m][t])) for t in top[:8]]
mn = cat["not_admitted"]
rec["not_admitted_weight_top_states"] = (pd.Series(w[mn]).groupby(ucsf_of[mn]).sum().sort_values(ascending=False).head(5)
                                         .rename(lambda k: f"ucsf_{k}_sen{st.loc[k, 'lead_sen']}").to_dict())
print(json.dumps(rec, indent=1))
json.dump(rec, open(out_json, "w"), indent=1)
