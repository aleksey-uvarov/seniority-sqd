"""Compare a sector-admission run's final SQD state (unrotated, HF frame) with the FCI ground state (N2 10e,14o).

Final set S: the sampled determinants, spin-completed (as --enrich_samples does); psi_S: its lowest singlet (the run's final solve).
Reported:
  error of psi_S, fidelity |<FCI|psi_S>|^2 against the FCI weight inside S (the most any state on S can have);
  missing FCI weight (FCI weight outside S) by reason, at the level of the determinant's open-shell pattern (one UCSF each):
    admitted_unseen  pattern admitted (its UCSF got shots), determinant never sampled
    not_admitted     a cached UCSF exists for the pattern, never admitted
    outside          no cached UCSF (CSF-span screen, seniority > 8)
  seniority profile of psi_S against FCI;
  energy recovered per reason: the error after adding to S that reason's missing determinants with FCI weight > W_ADD
  (spin-completed), re-solved for the lowest singlet.
usage: compare_fci_final.py <fcidump> <fci_npz> <ucsf_cache_entry> <ucsf_states_csv> <sampled_sds> <out_json>
"""
import itertools
import json
import os
import sys
import time

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # experiments/<this folder>/<script>
W_ADD = 1e-8
NORB, NEL = 14, 5


def main():
    fcidump, fci_npz, entry, states_csv, sampled, out_json = sys.argv[1:7]
    sys.path.insert(0, REPO)
    import pyci
    from pyscf.fci import cistring
    from utils_sample_reallocation_optimized import ground_state

    strs = cistring.make_strings(range(NORB), NEL)
    na = len(strs)
    addr = np.full(1 << NORB, -1, dtype=np.int64)
    addr[strs] = np.arange(na)
    pw = 1 << np.arange(NORB)
    z = np.load(fci_npz)
    c_fci = z["civec"].reshape(-1)
    w = c_fci ** 2
    E_fci = json.loads(str(z["meta"]))["energy"]
    alpha_of, beta_of = np.repeat(strs, na), np.tile(strs, na)
    seniority = np.array([bin(int(x)).count("1") for x in (alpha_of ^ beta_of)])
    open_mask = alpha_of ^ beta_of

    def to_idx(rows):
        return addr[(rows[:, 0::2] > .5) @ pw] * na + addr[(rows[:, 1::2] > .5) @ pw]

    def complete(idx):
        out = set()
        for t in np.unique(idx):
            aa, bb = int(strs[t // na]), int(strs[t % na])
            dbl, opn = aa & bb, aa ^ bb
            o = [i for i in range(NORB) if (opn >> i) & 1]
            for up in itertools.combinations(o, len(o) // 2):
                m = sum(1 << i for i in up)
                out.add(int(addr[dbl | m] * na + addr[dbl | (opn & ~m)]))
        return np.fromiter(out, dtype=np.int64)

    # patterns: cached UCSF supports (rebuilt states keep them), admitted from the run's per-state record
    dets = np.load(f"{entry}/dets.npy")
    offsets = json.load(open(f"{entry}/manifest.json"))["offsets"]
    ucsf_of = np.full(na * na, -1, dtype=np.int64)
    cidx = to_idx(dets)
    for k in range(len(offsets) - 1):
        ucsf_of[cidx[offsets[k]:offsets[k + 1]]] = k
    st = pd.read_csv(states_csv)
    admitted_state = st["first_active_round"].notna().to_numpy()
    shots_state = st["shots_total"].fillna(0).to_numpy()
    has = ucsf_of >= 0
    adm = np.zeros(na * na, bool)
    adm[has] = admitted_state[ucsf_of[has]]
    # a pattern with a cached UCSF also covers its spin partners: map by open-shell mask + doubly occupied set is the
    # determinant itself, so a determinant outside every support is genuinely outside

    S = complete(to_idx(pd.read_csv(sampled, sep=r"\s+", header=None).to_numpy()))
    inS = np.zeros(na * na, bool)
    inS[S] = True

    ham = pyci.hamiltonian(fcidump)

    def solve(idx):
        t = time.time()
        wfn = pyci.fullci_wfn(ham.nbasis, NEL, NEL)
        for i in idx:
            wfn.add_det(np.array([[int(strs[i // na])], [int(strs[i % na])]], dtype=np.uint64))
        op = pyci.sparse_op(ham, wfn)
        e, v = ground_state(op, wfn, ham.ecore, tol=1e-10, total_spin=0)
        det = wfn.to_det_array()
        order = addr[det[:, 0, 0].astype(np.int64)] * na + addr[det[:, 1, 0].astype(np.int64)]
        return float(e), order, np.asarray(v, dtype=float), time.time() - t

    E_S, order, v, dt = solve(S)
    psi = np.zeros(na * na)
    psi[order] = v
    overlap = float(psi @ c_fci)
    rec = {"run": sampled.split("/")[-1][:100], "E_fci": E_fci, "ndets_S": int(len(S)), "err_mHa": 1e3 * (E_S - E_fci),
           "solve_seconds": round(dt), "fidelity": overlap ** 2, "fci_weight_in_S": float(w[inS].sum()),
           "admitted_states": int(admitted_state.sum()), "shots_on_seed_state": float(shots_state[0])}
    cats = {"admitted_unseen": ~inS & adm, "not_admitted": ~inS & has & ~adm, "outside": ~inS & ~has}
    for name, m in cats.items():
        rec[f"w_{name}"] = float(w[m].sum())
        rec[f"w_{name}_by_seniority"] = {int(s): float(w[m & (seniority == s)].sum()) for s in range(0, 15, 2)
                                         if w[m & (seniority == s)].sum() > 1e-7}
    rec["seniority_profile"] = {int(s): {"fci": float(w[seniority == s].sum()), "final": float((psi ** 2)[seniority == s].sum())}
                                for s in range(0, 15, 2) if w[seniority == s].sum() > 1e-6}
    # the heaviest never-admitted patterns
    mn = cats["not_admitted"]
    top = pd.Series(w[mn]).groupby(ucsf_of[mn]).sum().sort_values(ascending=False).head(8)
    rec["not_admitted_top_patterns"] = [{"ucsf": int(k), "lead_sen": int(st.loc[k, "lead_sen"]),
                                         "open_shells": str(st.loc[k, "open_shell_orbitals"]), "fci_weight": float(v_)}
                                        for k, v_ in top.items()]
    ma = cats["admitted_unseen"]
    topa = pd.Series(w[ma]).groupby(ucsf_of[ma]).sum().sort_values(ascending=False).head(8)
    rec["admitted_unseen_top_patterns"] = [{"ucsf": int(k), "lead_sen": int(st.loc[k, "lead_sen"]),
                                            "shots": float(shots_state[k]), "dets_seen": int(st.loc[k, "dets_seen"]),
                                            "ndets": int(st.loc[k, "ndets"]), "fci_weight_missing": float(v_)}
                                           for k, v_ in topa.items()]
    print(json.dumps({k: v_ for k, v_ in rec.items() if not k.endswith("patterns")}, indent=1), flush=True)
    for name, m in list(cats.items()) + [("all", ~inS)]:
        add = np.setdiff1d(complete(np.where(m & (w > W_ADD))[0]), S)
        if len(add) == 0:
            continue
        e, _, _, dt = solve(np.concatenate([S, add]))
        rec[f"add_{name}"] = {"added": int(len(add)), "fci_weight_added": float(w[add].sum()),
                              "err_mHa": 1e3 * (e - E_fci), "seconds": round(dt)}
        print(name, rec[f"add_{name}"], flush=True)
    json.dump(rec, open(out_json, "w"), indent=1)


if __name__ == "__main__":
    main()
