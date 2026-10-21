"""Offline O-22 measurement: are the determinants that exact PT skips under singlet targeting (h_dd < E0) spin artifacts
or genuine singlet intruders?

For each stored final bag (sampled_sds_*.txt, interleaved occupation rows), spin-complete it, solve the bag's lowest root
and lowest singlet (H + 1 Ha S^2), and for every out-of-bag M_s = 0 determinant coupled to the singlet psi0 compare
  den_det = h_dd - E0                                    (what make_en_scorer uses)
  den_sp  = <P0 d|H|P0 d>/<P0 d|P0 d> - E0               (energy of d's singlet part)
Numerator <d|H|psi0> equals <P0 d|H|psi0> because psi0 is a singlet, so EN with den_sp is the singlet-sector EN.
"""
import sys, glob, json, itertools
import numpy as np
from pyscf import fci
from pyscf.fci import cistring, spin_op
from pyscf.tools import fcidump
from scipy.sparse.linalg import eigsh, LinearOperator

LAM = 1.0
fcidump_path, out_path = sys.argv[1], sys.argv[2]
bag_files = sys.argv[3:]

d = fcidump.read(fcidump_path)
norb, nelec_tot, ecore = d["NORB"], d["NELEC"], d["ECORE"]
nelec = (nelec_tot // 2, nelec_tot // 2)
h1, eri = d["H1"], d["H2"]
h2e = fci.direct_spin1.absorb_h1e(h1, eri, norb, nelec, 0.5)
hdiag = fci.direct_spin1.make_hdiag(h1, eri, norb, nelec).reshape(-1) + ecore
strs = cistring.make_strings(range(norb), nelec[0])
na = len(strs)
addr = {int(s): i for i, s in enumerate(strs)}


def Hv(v):
    return fci.direct_spin1.contract_2e(h2e, v.reshape(na, na), norb, nelec).reshape(-1) + ecore * v


def S2v(v):
    return spin_op.contract_ss(v.reshape(na, na), norb, nelec).reshape(-1)


def bits(s):
    return [i for i in range(norb) if (s >> i) & 1]


# per FCI index: open-shell pattern and number of open shells
pa = np.repeat(strs, na); pb = np.tile(strs, na)
open_mask = (pa ^ pb).astype(np.int64)
n_open = np.array([bin(int(x)).count("1") for x in open_mask])


def load_bag(path):
    rows = np.loadtxt(path).astype(int)
    idx = set()
    for r in rows:
        a = sum(1 << i for i in range(norb) if r[2 * i]); b = sum(1 << i for i in range(norb) if r[2 * i + 1])
        dbl, opn = a & b, a ^ b
        o = bits(opn); k = len(o) // 2
        for alpha_open in itertools.combinations(o, k):  # spin completion: all M_s = 0 arrangements of the pattern
            aa = dbl | sum(1 << i for i in alpha_open); bb = dbl | (opn & ~sum(1 << i for i in alpha_open))
            idx.add(addr[aa] * na + addr[bb])
    return np.array(sorted(idx))


def restricted_solve(bag, op, k=1):
    n = len(bag); N = na * na
    def mv(x):
        full = np.zeros(N); full[bag] = x
        return op(full)[bag]
    if n <= 3000:
        M = np.column_stack([mv(c) for c in np.eye(n)])
        w, v = np.linalg.eigh((M + M.T) / 2); return w[:k], v[:, :k]
    w, v = eigsh(LinearOperator((n, n), matvec=mv), k=k, which="SA", tol=1e-10)
    o = np.argsort(w); return w[o], v[:, o]


def singlet_projector(v, nopen):
    for S in range(1, nopen // 2 + 1):
        v = (S2v(v) - S * (S + 1) * v) / (-S * (S + 1))
    return v


results = []
for path in bag_files:
    bag = load_bag(path)
    N = na * na
    w_low, v_low = restricted_solve(bag, Hv, k=1)
    full = np.zeros(N); full[bag] = v_low[:, 0]; s2_low = full @ S2v(full)
    w_s, v_s = restricted_solve(bag, lambda x: Hv(x) + LAM * S2v(x), k=1)
    psi = np.zeros(N); psi[bag] = v_s[:, 0]
    E0 = psi @ Hv(psi); s2_psi = psi @ S2v(psi)
    for label, E_ref, vec in (("singlet_targeted", E0, psi), ("lowest_root", w_low[0], full)):
        r = Hv(vec) - E_ref * vec
        out = np.setdiff1d(np.arange(N), bag)
        coupled = out[np.abs(r[out]) > 1e-8]
        den = hdiag[coupled] - E_ref
        skip = coupled[den < 1e-13]
        rec = dict(file=path.split("/")[-1][-40:], ndets_bag=int(len(bag)), E_lowest=float(w_low[0]),
                   S2_lowest=float(s2_low), E_singlet=float(E0), S2_singlet=float(s2_psi), reference=label,
                   coupled=int(len(coupled)), skipped=int(len(skip)),
                   skipped_open_shells=np.bincount(n_open[skip], minlength=norb + 1)[: 9].tolist())
        if label == "singlet_targeted":
            # singlet-projected denominators: all skipped + all coupled (to get the score mass that skipping drops)
            den_sp = np.empty(len(coupled))
            for j, dd in enumerate(coupled):
                if n_open[dd] == 0:
                    den_sp[j] = hdiag[dd] - E_ref; continue
                e = np.zeros(N); e[dd] = 1.0
                p = singlet_projector(e, n_open[dd]); nrm = p @ p
                den_sp[j] = (p @ Hv(p)) / nrm - E_ref
            in_skip = den < 1e-13
            num = r[coupled] ** 2
            en_sp = np.where(den_sp > 1e-13, num / np.maximum(den_sp, 1e-13), 0.0)
            en_det = np.where(~in_skip, num / np.maximum(den, 1e-13), 0.0)
            rec.update(skipped_with_singlet_part_above_E0=int((den_sp[in_skip] > 1e-13).sum()),
                       skipped_genuine_singlet_intruders=int((den_sp[in_skip] <= 1e-13).sum()),
                       coupled_with_den_sp_negative=int((den_sp <= 1e-13).sum()),
                       score_mass_spin_projected_total=float(en_sp.sum()),
                       score_mass_spin_projected_on_skipped=float(en_sp[in_skip].sum()),
                       score_mass_current_policy=float(en_det.sum()),
                       median_den_shift_open_shell=float(np.median((den_sp - den)[n_open[coupled] > 0])))
            # rank change by open-shell pattern (the UCSF unit)
            pats = open_mask[coupled]
            up = np.unique(pats)
            s_det = np.array([en_det[pats == p].sum() for p in up]); s_sp = np.array([en_sp[pats == p].sum() for p in up])
            from scipy.stats import spearmanr
            rec.update(n_patterns=int(len(up)), spearman_pattern_scores=float(spearmanr(s_det, s_sp)[0]),
                       patterns_zeroed_by_skip_but_scored_by_sp=int(((s_det == 0) & (s_sp > 0)).sum()),
                       top10_overlap=int(len(set(up[np.argsort(-s_det)[:10]]) & set(up[np.argsort(-s_sp)[:10]]))))
        results.append(rec)
        print(json.dumps(rec), flush=True)

json.dump(results, open(out_path, "w"), indent=1)
