"""Lowest singlet energy of H in the span of the spin-completed spatial configurations that the cached
Q-SENSE states can reach (|c| above a threshold in at least one determinant of the configuration).
Read-only on the cache; no repo code imported. Needs numpy, scipy, pyscf.

Usage (from the repository root; label/cache-entry pairs after the FCIDUMP):
  python support_floor_test.py hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805 \
    capped_every_angle experiments/Fe2S2_sweep_end_to_end_2026-10-21/ucsf_cache/ucsf__fe2s2_10e10o_casscf_FCIDUMP_20260805__csf0-9__ucsf0-9__senmax10__mp20.0__avoFalse__ampen-csf__e9960717 \
    legacy_own_rows experiments/Fe2S2_sweep_important_reruns/ucsf_cache/ucsf__fe2s2_10e10o_casscf_FCIDUMP_20260805__csf0-9__ucsf0-9__senmax10__mp20.0__avoFalse__ampen-csf__9f17d0fd
Cache determinants are interleaved spin orbitals (2p, 2p+1); E_FCI is the singlet FCI of that FCIDUMP.
Spin completion = every spin assignment of a spatial configuration (main.py --enrich). Singlet targeting
through H + 1 Ha * S^2 (--enforce_spin_symmetry). No final orbital optimization."""
import sys, json, numpy as np, scipy.sparse.linalg as sla
from pyscf.tools import fcidump
from pyscf import ao2mo
from pyscf.fci import direct_spin1, cistring, spin_op

E_FCI = -116.51718030417177
fd = fcidump.read(sys.argv[1]); norb = fd['NORB']; nelec = (5, 5)
h1, eri, ecore = fd['H1'], ao2mo.restore(1, fd['H2'], norb), fd['ECORE']
h2e = direct_spin1.absorb_h1e(h1, eri, norb, nelec, .5)
strs = cistring.make_strings(range(norb), 5)               # 252 strings, pyscf address order
bits = ((strs[:, None] >> np.arange(norb)) & 1).astype(np.int8)   # (252, norb)
conf_full = bits[:, None, :] + bits[None, :, :]            # spatial occupation of every (alpha, beta) pair
conf_key = (conf_full.astype(np.int64) * (3 ** np.arange(norb))).sum(-1)   # base-3 code, (252, 252)

def lowest_singlet(mask, lam=1.0):
    idx = np.flatnonzero(mask.ravel()); n = idx.size
    def mv(v):
        c = np.zeros(252 * 252); c[idx] = v; c = c.reshape(252, 252)
        hc = direct_spin1.contract_2e(h2e, c, norb, nelec) + lam * spin_op.contract_ss(c, norb, nelec)
        return hc.ravel()[idx]
    op = sla.LinearOperator((n, n), matvec=mv, dtype=float)
    w, v = sla.eigsh(op, k=1, which='SA', tol=1e-12, maxiter=20000)
    c = np.zeros(252 * 252); c[idx] = v[:, 0]; c = c.reshape(252, 252)
    s2 = spin_op.spin_square0(c, norb, nelec)[0]
    e = float(np.einsum('ij,ij', c, direct_spin1.contract_2e(h2e, c, norb, nelec))) + ecore
    return e, s2, n

e, s2, n = lowest_singlet(np.ones((252, 252), bool))
print(f'full space: n={n} E={e:.10f} E-E_FCI={1e3*(e-E_FCI):.6f} mEh S2={s2:.2e}')

for label, base in zip(sys.argv[2::2], sys.argv[3::2]):
    d = np.load(base + '/dets.npy').astype(np.int8); c = np.load(base + '/coeffs.npy')
    m = json.load(open(base + '/manifest.json')); off = m['offsets']
    occ = d[:, 0::2] + d[:, 1::2]                           # interleaved spin orbitals -> spatial occupation
    key = (occ.astype(np.int64) * (3 ** np.arange(norb))).sum(-1)
    allconf = np.unique(key)
    print(f'\n== {label}: {len(c)} support dets, {len(allconf)} spatial configurations, '
          f'{(np.abs(c) < 1e-14).sum()} dets with |c|<1e-14')
    for thr in [1e-14, 1e-10, 1e-8, 1e-7, 1e-6, 1e-5]:
        # max probability of a configuration over the states and determinants that contain it
        reach = np.unique(key[np.abs(c) ** 2 > thr ** 2 if thr == 1e-14 else np.abs(c) ** 2 > thr])
        zero_conf = np.setdiff1d(allconf, reach)
        mask = np.isin(conf_key, reach)
        e, s2, n = lowest_singlet(mask)
        crit = '|c|>1e-14' if thr == 1e-14 else f'|c|^2>{thr:g}'
        print(f'  reachable ({crit}): {len(reach)} configs ({len(zero_conf)} excluded), dim {n}, '
              f'E-E_FCI = {1e3*(e-E_FCI):.4f} mEh, S2 = {s2:.1e}')
    # where are the excluded configurations?
    reach = np.unique(key[np.abs(c) > 1e-14]); zero_conf = np.setdiff1d(allconf, reach)
    if len(zero_conf):
        zc = np.array([[(k // 3 ** p) % 3 for p in range(norb)] for k in zero_conf])
        sen = (zc == 1).sum(1); print('  excluded configs by seniority:', dict(zip(*np.unique(sen, return_counts=True))))
