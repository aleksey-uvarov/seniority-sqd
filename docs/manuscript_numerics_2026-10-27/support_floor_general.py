"""Support-floor test for cached Q-SENSE state families (any norb, closed shell, M_S = 0).

For each cache entry (dets.npy: interleaved spin orbitals 2p, 2p+1; coeffs.npy; one row per support determinant):
  family span    = every spatial configuration that appears in any state's support (amplitude ignored),
  reachable span = every configuration in which some state has a determinant with |c| > 1e-14,
each spin-completed (all spin assignments of a configuration, as main.py --enrich). Reports the lowest singlet
of H (H + 1 Ha S^2, as --enforce_spin_symmetry) in each span, relative to the reference energy given.
No final orbital optimization. Read-only; numpy, scipy (fallback eigensolver) and pyscf.

Usage: python support_floor_general.py FCIDUMP E_REF [--full] LABEL CACHE_DIR [LABEL CACHE_DIR ...]"""
import sys, json, time, numpy as np
from pyscf.tools import fcidump
from pyscf import ao2mo, lib
from pyscf.fci import direct_spin1, cistring, spin_op

args = sys.argv[1:]
fcid, e_ref = args[0], float(args[1]); rest = args[2:]
do_full = rest[:1] == ['--full']; rest = rest[1:] if do_full else rest
fd = fcidump.read(fcid); norb = fd['NORB']; nel = fd['NELEC']; nelec = (nel // 2, nel // 2)
h1, eri, ecore = fd['H1'], ao2mo.restore(1, fd['H2'], norb), fd['ECORE']
h2e = direct_spin1.absorb_h1e(h1, eri, norb, nelec, .5)
link = cistring.gen_linkstr_index_trilidx(range(norb), nelec[0])
strs = cistring.make_strings(range(norb), nelec[0]); na = len(strs)
bits = ((strs[:, None] >> np.arange(norb)) & 1).astype(np.int64)
w3 = 3 ** np.arange(norb, dtype=np.int64)
conf_key = (bits @ w3)[:, None] + (bits @ w3)[None, :]          # base-3 code of the spatial occupation, (na, na)
hdiag_full = direct_spin1.make_hdiag(h1, eri, norb, nelec).reshape(na, na)
n_open = (bits[:, None, :] != bits[None, :, :]).sum(-1)          # singly occupied orbitals; <D|S^2|D> = n_open/2 at M_S = 0

def lowest_singlet(mask, lam=1.0):
    idx = np.flatnonzero(mask.ravel()); n = idx.size
    hd = (hdiag_full + lam * n_open / 2.0).ravel()[idx]
    def hop(v):
        c = np.zeros(na * na); c[idx] = v; c = c.reshape(na, na)
        hc = direct_spin1.contract_2e(h2e, c, norb, nelec, (link, link)) + lam * spin_op.contract_ss(c, norb, nelec)
        return hc.ravel()[idx]
    x0 = np.zeros(n); x0[np.argmin(hd)] = 1.0
    precond = lambda dx, e, *a: dx / (hd - e + 1e-4)
    conv, e, v = lib.davidson1(lambda xs: [hop(x) for x in xs], [x0], precond, tol=1e-10, max_cycle=2000, max_space=40, nroots=1)
    v = v[0]
    if not conv[0]:                                                  # fall back to Lanczos from the Davidson vector
        import scipy.sparse.linalg as sla
        w, vv = sla.eigsh(sla.LinearOperator((n, n), matvec=hop, dtype=float), k=1, which='SA', v0=v, tol=1e-12, maxiter=50000)
        v, conv = vv[:, 0], [True]
    c = np.zeros(na * na); c[idx] = v; c = c.reshape(na, na)
    s2 = spin_op.spin_square0(c, norb, nelec)[0]
    e_h = float(np.einsum('ij,ij', c, direct_spin1.contract_2e(h2e, c, norb, nelec, (link, link)))) + ecore
    return e_h, s2, n, bool(conv[0])

print(f'# {fcid}: norb {norb}, nelec {nelec}, E_ref {e_ref:.10f}')
if do_full:
    t = time.time(); e, s2, n, cv = lowest_singlet(np.ones((na, na), bool))
    print(f'full space: dim {n}, E - E_ref = {1e3*(e-e_ref):.6f} mEh, S2 {s2:.1e}, converged {cv} ({time.time()-t:.0f} s)')
for label, base in zip(rest[0::2], rest[1::2]):
    d = np.load(base + '/dets.npy', mmap_mode='r'); c = np.load(base + '/coeffs.npy')
    m = json.load(open(base + '/manifest.json'))
    occ = np.asarray(d[:, 0::2], dtype=np.int64) + np.asarray(d[:, 1::2], dtype=np.int64)
    key = occ @ w3
    fam = np.unique(key); reach = np.unique(key[np.abs(c) > 1e-14]); lost = np.setdiff1d(fam, reach)
    th = m.get('theta_summary', {}); kf = m['key_fields']
    print(f'\n== {label}: {m["n_entries"]} states, {len(c)} support dets, {len(fam)} configurations; '
          f'angle cap {kf.get("en_csf_angle_cap")}; theta {th}')
    print(f'   dets with |c|<1e-14: {(np.abs(c) < 1e-14).sum()}; configurations unreachable: {len(lost)}')
    if len(lost):
        lc = np.array([[(k // 3 ** p) % 3 for p in range(norb)] for k in lost]); sen = (lc == 1).sum(1)
        print('   unreachable configurations by seniority:', {int(s): int(n) for s, n in zip(*np.unique(sen, return_counts=True))})
    for name, keys in (('family span', fam), ('reachable span', reach)):
        t = time.time(); e, s2, n, cv = lowest_singlet(np.isin(conf_key, keys))
        print(f'   {name:15s}: dim {n:8d}, E - E_ref = {1e3*(e-e_ref):9.4f} mEh, S2 {s2:.1e}, converged {cv} ({time.time()-t:.0f} s)', flush=True)
