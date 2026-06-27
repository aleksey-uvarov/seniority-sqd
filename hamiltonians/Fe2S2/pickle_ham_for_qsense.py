"""
prep_hamiltonian.py
-------------------
Converts the Fe2S2 FCIDUMP (10e, 10o active space) to the pickle format
that Q-SENSE expects for --orbital_type=MCSCF:

    pickle.dump([Enuc, obt_spatial, tbt_spatial, orbene, nelec, nactmo, nactel], f)

Convention for tbt_spatial (from Q-SENSE's flatten_tbt4D_to_V2D docstring):
    tbt_spatial[p,q,r,s] = <p(1)q(2)|r(2)s(1)>
                          = (ps|qr)  in chemist notation

Run from the directory containing fe2s2_10e10o_FCIDUMP:
    python prep_hamiltonian.py
"""

import numpy as np
import pickle
from pyscf import tools, ao2mo

# ── 1.  Read FCIDUMP and run HF within the CAS-MO space ──────────────────────
FCIDUMP = 'fe2s2_10e10o_FCIDUMP'
OUTPUT  = 'fe2s2_10e10o_phys_spatial'   # this is the -f argument for Q-SENSE

mf = tools.fcidump.to_scf(FCIDUMP)
mf.mol.verbose = 3
mf.kernel()

# Optionally stabilise (mirrors your sanity_check.py)
for _ in range(5):
    mo_new, _, _, _ = mf.stability(return_status=True)
    mf.kernel(mf.make_rdm1(mo_new, mf.mo_occ))

norb  = mf.mol.nao_nr()        # 10
nelec = mf.mol.nelectron        # 10
print(f'norb={norb}, nelec={nelec}')

# ── 2.  Extract integrals in the canonical HF-MO basis ───────────────────────
# (orbital energies and integrals must be in the same basis)
mo = mf.mo_coeff                # (norb, norb) unitary, maps FCIDUMP basis → canonical MOs

h1e_fcidump = mf.get_hcore()   # 1e integrals in FCIDUMP basis (includes frozen-core effective terms)
h2e_fcidump = ao2mo.restore(1, mf._eri, norb)  # full (norb,norb,norb,norb) in chemist notation

# Rotate to canonical MO basis
obt_spatial = mo.T @ h1e_fcidump @ mo                                  # (norb, norb)
h2e_mo      = ao2mo.full(h2e_fcidump, mo, compact=False).reshape(norb, norb, norb, norb)

# ── 3.  Convert 2e integrals: chemist (pq|rs) → Q-SENSE physicist ────────────
# Q-SENSE convention:  tbt[p,q,r,s] = <p(1)q(2)|r(2)s(1)> = (ps|qr)_chemist
# so  tbt[p,q,r,s] = h2e_mo[p,s,q,r]
tbt_spatial = np.einsum('psqr->pqrs', h2e_mo)

# ── 4.  Remaining quantities ──────────────────────────────────────────────────
Enuc   = mf.mol.energy_nuc()   # ECORE from FCIDUMP = nuc repulsion + frozen-core energy
orbene = mf.mo_energy           # canonical HF orbital energies (used only for MP2 pre-screening)
nactmo = norb                   # 10
nactel = nelec                  # 10

# ── 5.  Sanity checks ─────────────────────────────────────────────────────────
print(f'Enuc   = {Enuc:.8f}')
print(f'orbene = {orbene}')
assert obt_spatial.shape == (norb, norb)
assert tbt_spatial.shape == (norb, norb, norb, norb)

# Quick symmetry check on tbt: <pq|rs> = <qp|sr>
assert np.allclose(tbt_spatial, tbt_spatial.transpose(1,0,3,2)), "tbt symmetry broken"

# ── 6.  Save ──────────────────────────────────────────────────────────────────
with open(OUTPUT, 'wb') as f:
    pickle.dump([Enuc, obt_spatial, tbt_spatial, orbene, nelec, nactmo, nactel], f)

print(f'\nSaved to: {OUTPUT}')
print('Use  -f fe2s2_10e10o_phys_spatial  when calling Q-SENSE.')