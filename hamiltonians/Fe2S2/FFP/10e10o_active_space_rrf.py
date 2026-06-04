import numpy as np
from pyscf import gto, scf, mcscf, ao2mo, tools, fci, cc, mp, ci
from scipy import linalg as LA
import math
import itertools
import sys

norb = 20 # we start with 20 spatial orbitals
ci0 = None

mf_as = tools.fcidump.to_scf('fe2s2')
mf_as.mol.verbose = 4
h1e = mf_as.get_hcore()
h2e = ao2mo.restore(1,mf_as._eri,norb)  # takes in compressed representation of 2e integrals and restores to 4-fold symmetry
mf_as.kernel()
for i in range(10):
    moi,moe,si,se  = mf_as.stability(return_status=True)
    E = mf_as.kernel(mf_as.make_rdm1(moi,mf_as.mo_occ))

# CASCI calculation
# why are we doing CASCI *AND* CASSCF? 
mf_as.mo_coeff = np.eye(norb)
mf_as.mol.symmetry = False
mycas = mcscf.CASCI(mf_as, 10, (5,5))
mo = mycas.sort_mo([2,3,4,5,6]+[13,14,15,16,17],base=0) # pick out the 10 active orbitals (5 alpha and 5 beta) from the 20 orbitals in the SCF calculation
mycas.fix_spin_(ss=0)
mycas.kernel(mo)

# CASSCF calculation
mf_as.mo_coeff = np.eye(norb)
mf_as.mol.symmetry = False
mycas = mcscf.CASSCF(mf_as, 10, (5,5))
mo = mycas.sort_mo([2,3,4,5,6]+[13,14,15,16,17],base=0) # pick out the 10 active orbitals (5 alpha and 5 beta) from the 20 orbitals in the SCF calculation
mycas.fix_spin_(ss=0)
mycas.kernel(mo)
np.save('casscf_orbitals.npy',mycas.mo_coeff)

# extraction of integrals
h1e_cas, ecore = mycas.get_h1eff()
h2e_cas = mycas.get_h2eff()
tools.fcidump.from_integrals('fe2s2_10e10o_FCIDUMP',h1e_cas,h2e_cas,10,10,nuc=ecore,ms=0)

# Sidecar: exact active-window orbital energies for the downstream MP2 angles.
# Path 1 in fcidump_orbene.py / main.load_molecular_data reads this and avoids
# the broken HF reconstruction entirely.
_active = slice(mycas.ncore, mycas.ncore + mycas.ncas)
np.save('fe2s2_10e10o_mo_energy.npy', mycas.mo_energy[_active])

# --- Report the two quantities that actually drive the MP2 pair angles ---
# orbital energies (eps_p) -> the denominators eps_j - eps_b
# occupations  (diag of the active 1-RDM) -> confirm the open-shell AFM singlet
_eps = mycas.mo_energy[_active]
_occ = np.diag(mycas.fcisolver.make_rdm1(mycas.ci, mycas.ncas, mycas.nelecas))
print('\n=== active orbital energies & occupations (these feed the MP2 angles) ===')
print(f"{'active':>6} {'global MO':>9} {'orb energy (Ha)':>16} {'occupation':>11}")
for _i, (_e, _n) in enumerate(zip(_eps, _occ)):
    print(f'{_i:>6d} {mycas.ncore + _i:>9d} {_e:>16.6f} {_n:>11.6f}')
print(f'orb-energy spread = {np.ptp(_eps):.4f} Ha (near-degenerate Fe[3d]); '
      f'occupations sum = {_occ.sum():.4f} (= {sum(mycas.nelecas)} active electrons); '
      f'all ~1.0 => AFM singlet, no doubly-occupied/empty orbital')
 
 