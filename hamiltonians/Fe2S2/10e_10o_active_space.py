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
tools.fcidump.from_integrals('fe2s2_10e10o',h1e_cas,h2e_cas,10,10,nuc=ecore,ms=0)

