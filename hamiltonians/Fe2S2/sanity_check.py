import numpy as np
from pyscf import gto, scf, mcscf, ao2mo, tools, fci, cc, mp, ci
from scipy import linalg as LA
import math
import itertools
import sys

norb = 10
ci0 = None

mf_as = tools.fcidump.to_scf('fe2s2_10e10o')
mf_as.mol.verbose = 4
mf_as.kernel()
for i in range(10):
    moi,moe,si,se  = mf_as.stability(return_status=True)
    E = mf_as.kernel(mf_as.make_rdm1(moi,mf_as.mo_occ))

# CASCI calculation
mf_as.mol.symmetry = False
mycas = mcscf.CASSCF(mf_as, 10, (5,5))
mycas.fix_spin_(ss=0)
mycas.kernel()

