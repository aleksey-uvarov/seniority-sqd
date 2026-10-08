"""
Fe2S2 (22e,16o) active space carved out of the Li & Chan (30e,20o) FCIDUMP.
Sister script to 10e10o_active_space_rrf.py.

Orbital labels (0-based), from the MO pictures in the Li-Chan repository
(folders "0 left", "1 fe", "2 s", "3 fe", "4 right") and consistent with the
Coulomb integrals of each orbital against the two Fe 3d blocks:

    0, 1     terminal (thiolate) S on Fe_A   -> frozen, doubly occupied
    2..6     Fe_A 3d                          -> active
    7..12    bridging S 3p                    -> active
    13..17   Fe_B 3d                          -> active
    18, 19   terminal (thiolate) S on Fe_B   -> frozen, doubly occupied

30 - 2*4 = 22 active electrons in 16 orbitals; 4368^2 = 19,079,424 determinants
at Ms = 0.

Two Hamiltonians are written:
  1. CASCI "freeze" : the 16 orbitals exactly as Li & Chan localized them.
                      Needs no CI solve, written within seconds.
  2. CASSCF         : terminal-S <-> active rotations optimized for the singlet.
                      Lower energy, but the active orbitals are no longer purely
                      "Fe 3d + bridging S".

Differences from the 10e10o script, on purpose:
  * No SCF / stability loop. Its result was discarded there too (mo_coeff is
    reset to the identity before every CASCI/CASSCF call).
  * No fix_spin_ penalty. In this localized basis the penalty makes Davidson
    stall (shift=0.5 did not converge in 400 cycles for S=4). The singlet is
    obtained with direct_spin0, which only admits even S; <S^2> is checked.
"""
import numpy as np
from pyscf import mcscf, tools, fci

fcidump_in = 'fe2s2'            # Li & Chan (30e,20o) FCIDUMP
norb = 20
fe_a       = [2, 3, 4, 5, 6]
bridging_s = [7, 8, 9, 10, 11, 12]
fe_b       = [13, 14, 15, 16, 17]
active_pick = fe_a + bridging_s + fe_b      # native Li-Chan order: Fe_A | S | Fe_B
ncas = len(active_pick)                     # 16
nelecas = (11, 11)                          # 22 active electrons, Ms = 0

RUN_CASSCF = False               # expensive: every macro iteration needs several 19M-determinant solves
DAVIDSON_MAX_SPACE = 16          # each vector is 153 MB; ~2*max_space of them are held


def singlet_solver():
    solver = fci.direct_spin0.FCI()          # singlet-symmetric CI vector: even S only
    solver.conv_tol = 1e-10
    solver.max_cycle = 1000
    solver.max_space = DAVIDSON_MAX_SPACE
    return solver


mf_as = tools.fcidump.to_scf(fcidump_in)
mf_as.mol.verbose = 4
mf_as.mol.symmetry = False
mf_as.mo_coeff = np.eye(norb)               # work directly in the FCIDUMP orbitals

# ---------------------------------------------------------------------------
# CASCI "freeze": integrals first (no CI needed), then the singlet energy
# ---------------------------------------------------------------------------
mycasci = mcscf.CASCI(mf_as, ncas, nelecas)
mo_casci = mycasci.sort_mo(active_pick, base=0)     # core = [0, 1, 18, 19]
assert mycasci.ncore == 4

h1e_cas, ecore = mycasci.get_h1eff(mo_casci)
h2e_cas = mycasci.get_h2eff(mo_casci)
tools.fcidump.from_integrals('fe2s2_22e16o_casci_FCIDUMP', h1e_cas, h2e_cas,
                             ncas, sum(nelecas), nuc=ecore, ms=0)
print(f'wrote fe2s2_22e16o_casci_FCIDUMP   (ECORE = {ecore:.10f} Ha)')

mycasci.fcisolver = singlet_solver()
mycasci.kernel(mo_casci)
s2_casci = mycasci.fcisolver.spin_square(mycasci.ci, ncas, nelecas)[0]
print(f'CASCI  S=0: E = {mycasci.e_tot:.10f} Ha   <S^2> = {s2_casci:.6f}   '
      f'converged = {mycasci.fcisolver.converged}')
if abs(s2_casci) > 1e-4:
    print('WARNING: lowest even-spin state is not a singlet; this carve is not antiferromagnetic.')

# ---------------------------------------------------------------------------
# CASSCF: only the 4 x 16 terminal-S <-> active rotations exist (no virtuals)
# ---------------------------------------------------------------------------
if RUN_CASSCF:
    mf_as.mo_coeff = np.eye(norb)
    mycas = mcscf.CASSCF(mf_as, ncas, nelecas)
    mo_guess = mycas.sort_mo(active_pick, base=0)
    mycas.fcisolver = singlet_solver()
    mycas.conv_tol = 1e-8
    mycas.conv_tol_grad = 1e-5
    mycas.max_cycle_macro = 100
    mycas.kernel(mo_guess, ci0=mycasci.ci)
    if not mycas.converged:
        print('WARNING: CASSCF did NOT converge; do not use the CASSCF artifacts.')
    np.save('casscf_orbitals_22e16o.npy', mycas.mo_coeff)

    h1e_cas, ecore = mycas.get_h1eff()
    h2e_cas = mycas.get_h2eff()
    tools.fcidump.from_integrals('fe2s2_22e16o_casscf_FCIDUMP', h1e_cas, h2e_cas,
                                 ncas, sum(nelecas), nuc=ecore, ms=0)

    s2 = mycas.fcisolver.spin_square(mycas.ci, ncas, nelecas)[0]
    occ = np.diag(mycas.fcisolver.make_rdm1(mycas.ci, ncas, nelecas))
    active = slice(mycas.ncore, mycas.ncore + ncas)
    # mo_coeff is expressed in the original 20 orthonormal FCIDUMP orbitals, so
    # squared coefficients on the 16 picked rows are an exact population measure.
    kept = np.sum(mycas.mo_coeff[active_pick, active] ** 2, axis=0)

    print(f'CASSCF S=0: E = {mycas.e_tot:.10f} Ha   <S^2> = {s2:.6f}   '
          f'converged = {mycas.converged}')
    print(f'CASSCF - CASCI = {(mycas.e_tot - mycasci.e_tot) * 1e3:.3f} mHa')
    print('\n=== CASSCF active orbitals ===')
    print(f"{'active':>6} {'ref orb':>8} {'occupation':>11} {'weight on picked 16':>20}")
    for i in range(ncas):
        print(f'{i:>6d} {active_pick[i]:>8d} {occ[i]:>11.6f} {kept[i]:>20.4f}')
    print(f'occupations sum = {occ.sum():.4f} (= {sum(nelecas)} active electrons); '
          f'mean terminal-S leakage = {1 - kept.mean():.4f}')
