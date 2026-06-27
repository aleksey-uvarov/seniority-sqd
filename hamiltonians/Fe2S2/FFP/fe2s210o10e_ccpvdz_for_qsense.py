"""
Generate the Q-SENSE 'phys_spatial' pickle for the Fe2S2 iron-sulfur cluster
in the 10-orbital / 10-electron active space, starting from the `fe2s2` FCIDUMP.

This mirrors the existing FCIDUMP generator (10e10o_active_space_rrf.py) but, in
addition to the FCIDUMP, it writes the pickle that the qsense driver
(CSF_UCSF_onidx.py) consumes for an "MCSCF" Hamiltonian:

    [Enuc, obt_spatial, tbt_spatial, orbene, nelec, nactmo, nactel]

where
  Enuc        : effective core energy ecore  (FCIDUMP constant + the 10 frozen
                doubly-occupied core orbitals folded in)        -- scalar
  obt_spatial : effective 1e integrals in the active MO basis   -- (nact, nact)
  tbt_spatial : 2e integrals, PHYSICIST ordering with the 1/2 factor, i.e.
                tbt[p,q,r,s] for  a_p^+ a_q^+ a_r a_s            -- (nact,)*4
  orbene      : active CASSCF orbital energies                  -- (nact,)
  nelec       : electrons in this (active) Hamiltonian = 10
  nactmo      : number of active spatial orbitals = 10
  nactel      : number of active electrons = 10

The 2e ordering is built to be byte-for-byte identical to what the molecular
example scripts (n2_S0*.py / h2o_sto3g.py) produce via
    g = 0.5 * einsum('psqr,pa,qb,rc,sd->abcd', g_ao_chem, O,O,O,O)
For an MO-basis chemist tensor eri[p,q,r,s] = (pq|rs) this is exactly
    tbt[a,b,c,d] = 0.5 * eri[a,d,b,c]
and the loader's tbt_phys_spatial_to_spin expands it with the
(alpha,alpha,alpha,alpha)/(beta,beta,beta,beta)/(alpha,beta,beta,alpha)/
(beta,alpha,alpha,beta) blocks.

Run from the qsense run directory:                 then run qsense with:
    python fe2s2_10o10e_qsense_phys.py             --act_start 0 --act_end 9 --S_x2 0

------------------------------------------------------------------------------
ORBITAL ORDERING / SYMMETRY SENSITIVITY  -- read before changing the run setup
------------------------------------------------------------------------------
The active orbitals are written in their NATIVE CASSCF order (the order produced
by sort_mo + canonicalization), NOT sorted by orbital energy. This is the
correct choice *because symmetry is off* in this workflow, i.e. the qsense driver
(CSF_UCSF_onidx.py) runs with `l_no_sym = True`. Concretely:

  * The driver's axial-symmetry detector (CSF_UCSF_onidx.py ~L187-192) flags a
    symmetry pair by spotting ADJACENT degenerate orbital energies
    (np.isclose(orbene[i], orbene[i+1])). That adjacency requirement is the only
    thing that would force an energy sort -- and with `l_no_sym = True` the
    detector's result is discarded (L199-201 set l_axial_sym = False). So with
    symmetry off, the ordering of the active orbitals is irrelevant to the
    physics, and native order keeps this pickle index-consistent with the
    FCIDUMP and the *_mo_energy.npy that are written here in the same order.

  * This system additionally has NO exact spatial symmetry (mol.symmetry = False
    on the FCIDUMP SCF). The Fe[3d] near-degeneracy (~0.02 Ha spread) is an
    electronic/strong-correlation effect, not a symmetry degeneracy, and stays
    well outside np.isclose's default tolerance, so it would not trip the
    detector even if it were active.

IF YOU LATER TURN SYMMETRY ON (l_no_sym = False) OR USE A PARTIAL ACTIVE WINDOW
(--act_start > 0): you must energy-sort the active orbitals, applying ONE single
permutation consistently to orbene, obt (both axes), tbt (all four axes), AND the
re-dumped FCIDUMP and *_mo_energy.npy together. A sort is just a relabeling and
changes no converged result, but (a) sorting orbene without permuting obt/tbt, or
(b) sorting this pickle while leaving the FCIDUMP/npy in native order, will
silently corrupt the Hamiltonian / the MP2 denominators. One canonical order
across every artifact, or none.
"""

import os
import math
import pickle
import numpy as np
from pyscf import mcscf, ao2mo, tools, fci

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
fcidump_in   = 'fe2s2'          # input FCIDUMP (20 spatial orbitals, 30 electrons)
norb         = 20               # spatial orbitals in the FCIDUMP
nact         = 10               # active spatial orbitals
nelec_act    = (5, 5)           # (alpha, beta) active electrons -> 10 active e-
active_pick  = [2, 3, 4, 5, 6] + [13, 14, 15, 16, 17]   # global MO indices (base=0)
moltag       = 'fe2s2'
outdir       = 'hamiltonians'

# Ground-state character analysis (printed after the artifacts are written, so a
# slow/interrupted analysis never costs you the pickle). Set False for fast
# regeneration. STATE_SPECIFIC_LADDER re-optimizes orbitals per spin (≈6 small
# CASSCF, a few minutes) and is the variational answer to "which spin is lowest".
ANALYZE_GROUND_STATE   = True
STATE_SPECIFIC_LADDER  = True
LARGE_CI_TOL           = 0.03      # report determinants with |coeff| above this
max_seniority_probe    = 4         # the qsense --max_seniority you intend to use
VERBOSE_DUMPS          = True      # print Fock/integral matrices + .analyze() (Toby-style)

fcidump_out  = f'{moltag}_10e10o_FCIDUMP'
pickle_out   = os.path.join(outdir, f'{moltag}_10o10e_phys_spatial')
orbene_npy   = f'{moltag}_10e10o_mo_energy.npy'

os.makedirs(outdir, exist_ok=True)


# --- printing helpers in the style of the original utils_misc scripts --------
def print_matrix(matrix, n_per_group=6):
    matrix = np.asarray(matrix)
    ncol = matrix.shape[1]
    for imin in range(0, ncol, n_per_group):
        imax = min(imin + n_per_group, ncol)
        for row in matrix[:, imin:imax]:
            print(' '.join(f'{num:12.6f}' for num in row))
        print('')


def print_eigen_solution(eigen_values, eigen_vectors, n_per_group=5):
    eigen_vectors = np.asarray(eigen_vectors)
    nsol = len(eigen_values)
    for imin in range(0, nsol, n_per_group):
        imax = min(imin + n_per_group, nsol)
        print(' '.join(f'{v:12.6f}' for v in eigen_values[imin:imax]))
        print('')
        for row in eigen_vectors[:, imin:imax]:
            print(' '.join(f'{c:12.6f}' for c in row))
        print('')

# ---------------------------------------------------------------------------
# 1) SCF on the FCIDUMP, stabilized to an internally stable solution
# ---------------------------------------------------------------------------
mf_as = tools.fcidump.to_scf(fcidump_in)
mf_as.mol.verbose = 4
mf_as.kernel()
for _ in range(10):
    moi, moe, si, se = mf_as.stability(return_status=True)
    mf_as.kernel(mf_as.make_rdm1(moi, mf_as.mo_occ))

# ---------------------------------------------------------------------------
# 2) CASCI then CASSCF in the 10o(5,5)e active space (kept faithful to the
#    original generator). CASSCF orbitals/integrals are what we pickle.
# ---------------------------------------------------------------------------
mf_as.mo_coeff = np.eye(norb)
mf_as.mol.symmetry = False
mycasci = mcscf.CASCI(mf_as, nact, nelec_act)
mycasci.sort_mo(active_pick, base=0)
mycasci.fix_spin_(ss=0)
mycasci.kernel(mycasci.sort_mo(active_pick, base=0))

mf_as.mo_coeff = np.eye(norb)
mf_as.mol.symmetry = False
mycas = mcscf.CASSCF(mf_as, nact, nelec_act)
mo = mycas.sort_mo(active_pick, base=0)
mycas.fix_spin_(ss=0)
mycas.kernel(mo)
np.save('casscf_orbitals.npy', mycas.mo_coeff)

ncore = mycas.ncore                 # 10 doubly-occupied inactive orbitals
ncas  = mycas.ncas                  # 10
nelecas = mycas.nelecas             # (5, 5)
n_active_elec = int(sum(nelecas))   # 10

# ---------------------------------------------------------------------------
# 3) Active-space effective integrals
# ---------------------------------------------------------------------------
h1e_cas, ecore = mycas.get_h1eff()              # (nact, nact), scalar core energy
h2e_cas        = mycas.get_h2eff()              # packed (chemist) active ERIs
eri_chem       = ao2mo.restore(1, h2e_cas, ncas)  # (pq|rs) chemist, shape (nact,)*4

# Keep writing the FCIDUMP too (unchanged behavior).
tools.fcidump.from_integrals(fcidump_out, h1e_cas, h2e_cas, ncas, n_active_elec,
                             nuc=ecore, ms=0)

# Physicist-ordered tbt with the 1/2 factor, matching the molecular generators.
#   tbt[a,b,c,d] = 0.5 * eri_chem[a,d,b,c]
tbt_phys = 0.5 * np.einsum('adbc->abcd', eri_chem)

# Active CASSCF orbital energies (this is the sidecar .npy content). These feed
# the MP2 pair angles and the axial-symmetry/degeneracy detection in qsense.
#
# NOTE (symmetry sensitivity): kept in NATIVE CASSCF order, NOT energy-sorted.
# Valid only because symmetry is off (l_no_sym = True) -- see the ORBITAL
# ORDERING note in the module docstring. If you enable symmetry or use a partial
# active window, apply one consistent energy sort here to orbene AND to
# h1e_cas / eri_chem / the FCIDUMP write below, e.g.:
#     perm   = np.argsort(mycas.mo_energy[active])
#     orbene = orbene[perm]; h1e_cas = h1e_cas[np.ix_(perm, perm)]
#     eri_chem = eri_chem[np.ix_(perm, perm, perm, perm)]   # rebuild tbt_phys after
# (and re-dump the FCIDUMP from the permuted integrals so all artifacts agree).
active = slice(ncore, ncore + ncas)
orbene = np.asarray(mycas.mo_energy[active]).copy()
np.save(orbene_npy, orbene)

# ---------------------------------------------------------------------------
# 4) Self-check: reconstruct the CASSCF energy from exactly what we pickle.
#    eri_chem[p,q,r,s] = 2 * tbt_phys[p,r,s,q], and PySCF's 2-RDM satisfies
#    E2 = 0.5 * einsum('pqrs,pqrs', eri_chem, dm2).
# ---------------------------------------------------------------------------
dm1, dm2 = mycas.fcisolver.make_rdm12(mycas.ci, ncas, nelecas)
eri_from_tbt = 2.0 * np.einsum('prsq->pqrs', tbt_phys)
E_recon = (ecore
           + np.einsum('pq,pq->', h1e_cas, dm1)
           + 0.5 * np.einsum('pqrs,pqrs->', eri_from_tbt, dm2))
assert abs(E_recon - mycas.e_tot) < 1e-7, \
    f'Integral self-check failed: {E_recon} vs {mycas.e_tot}'

# ---------------------------------------------------------------------------
# 5) Write the qsense 'MCSCF' phys_spatial pickle
#    [Enuc, obt_spatial, tbt_spatial, orbene, nelec, nactmo, nactel]
#    For this effective active-space Hamiltonian the whole orbital window IS the
#    active space, so nelec == nactel == 10 and (at run time) --act_start 0.
# ---------------------------------------------------------------------------
Enuc        = float(ecore)
obt_spatial = np.asarray(h1e_cas).copy()
tbt_spatial = tbt_phys
nelec       = n_active_elec
nactmo      = ncas
nactel      = n_active_elec

with open(pickle_out, 'wb') as f:
    pickle.dump([Enuc, obt_spatial, tbt_spatial, orbene, nelec, nactmo, nactel], f)

# ---------------------------------------------------------------------------
# Report: artifacts (label + numbers, in the style of the original scripts)
# ---------------------------------------------------------------------------
ss_gs, mult_gs = mycas.fcisolver.spin_square(mycas.ci, ncas, nelecas)
occ_diag = np.diag(dm1)
print('\n=== Fe2S2 10o10e -> qsense phys pickle ===')
print(f'CASSCF e_tot         : {mycas.e_tot:.10f} Ha')
print(f'<S^2>, 2S+1          : {ss_gs:.6f}, {mult_gs:.4f}')
print(f'energy self-check    : {E_recon:.10f} Ha  (|diff| = {abs(E_recon-mycas.e_tot):.2e})')
print(f'ecore (Enuc)         : {Enuc:.10f} Ha')
print(f'obt_spatial shape    : {obt_spatial.shape}')
print(f'tbt_spatial shape    : {tbt_spatial.shape}')
print(f'nelec/nactmo/nactel  : {nelec} / {nactmo} / {nactel}')
print(f'wrote: {pickle_out}')
print(f'wrote: {fcidump_out}')
print(f'wrote: {orbene_npy}')
print(f'qsense args          : -f {pickle_out} --act_start 0 --act_end {ncas-1} --S_x2 0')

# ---------------------------------------------------------------------------
# Ground-state character analysis (answers: ground-state spin? ground-state
# CSF / closed shell?). Active index 0..9 == global MO {ncore..ncore+ncas-1}.
# ---------------------------------------------------------------------------
if ANALYZE_GROUND_STATE:
    HA2CM = 219474.6313708     # Hartree -> cm^-1

    # verbose matrix/orbital dumps, like n2_S0.py / h2o_sto3g.py
    if VERBOSE_DUMPS:
        print('\n=== FCIDUMP-SCF Fock matrix (active block, MO basis) ===')
        print_matrix(np.asarray(mf_as.get_fock())[active, active])
        print('=== effective 1e integrals h1e_cas (obt_spatial) ===')
        print_matrix(obt_spatial)
        print('=== active 1-RDM (spatial) ===')
        print_matrix(dm1)
        print('=== CASSCF active orbital energies & active-block coefficients ===')
        print_eigen_solution(orbene, np.asarray(mycas.mo_coeff)[active, active])
        # mcscf.analyze() is not called: its AO-population step is undefined for
        # an FCIDUMP (no AO basis) and it rotates ci/mo in place. Its only
        # meaningful piece here, the natural occupations, is printed instead.
        print('=== CASSCF natural-orbital occupations (eig of active 1-RDM) ===')
        print('   ' + np.array2string(np.linalg.eigvalsh(dm1)[::-1],
                                       precision=5, floatmode='fixed'))

    # active orbital energies & occupations (mirrors the original Fe2S2 script)
    print('\n=== active orbital energies & occupations (feed the MP2 angles) ===')
    print(f"{'active':>6} {'global MO':>9} {'orb energy (Ha)':>16} {'diag occ':>10}")
    for i, (e, n) in enumerate(zip(orbene, occ_diag)):
        print(f'{i:>6d} {ncore + i:>9d} {e:>16.6f} {n:>10.4f}')
    noons = np.linalg.eigvalsh(dm1)[::-1]
    n_open = int(np.sum((noons > 0.1) & (noons < 1.9)))
    print(f'orb-energy spread (Ha)                 : {np.ptp(orbene):.4f}')
    print(f'NOONs                                  : '
          f'{np.array2string(noons, precision=4, floatmode="fixed")}')
    print(f'orbitals partially occupied (0.1<n<1.9): {n_open} / {ncas}')

    # CSF-level character: spatial configurations + seniority distribution.
    # A CSF is a spin-adapted combination of the determinants of one spatial
    # configuration; seniority = # singly-occupied orbitals also sets the right
    # qsense --max_seniority.
    civec = np.asarray(mycas.ci)
    na_e, nb_e = nelecas
    strs_a = fci.cistring.make_strings(range(ncas), na_e)
    strs_b = fci.cistring.make_strings(range(ncas), nb_e)
    civec = civec.reshape(len(strs_a), len(strs_b))
    sen_w, cfg_w = {}, {}
    for ia, A in enumerate(strs_a):
        row = civec[ia]
        for ib, B in enumerate(strs_b):
            w = row[ib] * row[ib]
            if w < 1e-12:
                continue
            singly = int(A) ^ int(B)
            doubly = int(A) & int(B)
            Om = bin(singly).count('1')
            sen_w[Om] = sen_w.get(Om, 0.0) + w
            cfg_w[(doubly, singly)] = cfg_w.get((doubly, singly), 0.0) + w

    def occ_string(doubly, singly, n):
        return ''.join('2' if (doubly >> p) & 1 else ('1' if (singly >> p) & 1 else '0')
                       for p in range(n))

    def n_csf(Omega, S):             # # spin-S CSFs in a seniority-Omega config
        if Omega < 2 * S:
            return 0
        return int(round((2 * S + 1) / (Omega / 2 + S + 1)
                         * math.comb(Omega, int(Omega / 2 - S))))

    print('\n=== seniority distribution (Omega = # singly-occupied) ===')
    for Om in sorted(sen_w):
        print(f'  seniority {Om:>2d} : {sen_w[Om]:>7.4f}  {"#" * int(round(60 * sen_w[Om]))}')
    w_le = sum(v for k, v in sen_w.items() if k <= max_seniority_probe)
    print(f'  cumulative weight seniority <= {max_seniority_probe} : {w_le:.4f}')

    print('\n=== dominant spatial configurations (2=doubly 1=singly 0=empty, orb 0..9) ===')
    top_cfg = sorted(cfg_w.items(), key=lambda kv: -kv[1])[:8]
    print(f"{'weight':>8} {'Omega':>6}  occupation")
    for (doubly, singly), w in top_cfg:
        print(f'{w:>8.4f} {bin(singly).count("1"):>6d}  {occ_string(doubly, singly, ncas)}')
    lead_doubly, lead_singly = top_cfg[0][0]
    lead_Om = bin(lead_singly).count('1')
    lead_ndoc = bin(lead_doubly).count('1')
    print(f'leading config: weight {top_cfg[0][1]:.4f}  seniority {lead_Om}  '
          f'n_doubly {lead_ndoc}  n_singlet_CSF {n_csf(lead_Om, 0)}')

    # leading Slater determinants (spin couplings of the dominant configuration)
    dets = sorted(mycas.fcisolver.large_ci(mycas.ci, ncas, nelecas,
                                           tol=LARGE_CI_TOL, return_strs=False),
                  key=lambda t: -abs(t[0]))
    print(f'\n=== leading Slater determinants (|coeff| > {LARGE_CI_TOL:g}) ===')
    print(f"{'weight':>8} {'coeff':>9}   alpha-occ / beta-occ (active idx)   #doubly")
    for c, oa, ob in dets[:6]:
        oa = [int(x) for x in oa]; ob = [int(x) for x in ob]
        print(f'{c*c:>8.4f} {c:>+9.4f}   a={oa} b={ob}   {len(set(oa) & set(ob))}')

    # spin ladder: lowest root of each Ms=S sector (na,nb)=(5+S,5-S), at the
    # CASSCF orbitals. For an AFM, lowest root of Ms=S == lowest total-spin-S.
    print('\n=== spin ladder S=0..5 (vertical CASCI @ CASSCF orbitals) ===')
    print(f"{'S':>3} {'(na,nb)':>9} {'E (Ha)':>16} {'dE (cm^-1)':>12} {'<S^2>':>8}")
    na0 = sum(nelecas) // 2
    E_vert = []
    for S in range(6):
        ne = (na0 + S, na0 - S)
        casci = mcscf.CASCI(mf_as, ncas, ne)
        casci.fcisolver = fci.direct_spin1.FCI()
        casci.verbose = 0
        casci.kernel(mycas.mo_coeff)
        E_vert.append(casci.e_tot)
    E_vert = np.array(E_vert)
    for S in range(6):
        print(f'{S:>3} {f"({na0+S},{na0-S})":>9} {E_vert[S]:>16.8f} '
              f'{(E_vert[S]-E_vert[0])*HA2CM:>12.1f} {S*(S+1):>8.3f}')
    print(f'lowest spin (vertical) : S = {int(np.argmin(E_vert))}')

    # state-specific (variational) ladder + Heisenberg J fit  E(S)=E0+J*S(S+1)
    if STATE_SPECIFIC_LADDER:
        print('\n=== state-specific ladder (CASSCF per spin) ===')
        print(f"{'S':>3} {'E (Ha)':>16} {'dE (cm^-1)':>12} {'<S^2>':>8}")
        E_ss = []
        for S in range(6):
            ne = (na0 + S, na0 - S)
            try:
                cs = mcscf.CASSCF(mf_as, ncas, ne)
                cs.verbose = 0
                cs.kernel(mycas.mo_coeff)
                s2, _ = cs.fcisolver.spin_square(cs.ci, ncas, ne)
                E_ss.append(cs.e_tot)
                dE = 0.0 if S == 0 else (cs.e_tot - E_ss[0]) * HA2CM
                print(f'{S:>3} {cs.e_tot:>16.8f} {dE:>12.1f} {s2:>8.3f}')
            except Exception as exc:
                E_ss.append(np.nan)
                print(f'{S:>3}  CASSCF failed: {exc}')
        E_ss = np.array(E_ss)
        if np.all(np.isfinite(E_ss)):
            x = np.array([S * (S + 1) for S in range(6)], dtype=float)
            J = np.polyfit(x, E_ss, 1)[0]
            print(f'Heisenberg J (E(S)=E0+J*S(S+1)) : {J:.6f} Ha = {J*HA2CM:.1f} cm^-1')
            print(f'lowest spin (state-specific)    : S = {int(np.argmin(E_ss))}')
            