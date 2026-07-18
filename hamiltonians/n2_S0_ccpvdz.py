import numpy as np
import pyscf as ps
from pyscf import mcscf
import sys
sys.path.append('../')
from utils_vis import *
from utils_misc import *
from math import (
    sin,
    cos,
    radians
)
import pickle

lsave_int = True
lmoread = False
luse_sorted_orb = True
lpurify_pixy = True

rNN = float(sys.argv[1])
zN = 0.5*rNN

geo = [ ['N', [0,0, zN]], ['N', [0,0, -zN]] ]
#basis_set = 'sto3g'
basis_set = 'ccpvdz'
moltag = 'n2'

#mol = ps.gto.Mole(atom = geo, basis = 'ccpvdz', verbose = 4)
mol = ps.gto.Mole(atom = geo, basis = basis_set, verbose = 4)
mol.build()
n_elec = mol.nelectron
mf = ps.scf.RHF(mol)
mf.kernel()
print(dir(mf))
fock_matrix = mf.get_fock()
print(f'\nFock Matrix in Spatial AO basis:\n')
print_matrix(fock_matrix)
cmo_coef_in_ao_basis = mf.mo_coeff
print(f'\ncmo coefficients in ao basis\n')
print_eigen_solution(mf.mo_energy,cmo_coef_in_ao_basis)
orbene_rhf = mf.mo_energy

nmo = orbene_rhf.shape[0]
print(f'Number of spatial mo: {nmo}')
idx_sorted = [i for i in range(nmo)]
idx_sorted = np.array(idx_sorted)
print(f'idx_sorted: {idx_sorted}')

filnam = f'{moltag}_{basis_set}_{rNN}_rhf'
vsh_start = 2
vsh_end   = 9
list_vsh_orb = []
for iorb in range(vsh_start,vsh_end+1):
    list_vsh_orb.append(iorb)
save_molecular_orbitals(mol, mf, filnam,list_vsh_orb)


ncas, nelecas = 8, 10
n_states = 1
#weights = np.ones(n_states)/n_states
weights = np.array([1.0])
weights /= 1.0

#Read in initial guess of orbitals
if lmoread:
    phys_filename = f'coef_orb_saved'
    with open(phys_filename, 'rb') as f:
        initial_mo_guess = pickle.load(f)

#mcscf_calc = mcscf.CASSCF(mf, ncas, nelecas).state_average_(weights)
mcscf_calc = mcscf.CASSCF(mf, ncas, nelecas)
#Targetting singlet state
mcscf_calc.fix_spin_(ss=0)
print(dir(mcscf_calc))
if lmoread:
    mcscf_calc.kernel(initial_mo_guess)
else:
    mcscf_calc.kernel()

fock_matrix_mcscf = mcscf_calc.get_fock()
print(f'\nMCSCF Fock Matrix')
print_matrix(fock_matrix_mcscf)
print(f'\ncas cmo coefficients in ao basis\n')
orbene_mcscf = mcscf_calc.mo_energy
mocoef_mcscf = mcscf_calc.mo_coeff


#sort all mcscf orbitals based on their energies
#idx = mcscf_calc.mo_energy.argsort()
#orbene_mcscf_sorted = mcscf_calc.mo_energy[idx]
#mocoef_mcscf_sorted = mcscf_calc.mo_coeff[:,idx]
#Only sort the active orbitals according to their energies
ninact_orb = (n_elec - nelecas) // 2
list_act_orb = []
for iorb in range(ninact_orb,ninact_orb+ncas):
    list_act_orb.append(iorb)
idx = mcscf_calc.mo_energy[ninact_orb:ninact_orb+ncas].argsort()
print(f'sorted idx: {idx}')
for ii in range(len(idx)):
    idx_sorted[ii+ninact_orb] = idx[ii] + ninact_orb
print(f'sorted idx: {idx_sorted}')
orbene_mcscf_sorted = mcscf_calc.mo_energy[idx_sorted]
mocoef_mcscf_sorted = mcscf_calc.mo_coeff[:,idx_sorted]

list_1_pixy = [3,4]
if lpurify_pixy:
    purify_pixy(mocoef_mcscf,orbene_mcscf,list_1_pixy)
    purify_pixy(mocoef_mcscf_sorted,orbene_mcscf_sorted,list_1_pixy)

#print_eigen_solution(orbene_mcscf_sorted,mocoef_mcscf_sorted)
print('\nMCSCF ORBITALS:')
print_eigen_solution(orbene_mcscf,mocoef_mcscf)
print('\nMCSCF ORBITALS sorted by energies:')
print_eigen_solution(orbene_mcscf_sorted,mocoef_mcscf_sorted)

#save orbital as initial guess of next calculation
phys_filename = f'coef_orb_saved_{moltag}_rNN{rNN}_{ncas}o{nelecas}e'
with open(phys_filename, 'wb') as f:
    if luse_sorted_orb: 
        pickle.dump(mocoef_mcscf_sorted,f)
    else:
        pickle.dump(mocoef_mcscf,f)

mcscf_calc.verbose = 4
mcscf_calc.analyze()
#mcscf_calc_2nd = mcscf.CASSCF(mf, ncas, nelecas).state_average_(weights)
mcscf_calc_2nd = mcscf.CASSCF(mf, ncas, nelecas)
mcscf_calc_2nd.fix_spin_(ss=0)
if luse_sorted_orb:
    mcscf_calc_2nd.kernel(mocoef_mcscf_sorted)
else:
    mcscf_calc_2nd.kernel(mocoef_mcscf)
#print_eigen_solution(mcscf_calc_2nd.mo_energy,mcscf_calc_2nd.mo_coeff)
mcscf_calc_2nd.verbose = 4
mcscf_calc_2nd.analyze()
filnam = f'{moltag}_{basis_set}_{ncas}o{nelecas}e_{rNN}'
if luse_sorted_orb:
    save_molecular_orbitals_tz(mol, mocoef_mcscf_sorted, filnam,list_act_orb) #time consuming. Comment off only when needed.
else:
    save_molecular_orbitals_tz(mol, mocoef_mcscf, filnam,list_act_orb) #time consuming. Comment off only when needed.
Ct_F_C = mcscf_calc.mo_coeff.transpose()@fock_matrix_mcscf@mcscf_calc.mo_coeff
print_eigen_solution(mcscf_calc.mo_energy,mcscf_calc.mo_coeff)
print(f'\nCt@F@C matrix:')
print_matrix(Ct_F_C)

if not lsave_int: sys.exit()

h1e_ao = mol.intor('int1e_kin') + mol.intor('int1e_nuc')
s_ao = mol.intor('int1e_ovlp')
g_ao = mol.intor('int2e')
E_nuc_repulsion = mf.energy_nuc()
print(f'\nNuclear repulsion. Constant term in Hamiltonian: {E_nuc_repulsion}')

print('h1e_ao:')
print_matrix(h1e_ao)
print('s_ao:')
print_matrix(s_ao)
#print(g_ao)

print('Saving integrals in AO spatial basis')
phys_filename = f'hamiltonians/{moltag}_{basis_set}_AO_spatial_{rNN}'

with open(phys_filename, 'wb') as f:
    if luse_sorted_orb:
        pickle.dump([E_nuc_repulsion,h1e_ao,s_ao,g_ao,n_elec,mocoef_mcscf_sorted,cmo_coef_in_ao_basis],f)
    else:
        pickle.dump([E_nuc_repulsion,h1e_ao,s_ao,g_ao,n_elec,mocoef_mcscf,       cmo_coef_in_ao_basis],f)


if luse_sorted_orb:
    O = mocoef_mcscf_sorted
else:
    O = mocoef_mcscf
h1e_mcscf_cmo = O.transpose()@h1e_ao@O
h1e_rhf_cmo = cmo_coef_in_ao_basis.transpose()@h1e_ao@cmo_coef_in_ao_basis
s_mcscf_cmo = O.transpose()@s_ao@O
#The psqr,pa,qb,rc,sd->abcd below is to change the g_ao in chemist notation to g_mcscf_cmo in physicist notation.
#The 0.5 multiplication corresponds to the 1/2 multiplication in the most symmetric 
#2nd quantizaiton form of 2el operator.
#g_mcscf_cmo also needs to be expanded from spatial orbitals to spin orbitals.
g_mcscf_cmo = 0.5*np.einsum('psqr,pa,qb,rc,sd->abcd',g_ao,O,O,O,O,optimize=True)
O = cmo_coef_in_ao_basis
g_rhf_cmo = 0.5*np.einsum('psqr,pa,qb,rc,sd->abcd',g_ao,O,O,O,O,optimize=True)
nmo = s_mcscf_cmo.shape[0]
#for p in range(nmo):
#    for q in range(nmo):
#        print(f'\ng_rhf_cmo of g({p,q},:,:)\n')
#        print_matrix(g_rhf_cmo[p,q,:,:],n_per_group=10)
#        norm_diff =  np.linalg.norm(g_rhf_cmo[p,q,:,:]-g_rhf_cmo[q,p,:,:])
#        if not np.isclose(norm_diff,0.0):
#            print(f'None identical g_rhf_cmo{p,q} vs {q,p}')

n_spinmo = 2*nmo
#h1e_mcscf_cmo_spin = np.zeros([n_spinmo,n_spinmo])
#h1e_rhf_cmo_spin = np.zeros([n_spinmo,n_spinmo])
#h1e_mcscf_cmo_spin[0:n_spinmo:2,0:n_spinmo:2] = h1e_mcscf_cmo
#h1e_mcscf_cmo_spin[1:n_spinmo:2,1:n_spinmo:2] = h1e_mcscf_cmo
#h1e_rhf_cmo_spin[0:n_spinmo:2,0:n_spinmo:2] = h1e_rhf_cmo
#h1e_rhf_cmo_spin[1:n_spinmo:2,1:n_spinmo:2] = h1e_rhf_cmo
#g_mcscf_cmo_spin = np.zeros([n_spinmo,n_spinmo,n_spinmo,n_spinmo])
#g_rhf_cmo_spin = np.zeros([n_spinmo,n_spinmo,n_spinmo,n_spinmo])
#g_mcscf_cmo_spin[0:n_spinmo:2,0:n_spinmo:2,0:n_spinmo:2,0:n_spinmo:2] = g_mcscf_cmo
#g_mcscf_cmo_spin[1:n_spinmo:2,1:n_spinmo:2,1:n_spinmo:2,1:n_spinmo:2] = g_mcscf_cmo
#g_mcscf_cmo_spin[0:n_spinmo:2,1:n_spinmo:2,1:n_spinmo:2,0:n_spinmo:2] = g_mcscf_cmo
#g_mcscf_cmo_spin[1:n_spinmo:2,0:n_spinmo:2,0:n_spinmo:2,1:n_spinmo:2] = g_mcscf_cmo
#g_rhf_cmo_spin[0:n_spinmo:2,0:n_spinmo:2,0:n_spinmo:2,0:n_spinmo:2] = g_rhf_cmo
#g_rhf_cmo_spin[1:n_spinmo:2,1:n_spinmo:2,1:n_spinmo:2,1:n_spinmo:2] = g_rhf_cmo
#g_rhf_cmo_spin[0:n_spinmo:2,1:n_spinmo:2,1:n_spinmo:2,0:n_spinmo:2] = g_rhf_cmo
#g_rhf_cmo_spin[1:n_spinmo:2,0:n_spinmo:2,0:n_spinmo:2,1:n_spinmo:2] = g_rhf_cmo

#phys_filename = f'hamiltonians/{moltag}_{basis_set}_{ncas}o{nelecas}e_phys'
#with open(phys_filename, 'wb') as f:
#    pickle.dump([E_nuc_repulsion,h1e_mcscf_cmo_spin,g_mcscf_cmo_spin,orbene_mcscf,n_elec,ncas, nelecas],f)

#phys_filename = f'hamiltonians/{moltag}_{basis_set}_rhf_phys'
#with open(phys_filename, 'wb') as f:
#    pickle.dump([E_nuc_repulsion,h1e_rhf_cmo_spin,g_rhf_cmo_spin,orbene_rhf,n_elec],f)

phys_filename = f'hamiltonians/{moltag}_{basis_set}_rhf_phys_spatial_{rNN}'
with open(phys_filename, 'wb') as f:
    pickle.dump([E_nuc_repulsion,h1e_rhf_cmo,g_rhf_cmo,orbene_rhf,n_elec],f)

phys_filename = f'hamiltonians/{moltag}_{basis_set}_{ncas}o{nelecas}e_phys_spatial_{rNN}'
with open(phys_filename, 'wb') as f:
    if luse_sorted_orb:
        pickle.dump([E_nuc_repulsion,h1e_mcscf_cmo,g_mcscf_cmo,orbene_mcscf_sorted,n_elec,ncas, nelecas],f)
    else:
        pickle.dump([E_nuc_repulsion,h1e_mcscf_cmo,g_mcscf_cmo,orbene_mcscf,n_elec,ncas, nelecas],f)

#Full CI
ncas, nelecas = 10, 14
mcscf_calc_3rd = mcscf.CASSCF(mf, ncas, nelecas)
mcscf_calc_3rd.fix_spin_(ss=0)
mcscf_calc_3rd.kernel(mocoef_mcscf_sorted)
mcscf_calc_3rd.verbose = 4
mcscf_calc_3rd.analyze()
