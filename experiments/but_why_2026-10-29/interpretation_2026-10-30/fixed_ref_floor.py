from chem_common import *
# Floor that the fixed-reference states impose on a fixed-sector or uniform arm once the seniority cap is gone: every SD of the space except the configurations no fixed-reference state can reach.
for name in ('N2 10o 1.50','N2 10o 2.50'):
    s=L.load_system(name); prep=L.fixed_reference_preparations(s)
    X=L.out_of_reach_determinants(s,prep.values()); keep=np.setdiff1d(np.arange(s.fci.hamiltonian.size),X)
    print(name,'states',len(prep),'out of reach SDs',len(X),'FCI weight',f'{s.fci_weights[X].sum():.3e}','space',len(keep),'floor mHa',round(1e3*(L.subspace_energy(s,keep)-s.fci.energy),4),flush=True)
print('solves',L.NEW_SUBSPACE_SOLVES[0])
