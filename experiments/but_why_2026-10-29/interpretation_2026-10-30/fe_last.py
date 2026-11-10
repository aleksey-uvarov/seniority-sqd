from chem_common import *
s=L.load_system('Fe2S2 10o'); h=pd.read_csv(L.TABLES/'hci_states.csv'); row=h[(h.system==s.name)&(h.dim==15023)].iloc[0]; H=L.hci_final_state(s,float(row.eps),'af').addresses
def prune(st,target):
    a=st.addresses; mag=np.abs(st.coefficients); key=np.round(np.log10(np.maximum(mag,1e-300)),7); uniq=np.unique(key)[::-1]; ret=lambda k:a[key>=uniq[k-1]]
    k=L.shortest_prefix_meeting(len(uniq),lambda q:1e3*(L.subspace_energy(s,ret(q))-s.fci.energy)<target); return len(ret(k))
for R in (3,5):
    for rep in (1,2,3):
        st=L.qsense_final_state(s,'fully adaptive',R,replicate=rep); e=1e3*(st.energy-s.fci.energy); U=np.union1d(st.addresses,H)
        print('R',R,'rep',rep,'S',len(st.addresses),round(e,4),'pruned +0.01:',prune(st,e+.01),'union dim',len(U),'E_union',round(1e3*(L.subspace_energy(s,U)-s.fci.energy),4),flush=True)
print('solves',L.NEW_SUBSPACE_SOLVES[0])
