"""Fe2S2 R = 3: S pruned by its own coefficients at the tolerances of uncapped_left.py, and S with HCI's 15,023-SD state added. For the error-against-SDs figure."""
from chem_common import *
s=L.load_system('Fe2S2 10o'); h=pd.read_csv(L.TABLES/'hci_states.csv'); row=h[(h.system==s.name)&(h.dim==15023)].iloc[0]; H=L.hci_final_state(s,float(row.eps),'af').addresses
E=lambda x:1e3*(L.subspace_energy(s,x)-s.fci.energy)
def prune_to(state,target_err,level):
    a=state.addresses; mag=np.abs(state.coefficients)
    if level=='configuration':
        cfg=s.fci.configurations[a]; u,inv=np.unique(cfg,return_inverse=True); m=np.zeros(len(u)); np.maximum.at(m,inv,mag); mag=m[inv]
    key=np.round(np.log10(np.maximum(mag,1e-300)),7); uniq=np.unique(key)[::-1]
    ret=lambda k:a[key>=uniq[k-1]]
    n=L.shortest_prefix_meeting(len(uniq),lambda k:E(ret(k))<target_err)
    keep=key>=uniq[n-1]; return int(keep.sum()),E(a[keep])
rows=[]
for rep in (1,2,3):
    st=L.qsense_final_state(s,'fully adaptive',3,replicate=rep); e=1e3*(st.energy-s.fci.energy); U=np.union1d(st.addresses,H)
    rows.append(dict(system=s.name,R=3,rep=rep,dim_S=len(st.addresses),E_S=e,kind='S plus the HCI state',tol=np.nan,dim=len(U),err=E(U)))
    for tol in (0.01,0.03,0.1):
        for level in ('SD','configuration'):
            k,err=prune_to(st,e+tol,level); rows.append(dict(system=s.name,R=3,rep=rep,dim_S=len(st.addresses),E_S=e,kind=f'pruned per {level}',tol=tol,dim=k,err=err))
    print(rep,flush=True)
R=pd.DataFrame(rows); R.to_csv(SCR/'fe2s2_prune_path.csv',index=False); print(R.to_string()); print('solves',L.NEW_SUBSPACE_SOLVES[0])
