from chem_common import *
rows=[];law=[]
for name in L.SYSTEMS:
    s=L.load_system(name); rep=2
    for R in ((3,5) if name.startswith('Fe') else (3,)):
        st=L.qsense_final_state(s,'fully adaptive',R,replicate=rep)
        hist=L.run_history(s,'fully adaptive',R,replicate=rep)
        last=hist[(hist['round']==hist['round'].max())&hist.admitted].label.to_numpy()
        A=np.flatnonzero(np.isin(s.open_shell_patterns,last)); out=np.flatnonzero(~np.isin(s.open_shell_patterns,last))
        E=lambda x:1e3*(L.subspace_energy(s,x)-s.fci.energy)
        e_S=E(st.addresses); e_A=E(A); e_Sout=E(np.union1d(st.addresses,out))
        rows.append(dict(system=name,R=R,dim_S=len(st.addresses),E_S=e_S,E_A=e_A,E_S_plus_outside_A=e_Sout,dim_S_plus_outside=len(st.addresses)+len(out),
             prob_given_sectors_last=e_S-e_A,cov_given_S_filled_last=e_A,cov_first=e_S-e_Sout,prob_last=e_Sout))
        print(rows[-1],flush=True)
        # same sectors, same per-sector shot shares, law proportional to FCI weight inside each sector (a diagnostic, not a proposal), spin completed
        shots=hist[hist.funded].groupby('label').shots_round_total.sum()
        W=s.sector_weights; cfg=s.fci.configurations
        for seed in (11,12):
            rng=np.random.default_rng(seed)
            for scale in (1,.3,.1,.03,.01,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5):
                drawn=[]
                for lab,n in shots.items():
                    a=s.sector_addresses[int(lab)]; p=s.fci_weights[a]; tot=p.sum()
                    if tot<=0: continue
                    k=int(round(n*scale))
                    if k==0: continue
                    c=rng.multinomial(k,p/tot); drawn.append(a[c>0])
                d=np.unique(np.concatenate(drawn))
                closed=np.flatnonzero(np.isin(cfg,cfg[d]))
                law.append(dict(system=name,R=R,seed=seed,scale=scale,total_shots=int(shots.sum()*scale),draws=len(d),dim=len(closed),err_mHa=E(closed),miss=1-s.fci_weights[closed].sum()))
        pd.DataFrame(law).to_csv(SCR/'ideal_law.csv',index=False)
pd.DataFrame(rows).to_csv(SCR/'order_check.csv',index=False)
print(pd.DataFrame(law).to_string(float_format=lambda v:f'{v:.4g}'))
print('solves',L.NEW_SUBSPACE_SOLVES[0])
