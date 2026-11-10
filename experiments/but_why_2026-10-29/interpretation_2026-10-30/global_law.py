from chem_common import *
pd.set_option('display.width',220,'display.max_columns',None,'display.max_rows',None)
rows=[]
for name in L.SYSTEMS:
    s=L.load_system(name); w=s.fci_weights; cfg=s.fci.configurations
    hist=L.run_history(s,'fully adaptive',3,replicate=2)
    last=hist[(hist['round']==hist['round'].max())&hist.admitted].label.to_numpy()
    domains={'all SDs':np.arange(len(w)),'admitted sectors A':np.flatnonzero(np.isin(s.open_shell_patterns,last))}
    E=lambda x:1e3*(L.subspace_energy(s,x)-s.fci.energy)
    for dom,a in domains.items():
        p=w[a]/w[a].sum()
        for seed in (21,22):
            rng=np.random.default_rng(seed)
            for shots in (1e3,3e3,1e4,3e4,1e5,3e5,1e6,3e6,1e7,3e7,1e8):
                c=rng.multinomial(int(shots),p); d=a[c>0]
                closed=np.flatnonzero(np.isin(cfg,cfg[d]))
                rows.append(dict(system=name,domain=dom,seed=seed,shots=shots,draws=len(d),err_draws=E(d),dim=len(closed),err=E(closed)))
    # deterministic: whole configurations by largest |c_FCI|, every SD of the space
    print(name,'done',flush=True)
t=pd.DataFrame(rows); t.to_csv(SCR/'global_law.csv',index=False)
print(t.groupby(['system','domain','shots'],sort=False).agg(draws=('draws','mean'),err_draws=('err_draws','mean'),dim=('dim','mean'),err=('err','mean')).to_string(float_format=lambda v:f'{v:.4g}'))
print('solves',L.NEW_SUBSPACE_SOLVES[0])
