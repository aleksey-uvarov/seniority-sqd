import sys, numpy as np, pandas as pd, json, glob, os
sys.path.insert(0,'notebooks')
import but_why_lib as L
L.ALLOW_EXPENSIVE_COMPUTATION=False
pd.set_option('display.width',260,'display.max_columns',None,'display.max_rows',None)
T='experiments/but_why_2026-10-29/tables_2026-10-30/'
print('=== A. fixed-reference out-of-reach restricted to the headline admitted sectors, against the adapted states')
for name in L.SYSTEMS:
    s=L.load_system(name)
    fixed=L.fixed_reference_preparations(s)
    fam=L.run_family(s,'uniform',None).label.to_numpy()
    allfam=L.out_of_reach_determinants(s,[fixed[int(l)] for l in fam])
    for R in ((3,5) if name.startswith('Fe') else (3,)):
        rep=2
        adm=L.active_sectors_by_round(s,'fully adaptive',R,replicate=rep)
        last=adm[max(adm)]
        fx=L.out_of_reach_determinants(s,[fixed[int(l)] for l in last])
        prepared,_=L.run_round_preparations(s,'fully adaptive',R,replicate=rep)
        hist=L.run_history(s,'fully adaptive',R,replicate=rep); funded=hist[hist.funded]
        vers={id(prepared[r][u]):prepared[r][u] for r,u in zip(funded['round'],funded.uid)}
        ad=L.out_of_reach_determinants(s,vers.values())
        w=s.fci_weights
        print(f'{name} R={R} rep{rep}: family X {len(allfam)} SDs w={w[allfam].sum():.3g} | fixed-ref X inside A {len(fx)} SDs w={w[fx].sum():.3g} | adapted X {len(ad)} SDs w={w[ad].sum():.3g} | overlap {len(np.intersect1d(fx,ad))} SDs w={w[np.intersect1d(fx,ad)].sum():.3g}')
print('=== B. missing split, replicate 3 and 2')
ms=pd.read_csv(T+'missing_determinant_split.csv')
print(ms[ms.run.str.contains('fully')][['system','run','replicate','dim_S','dim_A','out_of_reach','rest','weight_out_of_reach','weight_rest','weight_outside_A','error_S','error_S_plus_out_of_reach','error_A']].assign(error_S=lambda t:1e3*t.error_S,error_S_plus_out_of_reach=lambda t:1e3*t.error_S_plus_out_of_reach,error_A=lambda t:1e3*t.error_A).to_string(float_format=lambda x:f'{x:.4g}',index=False))
print('=== C. Fe2S2 iterate-based ratios per budget (AF and HF), any spin, unconverged iterates allowed')
G='experiments/fe2s2_hci_threshold_gap_2026-10-22/'
t=pd.concat([pd.read_csv(G+'fe2s2_hci_trajectories.csv'),pd.read_csv(G+'fe2s2_hci_log_spaced_trajectories.csv')])
c=pd.read_csv(T+'hci_comparison_by_budget.csv'); c=c[(c.system=='Fe2S2 10o')&(c.arm=='fully adaptive')]
for seed in ('af','hf'):
    x=t[t.seed==seed]
    c[f'ratio_{seed}']=[d/x[x.err_mHa<=1e3*e].dim.min() for d,e in zip(c.qsense_dim,c.qsense_energy_error)]
    c[f'best_err_le_dim_{seed}']=[x[x.dim<=d].err_mHa.min() for d in c.qsense_dim]
c['err']=1e3*c.qsense_energy_error
print(c.groupby(['rounds','shots']).agg(dim_lo=('qsense_dim','min'),dim_hi=('qsense_dim','max'),err_lo=('err','min'),err_hi=('err','max'),grid_lo=('dim_over_hci_at_energy','min'),grid_hi=('dim_over_hci_at_energy','max'),af_lo=('ratio_af','min'),af_hi=('ratio_af','max'),hf_lo=('ratio_hf','min'),hf_hi=('ratio_hf','max'),af_best=('best_err_le_dim_af','min'),hf_best=('best_err_le_dim_hf','min')).to_string(float_format=lambda v:f'{v:.3f}'))
print('=== D. conditional validation count')
cn=pd.read_csv(T+'conditional_next_batch.csv',low_memory=False)
act=cn[(cn.status=='ok')&(cn.preparation=='actual')&(cn.allocation=='realized allocation')&(cn.epsilon==cn.epsilon.max())&(cn['round']>1)&cn.realized_new_weight.notna()]
z=(act.realized_new_weight-act.expected_new_weight)/act.expected_new_weight_sd
print('weight z rows',len(z),'max|z|',z.abs().max())
act2=act.assign(new=act.realized_new_above_cutoff+act.realized_new_below_cutoff, exp=act.expected_new_above_cutoff+act.expected_new_below_cutoff)
z2=(act2.new-act2.exp)/act2.expected_new_determinants_sd
print('count z rows',len(z2),'max|z|',z2.abs().max())
print('=== E. HCI S2 / removal retained reps'); 
rm=pd.read_csv(T+'energetic_removal.csv'); print(rm.run_id.unique()[:6])
