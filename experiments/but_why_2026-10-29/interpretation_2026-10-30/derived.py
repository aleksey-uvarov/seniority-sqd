import pandas as pd, numpy as np, glob, os
pd.set_option('display.width',280,'display.max_columns',None,'display.max_rows',None,'display.max_colwidth',70)
T='experiments/but_why_2026-10-29/tables_2026-10-30/'
F='experiments/but_why_2026-10-29/followup_2026-10-30/tables/'
h=pd.read_csv(T+'hci_states.csv'); r=pd.read_csv(T+'runs.csv')
print('=== 1. budget table with energies, fully adaptive')
c=pd.read_csv(T+'hci_comparison_by_budget.csv')
fa=c[c.arm=='fully adaptive'].assign(err=lambda t:1e3*t.qsense_energy_error, hci_err=lambda t:1e3*t.hci_energy_error_at_energy)
print(fa[['system','rounds','shots','replicate','qsense_dim','err','hci_dim_at_energy','hci_err','hci_dim_below_missing_energy','dim_over_hci_at_energy','hci_grid_gap_at_energy','hci_spin_square_at_energy']].sort_values(['system','rounds','shots','replicate']).to_string(float_format=lambda x:f'{x:.3f}',index=False))
print('=== 2. coverage + energy at matched dimension, S (R3/R5) vs bracketing HCI grid states, per replicate')
for _,x in r[(r.arm=='fully adaptive')].iterrows():
    g=h[h.system==x.system].sort_values('dim')
    lo=g[g.dim<=x.state_dim].tail(1); hi=g[g.dim>x.state_dim].head(1)
    def d(q): 
        return 'none' if q.empty else f"{int(q.dim.iloc[0])}: miss {1-q.captured_weight.iloc[0]:.3g}, {1e3*q.energy_error.iloc[0]:.4g} mHa, S2 {q.spin_square.iloc[0]:.3g}"
    print(x.system,'R',x.rounds,'rep',x.replicate,'| S',int(x.state_dim),f'miss {1-x.state_captured_weight:.3g}, {1e3*x.state_energy_error:.4g} mHa','| HCI below',d(lo),'| HCI above',d(hi))
print('=== 3. N2 HCI iterates in the bracket, from sqdlab curves')
E={}
for s in ['N2 10o 1.50','N2 10o 2.50']:
    E[s]=(h[h.system==s].energy-h[h.system==s].energy_error).iloc[0]
cur=[]
for p in glob.glob('results/n2/end_to_end/cache/hci/*.csv'):
    d=pd.read_csv(p); 
    d['file']=os.path.basename(p)[:12]
    cur.append(d)
cur=pd.concat(cur)
print('curve files',cur.file.nunique(),'eps per file',cur.groupby('file').eps.nunique().to_dict())
for s,e in E.items():
    # identify the curves of this geometry: the final energies must be within a few mHa of E_fci
    fs=[f for f,g in cur.groupby('file') if abs(g.energy.min()-e)<0.02]
    x=cur[cur.file.isin(fs)].assign(err=lambda t:1e3*(t.energy-e)).sort_values('num_sds')
    print(s,'files',fs,'eps',sorted(x.eps.unique()))
    for lab,dim,err in [('R3 S',None,None)]:
        pass
    for rr in r[(r.system==s)&(r.arm=='fully adaptive')].itertuples():
        err=1e3*rr.state_energy_error; dim=rr.state_dim
        at=x[x.err<=err]
        print('  R',rr.rounds,'rep',rr.replicate,'S',int(dim),round(err,4),'smallest HCI iterate at <=err:',int(at.num_sds.min()),' ratio',round(dim/at.num_sds.min(),2),' | best HCI iterate at <=dim', round(x[x.num_sds<=dim].err.min(),4))
print('=== 4. removal vs HCI: retained set of the FCI-ranked pruning vs grid')
m=pd.read_csv(T+'energetic_removal.csv')
print(m.columns.tolist())
for _,x in m[m.run.str.contains('fully')].iterrows():
    g=h[h.system==x.system].sort_values('dim')
    e=1e3*(x.energy_error+x.reoptimized_increase)
    meet=g[1e3*g.energy_error<=e]
    below=g[(1e3*g.energy_error>e)]
    print(x.system,'eps',x.epsilon,'retained',int(x.retained),f'removed {x.removed/x.dim:.1%}',f'E {e:.4f} trial {1e3*x.trial_penalty:.4f} reopt {1e3*x.reoptimized_increase:.4f}', 'HCI smallest meeting',int(meet.dim.min()) if len(meet) else None, f'ratio {x.retained/meet.dim.min():.2f}' if len(meet) else '', 'largest missing', int(below.dim.max()) if len(below) else None)
print('=== 5. spin completion share in S_solve (replicate 2) and no-cap composition')
n=pd.read_csv(F+'no_cap_vs_capped_runs.csv')
print(n.groupby(['system','seniority_set','rounds']).agg(n=('s_sds','size'),s_lo=('s_sds','min'),s_hi=('s_sds','max'),e_lo=('error_mha','min'),e_hi=('error_mha','max'),missS_lo=('fci_weight_outside_S','min'),missS_hi=('fci_weight_outside_S','max'),missA_lo=('fci_weight_outside_A','min'),missA_hi=('fci_weight_outside_A','max'),eA_lo=('error_A_mha','min'),eA_hi=('error_A_mha','max'),a_lo=('a_sds','min'),a_hi=('a_sds','max'),bpa_lo=('below_cutoff_sds_per_above','min'),bpa_hi=('below_cutoff_sds_per_above','max'),rat_lo=('s_over_hci_sds','min'),rat_hi=('s_over_hci_sds','max')).to_string(float_format=lambda x:f'{x:.3g}'))
