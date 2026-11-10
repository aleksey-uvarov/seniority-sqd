"""Every HCI grid state closed under spin (all SDs of each spatial configuration it touches), as QSENSE's S already is; lowest root on that space. Then the equal-energy size ratio again. Projected-space solves only."""
import sys, numpy as np, pandas as pd
sys.path.insert(0,'experiments/but_why_2026-10-29/followup_2026-10-30')
import followup_tables as f
b=f.b
pd.set_option('display.width',230,'display.max_columns',30,'display.max_rows',80,'display.float_format',lambda x:f'{x:.4g}')
grid=pd.read_csv(b.TABLES/'hci_states.csv')
rows=[]
for name in f.SYSTEM_NAMES:
    s=f.systems[name]; w=s.fci_weights
    _,cid,counts=np.unique(s.fci.configurations,return_inverse=True,return_counts=True)
    for _,x in grid[grid.system==name].sort_values('dim').iterrows():
        H=b.hci_final_state(s,float(x.eps),x.seed).addresses
        u=np.unique(cid[H]); present=np.bincount(cid[H],minlength=len(counts))[u]
        C=np.flatnonzero(np.isin(cid,u))
        st,res=b.subspace_ground_state(s,C)
        rows.append(dict(system=name,seed=x.seed,eps=float(x.eps),hci_sds=len(H),hci_error_mha=1e3*x.energy_error,hci_s2=x.spin_square,configurations=len(u),complete_configurations=int((present==counts[u]).sum()),completed_sds=len(C),completed_error_mha=1e3*(st.energy-s.fci.energy),completed_s2=s.spin_square(st),completed_fci_weight_outside=1-w[C].sum(),residual=res))
t=pd.DataFrame(rows); t.to_csv(f.TABLES/'hci_spin_completed.csv',index=False)
print(t.drop(columns=['seed','eps','residual']).to_string(index=False))
runs=pd.read_csv(f.TABLES/'no_cap_vs_capped_runs.csv')
cmp=pd.read_csv(b.TABLES/'hci_comparison_by_budget.csv')
out=[]
def compare(name,label,sds,err):
    g=t[t.system==name].sort_values('completed_sds')
    m=g[g.completed_error_mha<=err]
    lo=g[g.completed_error_mha>err]
    plain=grid[(grid.system==name)&(1e3*grid.energy_error<=err)].sort_values('dim')
    out.append(dict(system=name,run=label,s_sds=sds,error_mha=err,hci_sds=int(plain.dim.iloc[0]),ratio_plain=sds/plain.dim.iloc[0],completed_hci_sds=int(m.completed_sds.iloc[0]) if len(m) else np.nan,completed_error=m.completed_error_mha.iloc[0] if len(m) else np.nan,largest_completed_missing=int(lo.completed_sds.max()) if len(lo) else np.nan,ratio_completed=sds/m.completed_sds.iloc[0] if len(m) else np.nan))
for n in f.SYSTEM_NAMES:
    for R in (3,5):
        q=cmp[(cmp.system==n)&(cmp.arm=='fully adaptive')&(cmp.rounds==R)&(cmp.shots==10**7)]
        rep=2 if (q.replicate==2).any() else 1
        r=q[q.replicate==rep].iloc[0]
        compare(n,f'capped/as run R={R} rep {rep}',int(r.qsense_dim),1e3*r.qsense_energy_error)
    for R in (3,5):
        if n in f.N2_NAMES:
            r=runs[(runs.system==n)&(runs.seniority_set=='0-2-4-6-8-10')&(runs.rounds==R)&(runs.replicate==2)].iloc[0]
            compare(n,f'no cap R={R} rep 2',int(r.s_sds),r.error_mha)
print(pd.DataFrame(out).to_string(index=False))
