"""Fe2S2: QSENSE S (fully adaptive, replicate 2) against the HCI grid state at 15,023 SDs. Read-only plus projected-space solves."""
import sys, numpy as np, pandas as pd
sys.path.insert(0,'experiments/but_why_2026-10-29/followup_2026-10-30')
import followup_tables as f
b=f.b
pd.set_option('display.width',240,'display.max_columns',30,'display.float_format',lambda x:f'{x:.4g}')
s=f.systems['Fe2S2 10o']
w,c,pat,conf=s.fci_weights,np.abs(s.fci_coefficients),s.open_shell_patterns,s.fci.configurations
sen=np.array([bin(int(k)).count('1') for k in pat])
grid=pd.read_csv(b.TABLES/'hci_states.csv'); x=grid[(grid.system=='Fe2S2 10o')&(grid.dim==15023)].iloc[0]
H=b.hci_final_state(s,float(x.eps),x.seed).addresses
print('HCI seed',x.seed,'eps',x.eps,'error mHa',1e3*x.energy_error,'S2',x.spin_square)
def part(name,idx):
    return dict(part=name,sds=len(idx),fci_weight=w[idx].sum(),above_1e3=int((c[idx]>1e-3).sum()),b_1e3_1e4=int(((c[idx]<=1e-3)&(c[idx]>1e-4)).sum()),below_1e4=int((c[idx]<=1e-4).sum()),largest_c=c[idx].max() if len(idx) else 0)
for R in (3,5):
    S=b.run_spaces(s,f.ARM,R,f.SHOTS,2).solve
    both,only_S,only_H,union=np.intersect1d(S,H),np.setdiff1d(S,H),np.setdiff1d(H,S),np.union1d(S,H)
    print(f'\n=== R={R}: |S| {len(S)}, |H| {len(H)}, common {len(both)}, union {len(union)}, common/union {len(both)/len(union):.3f}, common/|S| {len(both)/len(S):.3f}, common/|H| {len(both)/len(H):.3f}')
    print(pd.DataFrame([part('S',S),part('HCI',H),part('common',both),part('only S',only_S),part('only HCI',only_H)]).to_string(index=False))
    print('errors mHa: S',f.error_mha(s,S),'HCI',f.error_mha(s,H),'common',f.error_mha(s,both),'union',f.error_mha(s,union))
    prep,_=b.run_round_preparations(s,f.ARM,R,f.SHOTS,2)
    h=b.run_history(s,f.ARM,R,f.SHOTS,2); fu=h[h.funded]
    versions={id(prep[int(r)][u]):prep[int(r)][u] for r,u in zip(fu['round'],fu.uid)}
    X=b.out_of_reach_determinants(s,versions.values())
    A=np.flatnonzero(np.isin(pat,f.final_admitted(s,R,2)))
    oH_X=np.intersect1d(only_H,X); oH_A=np.setdiff1d(np.intersect1d(only_H,A),X); oH_out=np.setdiff1d(only_H,A)
    print(pd.DataFrame([part('only HCI: out of reach',oH_X),part('only HCI: in A, reachable, not drawn',oH_A),part('only HCI: outside A',oH_out),part('out of reach (all)',X)]).to_string(index=False))
    print(' energy of S + only-HCI out of reach:',f.error_mha(s,np.union1d(S,oH_X)),' S + only-HCI inside A:',f.error_mha(s,np.union1d(S,np.union1d(oH_X,oH_A))))
    rows=[]
    for k in np.unique(sen):
        rows.append(dict(seniority=int(k),sector_sds=int((sen==k).sum()),fci_weight=w[sen==k].sum(),S=int((sen[S]==k).sum()),HCI=int((sen[H]==k).sum()),common=int((sen[both]==k).sum()),only_S=int((sen[only_S]==k).sum()),only_HCI=int((sen[only_H]==k).sum()),w_only_S=w[only_S][sen[only_S]==k].sum(),w_only_HCI=w[only_H][sen[only_H]==k].sum()))
    print(pd.DataFrame(rows).to_string(index=False))
# spin completeness: whole spatial configurations
_,cid,counts=np.unique(conf,return_inverse=True,return_counts=True)
def cfg(idx):
    u=np.unique(cid[idx]); present=np.bincount(cid[idx],minlength=len(counts))[u]
    return dict(sds=len(idx),configurations=len(u),complete=int((present==counts[u]).sum()),sds_needed_to_complete=int(counts[u].sum()),mean_fraction=float((present/counts[u]).mean()))
S3=b.run_spaces(s,f.ARM,3,f.SHOTS,2).solve
print('\nS R=3',cfg(S3)); print('HCI',cfg(H))
Hc=np.flatnonzero(np.isin(cid,np.unique(cid[H])))
print('HCI spin-completed: SDs',len(Hc),'error mHa',f.error_mha(s,Hc),'FCI weight outside',1-w[Hc].sum())
u=np.unique(cid[H]); present=np.bincount(cid[H],minlength=len(counts))[u]
for k in (10,8,6,4,2,0):
    m=np.array([sen[np.flatnonzero(cid==i)[0]]==k for i in u])
    if m.any(): print(' HCI seniority',k,'configurations',int(m.sum()),'SDs per configuration',int(counts[u][m][0]),'held: median',float(np.median(present[m])),'mean',round(float(present[m].mean()),1),'complete',int((present[m]==counts[u][m]).sum()))
