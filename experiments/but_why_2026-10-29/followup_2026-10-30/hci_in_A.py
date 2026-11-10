"""Is the HCI determinant set inside A (all SDs of the run's final admitted sectors)? Replicate 2; HCI = the grid state matched to that run's energy. Replicates 1-3 summarized too."""
import sys, numpy as np, pandas as pd
sys.path.insert(0,'experiments/but_why_2026-10-29/followup_2026-10-30')
import followup_tables as f
b=f.b
pd.set_option('display.width',240,'display.max_columns',30,'display.float_format',lambda x:f'{x:.4g}')
grid=pd.read_csv(b.TABLES/'hci_states.csv')
runs=pd.read_csv(f.TABLES/'no_cap_vs_capped_runs.csv')
capped={n:f.followup_system(n,'n2_10o_capped_with_export.toml') for n in f.N2_NAMES}
nocap={n:f.followup_system(n,'n2_10o_no_seniority_cap.toml') for n in f.N2_NAMES}
rows=[]
def row(name,system,label,rounds,rep,hci_sds):
    labels=f.final_admitted(system,rounds,rep)
    w,pat=system.fci_weights,system.open_shell_patterns
    A=np.flatnonzero(np.isin(pat,labels))
    x=grid[(grid.system==name)&(grid.dim==hci_sds)].iloc[0]
    H=b.hci_final_state(f.systems[name],float(x.eps),x.seed).addresses
    inside=np.intersect1d(H,A); outside=np.setdiff1d(H,A)
    sen=np.array([bin(int(k)).count('1') for k in pat])
    rows.append(dict(system=name,run=label,R=rounds,rep=rep,A_sectors=len(labels),A_sds=len(A),hci_sds=len(H),hci_error_mha=1e3*x.energy_error,inside_A=len(inside),outside_A=len(outside),pct_outside=100*len(outside)/len(H),
        weight_hci=w[H].sum(),weight_hci_outside_A=w[outside].sum(),sectors_outside=len(np.unique(pat[outside])),sen_ge8_outside=int((sen[outside]>=8).sum()),
        A_superset_of_hci=len(outside)==0,error_hci_inside_A_mha=f.error_mha(f.systems[name],inside) ))
for rep in (1,2,3):
    for n in f.SYSTEM_NAMES:
        m=f.systems[n] if n not in f.N2_NAMES else capped[n]
        for R in (3,5):
            hs=int(runs[(runs.system==n)&(runs.seniority_set=='0-2-4-6')&(runs.rounds==R)&(runs.replicate==rep)].hci_sds_at_equal_or_lower_error.iloc[0]) if n in f.N2_NAMES else 15023
            row(n,m,'capped' if n in f.N2_NAMES else 'no cap (Fe2S2)',R,rep,hs)
    for n in f.N2_NAMES:
        for R in (3,5):
            hs=int(runs[(runs.system==n)&(runs.seniority_set=='0-2-4-6-8-10')&(runs.rounds==R)&(runs.replicate==rep)].hci_sds_at_equal_or_lower_error.iloc[0])
            row(n,nocap[n],'no cap',R,rep,hs)
t=pd.DataFrame(rows)
print(t[t.rep==2].drop(columns=['rep']).to_string(index=False))
print('any replicate with HCI inside A:',t.A_superset_of_hci.any(),'of',len(t))
print(t.groupby(['system','run','R'])[['outside_A','pct_outside','weight_hci_outside_A']].agg(['min','max']).to_string())
