from chem_common import *
from sqdlab.baselines import hci_state
from sqdlab.layout import REPO_ROOT
pd.set_option('display.width',240,'display.max_columns',None,'display.max_rows',None)
def run(s,seed,eps):
    d=hci_state(REPO_ROOT/s.fcidump,s.study.systems[s.key],s.study.sections['benchmark']['hci'],seed,eps)
    x=s.diagnostics(s.state(d['alpha'],d['beta'],d['coefficients'],d['energy']))
    return dict(system=s.name,seed=seed,eps=eps,dim=x['dim'],err_mHa=1e3*x['energy_error'],S2=x['spin_square'],F=x['fidelity'],miss=1-x['captured_weight'])
rows=[]
for name,seed,hi,lo in [('N2 10o 1.50','hf',1.70e-3,1.54e-3),('N2 10o 2.50','hf',2.63e-3,2.45e-3),('Fe2S2 10o','af',2.46e-4,2.26e-4),('Fe2S2 10o','hf',2.66e-4,2.44e-4)]:
    s=L.load_system(name)
    rows+=[run(s,seed,e) for e in np.linspace(hi,lo,17)]
t=pd.DataFrame(rows); t.to_csv(SCR/'hci_chem_fine.csv',index=False)
for k,g in t.groupby(['system','seed'],sort=False):
    meet=g[g.err_mHa<1.6].sort_values('dim').head(1); miss=g[g.err_mHa>=1.6].sort_values('dim').tail(1)
    print(k,'smallest meeting:',meet[['eps','dim','err_mHa','S2','F','miss']].to_dict('records'),'| largest missing:',miss[['dim','err_mHa']].to_dict('records'))
G='experiments/fe2s2_hci_threshold_gap_2026-10-22/'
tr=pd.concat([pd.read_csv(G+'fe2s2_hci_trajectories.csv'),pd.read_csv(G+'fe2s2_hci_log_spaced_trajectories.csv')])
for seed in ('af','hf'):
    x=tr[(tr.seed==seed)&(tr.err_mHa<1.6)]; print('Fe2S2 path',seed,'smallest iterate <1.6:',int(x.dim.min()),round(x[x.dim==x.dim.min()].err_mHa.min(),4))
d=pd.read_csv(SCR/'chem_prune.csv')
d['ratio_note']=''
pd.set_option('display.float_format',lambda v:f'{v:.4g}')
g=d.groupby(['system','cap','arm','rounds','rank','level'],dropna=False,sort=False)
print(g.agg(reps=('retained','size'),S_lo=('dim_S','min'),S_hi=('dim_S','max'),ES_lo=('E_S_mHa','min'),ES_hi=('E_S_mHa','max'),ret_lo=('retained','min'),ret_hi=('retained','max'),rem_lo=('removed_share','min'),rem_hi=('removed_share','max'),err_hi=('error_mHa','max'),trial_lo=('trial_error_mHa','min'),trial_hi=('trial_error_mHa','max'),S2_hi=('S2','max'),F_lo=('F','min'),F_hi=('F','max'),miss_lo=('miss','min'),miss_hi=('miss','max'),cut_lo=('cutoff','min'),cut_hi=('cutoff','max')).to_string())
