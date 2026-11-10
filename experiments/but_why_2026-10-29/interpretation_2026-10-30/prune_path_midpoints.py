"""Points between S + 0.1 mHa and 1.6 mHa on the own-coefficient pruning path, R = 3, replicates 1-3, so the error-against-SDs figure draws solved states rather than a straight line across the gap.
N2 without the seniority cap and Fe2S2. Same pruning rule as uncapped_left.py and fe2s2_prune_path.py; only the targets are new."""
from chem_common import *
from sqdlab.config import load_study
from sqdlab.load import load_runs
FU=L.OUT/'followup_2026-10-30'; KEY={'N2 10o 1.50':'1.50','N2 10o 2.50':'2.50'}
def fu(name):
    st=load_study(FU/'n2_10o_no_seniority_cap.toml'); return L.System(name,st,KEY[name],load_runs(st)[0])
def prune_to(s,state,target_err,level):
    a=state.addresses; mag=np.abs(state.coefficients)
    if level=='configuration':
        cfg=s.fci.configurations[a]; u,inv=np.unique(cfg,return_inverse=True); m=np.zeros(len(u)); np.maximum.at(m,inv,mag); mag=m[inv]
    key=np.round(np.log10(np.maximum(mag,1e-300)),7); uniq=np.unique(key)[::-1]
    ret=lambda k:a[key>=uniq[k-1]]
    E=lambda x:1e3*(L.subspace_energy(s,x)-s.fci.energy)
    n=L.shortest_prefix_meeting(len(uniq),lambda k:E(ret(k))<target_err)
    keep=key>=uniq[n-1]; return int(keep.sum()),E(a[keep])
rows=[]
for name,s in (('N2 10o 1.50',fu('N2 10o 1.50')),('N2 10o 2.50',fu('N2 10o 2.50')),('Fe2S2 10o',L.load_system('Fe2S2 10o'))):
    for rep in (1,2,3):
        st=L.qsense_final_state(s,'fully adaptive',3,replicate=rep); e=1e3*(st.energy-s.fci.energy)
        for target in (0.3,0.5,0.8,1.2):
            if target<=e+0.1: continue
            for level in ('SD','configuration'):
                k,err=prune_to(s,st,target,level); rows.append(dict(system=name,R=3,rep=rep,level=level,target=target,dim=k,err=err))
        print(name,rep,flush=True)
R=pd.DataFrame(rows); R.to_csv(SCR/'prune_path_midpoints.csv',index=False); print(R.pivot_table(index=['system','level','target'],values=['dim','err'],aggfunc=['min','max']).to_string()); print('solves',L.NEW_SUBSPACE_SOLVES[0])
