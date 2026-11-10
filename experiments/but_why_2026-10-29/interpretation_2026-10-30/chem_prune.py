from chem_common import *
import time
from sqdlab.config import load_study
from sqdlab.load import load_runs
from sqdlab import subspace_states as kernel
FU=L.OUT/'followup_2026-10-30'
def groups_desc(mag):
    key=np.round(np.log10(np.maximum(mag,1e-300)),7)
    return np.unique(key)[::-1], key
def prune(s,state,rank,level):
    """Largest cutoff on `rank` whose retained set stays below chemical accuracy. rank: FCI |c| or own |c|; level SD: per determinant, configuration: whole spatial configurations by their largest |c|."""
    a=state.addresses
    if rank=='FCI': mag=np.abs(s.fci_coefficients)[a]
    else: mag=np.abs(state.coefficients)
    if level=='configuration':
        cfg=s.fci.configurations[a]; u,inv=np.unique(cfg,return_inverse=True)
        m=np.zeros(len(u)); np.maximum.at(m,inv,mag); mag=m[inv]
    uniq,key=groups_desc(mag)
    retained=lambda n:a[key>=uniq[n-1]]
    err=lambda n:L.subspace_energy(s,retained(n))-s.fci.energy
    n=L.shortest_prefix_meeting(len(uniq),lambda m:err(m)<CHEM)
    if n is None: return None
    keep=key>=uniq[n-1]; removed=~keep
    ham=s.fci.hamiltonian
    q=np.zeros(ham.size,dtype=state.coefficients.dtype); q[a[removed]]=state.coefficients[removed]
    pen=L.removal_penalty(ham.apply(q)[a[removed]],state.coefficients[removed],state.energy,ham.ecore)
    st,_=L.subspace_ground_state(s,a[keep])
    d=s.diagnostics(st)
    return dict(cutoff=10**uniq[n-1],retained=int(keep.sum()),removed=int(removed.sum()),removed_share=removed.mean(),error_mHa=1e3*d['energy_error'],trial_error_mHa=1e3*(state.energy-s.fci.energy+pen['trial_penalty']),S2=d['spin_square'],F=d['fidelity'],miss=1-d['captured_weight'])
systems={n:L.load_system(n) for n in L.SYSTEMS}
def fu(name,toml):
    study=load_study(FU/toml); return L.System(name,study,{'N2 10o 1.50':'1.50','N2 10o 2.50':'2.50'}[name],load_runs(study)[0])
uncapped={n:fu(n,'n2_10o_no_seniority_cap.toml') for n in ('N2 10o 1.50','N2 10o 2.50')}
capped5={n:fu(n,'n2_10o_capped_with_export.toml') for n in ('N2 10o 1.50','N2 10o 2.50')}
jobs=[]
for n,s in systems.items():
    for r in (1,2,3): jobs.append((s,n,'capped' if n.startswith('N2') else 'all sectors','fully adaptive',3,r))
for n,s in capped5.items():
    for r in (1,2,3): jobs.append((s,n,'capped','fully adaptive',5,r))
for r in (1,2,3): jobs.append((systems['Fe2S2 10o'],'Fe2S2 10o','all sectors','fully adaptive',5,r))
for n,s in uncapped.items():
    for r in (1,2,3): jobs.append((s,n,'uncapped','fully adaptive',3,r))
for n,s in systems.items(): jobs.append((s,n,'capped' if n.startswith('N2') else 'all sectors','uniform',None,1))
rows=[]; out=SCR/'chem_prune.csv'
for s,name,cap,arm,R,rep in jobs:
    state=L.qsense_final_state(s,arm,R,replicate=rep)
    base=dict(system=name,cap=cap,arm=arm,rounds=R,replicate=rep,dim_S=len(state.addresses),E_S_mHa=1e3*(state.energy-s.fci.energy),miss_S=1-float(s.fci_weights[state.addresses].sum()))
    for rank in ('FCI','own'):
        for level in ('SD','configuration'):
            t=time.time(); x=prune(s,state,rank,level)
            rows.append(dict(base,rank=rank,level=level,**(x or {}),secs=time.time()-t))
            pd.DataFrame(rows).to_csv(out,index=False)
            print(name,cap,arm,R,rep,rank,level,x and (x['retained'],round(x['error_mHa'],4),round(x['S2'],4)),round(time.time()-t,1),flush=True)
print('solves',L.NEW_SUBSPACE_SOLVES[0])
