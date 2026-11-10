from chem_common import *
from sqdlab.config import load_study
from sqdlab.load import load_runs
from sqdlab.baselines import hci_state
from sqdlab.layout import REPO_ROOT
pd.set_option('display.width',260,'display.max_columns',None,'display.max_rows',None)
FU=L.OUT/'followup_2026-10-30'; KEY={'N2 10o 1.50':'1.50','N2 10o 2.50':'2.50'}
def fu(name):
    st=load_study(FU/'n2_10o_no_seniority_cap.toml'); return L.System(name,st,KEY[name],load_runs(st)[0])
base={n:L.load_system(n) for n in L.SYSTEMS}
# 1. fine HCI scans around the uncapped energies, keeping each state's addresses for the "inside A" check
scan={}
def run(s,seed,eps):
    d=hci_state(REPO_ROOT/s.fcidump,s.study.systems[s.key],s.study.sections['benchmark']['hci'],seed,eps)
    st=s.state(d['alpha'],d['beta'],d['coefficients'],d['energy']); x=s.diagnostics(st)
    return dict(eps=eps,dim=x['dim'],err=1e3*x['energy_error'],S2=x['spin_square'],F=x['fidelity'],miss=1-x['captured_weight']),st.addresses
for n,(hi,lo) in {'N2 10o 1.50':(1.1e-3,1e-4),'N2 10o 2.50':(1.9e-3,1e-4)}.items():
    r=[run(base[n],'hf',e) for e in np.geomspace(hi,lo,70)]
    scan[n]=(pd.DataFrame([a for a,_ in r]).sort_values('dim').reset_index(drop=True),[b for _,b in r])
    scan[n][0].to_csv(SCR/f'hci_uncapped_scan_{KEY[n]}.csv',index=False)
def hci_at(n,e):
    t=scan[n][0]; m=t[t.err<=e]; miss=t[(t.err>e)]
    return int(m.dim.min()),int(miss.dim.max()) if len(miss) else None
def prune_to(s,state,target_err,level):
    a=state.addresses; mag=np.abs(state.coefficients)
    if level=='configuration':
        cfg=s.fci.configurations[a]; u,inv=np.unique(cfg,return_inverse=True); m=np.zeros(len(u)); np.maximum.at(m,inv,mag); mag=m[inv]
    key=np.round(np.log10(np.maximum(mag,1e-300)),7); uniq=np.unique(key)[::-1]
    ret=lambda k:a[key>=uniq[k-1]]
    n=L.shortest_prefix_meeting(len(uniq),lambda k:1e3*(L.subspace_energy(s,ret(k))-s.fci.energy)<target_err)
    keep=key>=uniq[n-1]; return int(keep.sum()),1e3*(L.subspace_energy(s,a[keep])-s.fci.energy)
rows=[];inside=[];law=[]
for n in KEY:
    s=fu(n)
    for R in (3,5):
        for rep in (1,2,3):
            st=L.qsense_final_state(s,'fully adaptive',R,replicate=rep)
            h=L.run_history(s,'fully adaptive',R,replicate=rep)
            last=h[(h['round']==h['round'].max())&h.admitted].label.to_numpy()
            A=np.flatnonzero(np.isin(s.open_shell_patterns,last))
            e=1e3*(st.energy-s.fci.energy); ea=1e3*(L.subspace_energy(s,A)-s.fci.energy)
            d,lo=hci_at(n,e)
            row=dict(system=n,R=R,rep=rep,S=len(st.addresses),A=len(A),E_S=e,E_A=ea,miss_S=1-s.fci_weights[st.addresses].sum(),miss_A=1-s.fci_weights[A].sum(),hci=d,hci_below=lo,ratio=len(st.addresses)/d)
            for tol in (0.01,0.03,0.1):
                for lev,tag in (('SD','sd'),('configuration','cfg')):
                    k,err=prune_to(s,st,e+tol,lev); dd,ll=hci_at(n,err)
                    row[f'{tag}_{tol}']=k; row[f'{tag}_{tol}_err']=err; row[f'{tag}_{tol}_hci']=dd; row[f'{tag}_{tol}_ratio']=k/dd
            rows.append(row)
            t=scan[n][0]; idx=t.index[t.dim==d][0]
            # HCI state at the run's energy against this run's A
            addrs=[x for x in scan[n][1] if len(x)==d][0]
            out=np.setdiff1d(addrs,A)
            inside.append(dict(system=n,R=R,rep=rep,hci=d,outside_A=len(out),w_outside=s.fci_weights[out].sum(),in_S=len(np.intersect1d(addrs,st.addresses)),hci_missing_from_S_weight=s.fci_weights[np.setdiff1d(addrs,st.addresses)].sum()))
    # law ladder for one replicate
    rep=2; st=L.qsense_final_state(s,'fully adaptive',3,replicate=rep); h=L.run_history(s,'fully adaptive',3,replicate=rep)
    last=h[(h['round']==h['round'].max())&h.admitted].label.to_numpy(); A=np.flatnonzero(np.isin(s.open_shell_patterns,last))
    shots=h[h.funded].groupby('label').shots_round_total.sum(); cfg=s.fci.configurations; w=s.fci_weights
    E=lambda x:1e3*(L.subspace_energy(s,x)-s.fci.energy)
    for seed in (31,32):
        rng=np.random.default_rng(seed)
        for scale in (1,.5,.3,.2,.1,.05,.03,.01,.003):
            dr=[]
            for lab,m in shots.items():
                a=s.sector_addresses[int(lab)]; p=w[a]; k=int(round(m*scale))
                if p.sum()>0 and k>0: dr.append(a[rng.multinomial(k,p/p.sum())>0])
            d=np.unique(np.concatenate(dr)); c=np.flatnonzero(np.isin(cfg,cfg[d]))
            law.append(dict(system=n,rung='run shares',seed=seed,shots=int(shots.sum()*scale),dim=len(c),err=E(c)))
        p=w[A]/w[A].sum()
        for tot in (1e5,3e5,1e6,3e6,1e7,3e7,1e8,3e8):
            d=A[rng.multinomial(int(tot),p)>0]; c=np.flatnonzero(np.isin(cfg,cfg[d])); law.append(dict(system=n,rung='shots prop W_s',seed=seed,shots=int(tot),dim=len(c),err=E(c)))
        p=w/w.sum()
        for tot in (1e5,3e5,1e6,3e6,1e7,3e7,1e8):
            all_d=np.flatnonzero(rng.multinomial(int(tot),p)>0); c=np.flatnonzero(np.isin(cfg,cfg[all_d]))
            law.append(dict(system=n,rung='all SDs, spin completed',seed=seed,shots=int(tot),dim=len(c),err=E(c)))
            law.append(dict(system=n,rung='all SDs, draws only',seed=seed,shots=int(tot),dim=len(all_d),err=E(all_d)))
R=pd.DataFrame(rows); R.to_csv(SCR/'uncapped_left.csv',index=False)
I=pd.DataFrame(inside); I.to_csv(SCR/'uncapped_hci_inside_A.csv',index=False)
W=pd.DataFrame(law); W.to_csv(SCR/'uncapped_law.csv',index=False)
print(R[['system','R','rep','S','A','E_S','E_A','miss_S','miss_A','hci','hci_below','ratio']].to_string(float_format=lambda v:f'{v:.4g}',index=False))
print(R[['system','R','rep','sd_0.01','sd_0.01_ratio','cfg_0.01','cfg_0.01_ratio','sd_0.03','sd_0.03_ratio','cfg_0.03','cfg_0.03_ratio','sd_0.1','sd_0.1_err','sd_0.1_hci','sd_0.1_ratio','cfg_0.1','cfg_0.1_err','cfg_0.1_hci','cfg_0.1_ratio']].to_string(float_format=lambda v:f'{v:.4g}',index=False))
print(I.to_string(float_format=lambda v:f'{v:.3g}',index=False))
print(W.groupby(['system','rung','shots'],sort=False).agg(dim=('dim','mean'),err=('err','mean')).to_string(float_format=lambda v:f'{v:.4g}'))
print('solves',L.NEW_SUBSPACE_SOLVES[0])
