from chem_common import *
from sqdlab.config import load_study
from sqdlab.load import load_runs
from sqdlab.baselines import hci_state
from sqdlab.layout import REPO_ROOT
pd.set_option('display.width',250,'display.max_columns',None,'display.max_rows',None)
FU=L.OUT/'followup_2026-10-30'; KEY={'N2 10o 1.50':'1.50','N2 10o 2.50':'2.50'}
def fu(name):
    st=load_study(FU/'n2_10o_no_seniority_cap.toml'); return L.System(name,st,KEY[name],load_runs(st)[0])
base={n:L.load_system(n) for n in L.SYSTEMS}
def hci_addresses(s,eps):
    d=hci_state(REPO_ROOT/s.fcidump,s.study.systems[s.key],s.study.sections['benchmark']['hci'],'hf',eps)
    return s.state(d['alpha'],d['beta'],d['coefficients'],d['energy']).addresses
split=[];gap=[]
for n in KEY:
    s=fu(n); scan=pd.read_csv(SCR/f'hci_uncapped_scan_{KEY[n]}.csv')
    for R in (3,5):
        for rep in (1,2,3):
            x=L.missing_determinant_split_row(s,'fully adaptive',R,replicate=rep); split.append(dict(system=n,R=R,rep=rep,**x))
            st=L.qsense_final_state(s,'fully adaptive',R,replicate=rep)
            e=1e3*(st.energy-s.fci.energy); m=scan[scan.err<=e].sort_values('dim').iloc[0]
            H=hci_addresses(base[n],float(m.eps))
            miss=np.setdiff1d(H,st.addresses); U=np.union1d(st.addresses,H)
            E=lambda a:1e3*(L.subspace_energy(s,a)-s.fci.energy)
            # expected shots of each missing SD's whole configuration, over every funded preparation version
            prepared,_=L.run_round_preparations(s,'fully adaptive',R,replicate=rep)
            h=L.run_history(s,'fully adaptive',R,replicate=rep); fund=h[h.funded]
            cfg=s.fci.configurations; exp_cfg=np.zeros(int(cfg.max())+1) if cfg.min()>=0 and cfg.max()<10**7 else None
            if exp_cfg is None:
                u,inv=np.unique(cfg,return_inverse=True); exp_cfg=np.zeros(len(u)); lab=inv
            else: lab=cfg
            for r,uid,ns in zip(fund['round'],fund.uid,fund.shots_round_total):
                p=prepared[r][uid]; np.add.at(exp_cfg,lab[p.addresses],ns*p.probabilities)
            es=exp_cfg[lab[miss]]
            gap.append(dict(system=n,R=R,rep=rep,E_S=e,hci_dim=len(H),hci_E=float(m.err),hci_in_S=len(H)-len(miss),hci_not_in_S=len(miss),w_not_in_S=s.fci_weights[miss].sum(),miss_S=1-s.fci_weights[st.addresses].sum(),dim_union=len(U),E_union=E(U),
                 shots_med=np.median(es),shots_lt1=(es<1).mean(),shots_lt10=(es<10).mean(),shots_p90=np.quantile(es,.9)))
            print(gap[-1],flush=True)
D=pd.DataFrame(split); G=pd.DataFrame(gap); D.to_csv(SCR/'uncapped_split.csv',index=False); G.to_csv(SCR/'uncapped_hci_gap.csv',index=False)
print(D.assign(E_S=1e3*D.error_S,E_SX=1e3*D.error_S_plus_out_of_reach,E_A=1e3*D.error_A)[['system','R','rep','dim_S','dim_A','out_of_reach','never_funded','rest','weight_outside_A','weight_out_of_reach','weight_rest','E_S','E_SX','E_A']].to_string(float_format=lambda v:f'{v:.4g}',index=False))
print(G.to_string(float_format=lambda v:f'{v:.4g}',index=False))
# Fe2S2, own-coefficient pruning at E(S) + 0.1 mHa, for the same question
s=base['Fe2S2 10o']
def prune_to(s,state,target,level):
    a=state.addresses; mag=np.abs(state.coefficients)
    if level=='configuration':
        c=s.fci.configurations[a]; u,inv=np.unique(c,return_inverse=True); m=np.zeros(len(u)); np.maximum.at(m,inv,mag); mag=m[inv]
    key=np.round(np.log10(np.maximum(mag,1e-300)),7); uniq=np.unique(key)[::-1]; ret=lambda k:a[key>=uniq[k-1]]
    k=L.shortest_prefix_meeting(len(uniq),lambda q:1e3*(L.subspace_energy(s,ret(q))-s.fci.energy)<target)
    return len(ret(k)),1e3*(L.subspace_energy(s,ret(k))-s.fci.energy)
for R in (3,5):
    for rep in (1,2,3):
        st=L.qsense_final_state(s,'fully adaptive',R,replicate=rep); e=1e3*(st.energy-s.fci.energy)
        print('Fe2S2',R,rep,len(st.addresses),round(e,4),'SD',prune_to(s,st,e+.1,'SD'),'cfg',prune_to(s,st,e+.1,'configuration'))
print('solves',L.NEW_SUBSPACE_SOLVES[0])
