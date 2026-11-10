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
runs={'N2 10o 1.50':fu('N2 10o 1.50'),'N2 10o 2.50':fu('N2 10o 2.50'),'Fe2S2 10o':base['Fe2S2 10o']}
hstates=pd.read_csv(L.TABLES/'hci_states.csv')
def hci_for(name,err):
    if name.startswith('Fe'):
        row=hstates[(hstates.system==name)&(hstates.dim==15023)].iloc[0]
        return L.hci_final_state(base[name],float(row.eps),'af').addresses
    scan=pd.read_csv(SCR/f'hci_uncapped_scan_{KEY[name]}.csv'); m=scan[scan.err<=err].sort_values('dim').iloc[0]
    s=base[name]; d=hci_state(REPO_ROOT/s.fcidump,s.study.systems[s.key],s.study.sections['benchmark']['hci'],'hf',float(m.eps))
    return s.state(d['alpha'],d['beta'],d['coefficients'],d['energy']).addresses
ORACLE={}
def oracle_rows(s,labels):
    w=s.sector_weights; phys=np.flatnonzero(s.sector_sizes); order=phys[np.argsort(-w[phys],kind='stable')]
    k=len(labels); O=order[:k]; E=lambda ls:1e3*(L.subspace_energy(s,np.flatnonzero(np.isin(s.open_shell_patterns,ls)))-s.fci.energy)
    ea=E(labels); eo=E(O)
    cum=np.cumsum(w[order]); wa=w[labels].sum()
    k_w=int(np.searchsorted(cum,wa-1e-13)+1)
    k_e=L.shortest_prefix_meeting(len(order),lambda q:E(order[:q])<=ea)
    return dict(k=k,overlap=len(np.intersect1d(labels,O)),missed_oracle=k-len(np.intersect1d(labels,O)),jaccard=len(np.intersect1d(labels,O))/len(np.union1d(labels,O)),
        miss_A=1-wa,miss_oracle=1-w[O].sum(),dim_A=int(s.sector_sizes[labels].sum()),dim_oracle=int(s.sector_sizes[O].sum()),E_A=ea,E_oracle=eo,
        k_weight_equiv=k_w,k_energy_equiv=k_e,dim_energy_equiv=int(s.sector_sizes[order[:k_e]].sum()),worst_rank=int(max(np.flatnonzero(np.isin(order,labels)))+1))
T=[];M=[];B=[]
for name,s in runs.items():
    w=s.fci_weights; mag=np.abs(s.fci_coefficients); cfg=s.fci.configurations; ucfg,inv=np.unique(cfg,return_inverse=True)
    for R in (3,5):
        for rep in (1,2,3):
            st=L.qsense_final_state(s,'fully adaptive',R,replicate=rep); h=L.run_history(s,'fully adaptive',R,replicate=rep)
            last=np.sort(h[(h['round']==h['round'].max())&h.admitted].label.to_numpy()); A=np.flatnonzero(np.isin(s.open_shell_patterns,last))
            e=1e3*(st.energy-s.fci.energy); H=hci_for(name,e)
            outA=np.setdiff1d(H,A); outS=np.setdiff1d(H,st.addresses)
            row=dict(system=name,R=R,rep=rep,S=len(st.addresses),A=len(A),E_S=e,hci=len(H),hci_not_in_A=len(outA),w_hci_not_in_A=w[outA].sum(),sectors_hci_not_in_A=len(np.unique(s.open_shell_patterns[outA])),hci_not_in_S=len(outS),w_hci_not_in_S=w[outS].sum(),E_A_plus_hci=1e3*(L.subspace_energy(s,np.union1d(A,H))-s.fci.energy),
                     **oracle_rows(s,last))
            T.append(row)
            prepared,_=L.run_round_preparations(s,'fully adaptive',R,replicate=rep)
            fund=h[h.funded]
            if any(u not in prepared[r] for r,u in zip(fund['round'],fund.uid)):
                print(name,R,rep,'no preparations'); continue
            masks={'|c|>1e-3':mag>1e-3,'|c|>1e-4':mag>1e-4,'HCI set':np.isin(np.arange(len(w)),H)}
            per=[]
            act_cfg=np.zeros(len(ucfg)); exa_cfg=np.zeros(len(ucfg))
            for r,u,n in zip(fund['round'],fund.uid,fund.shots_round_total):
                p=prepared[r][u]; a=p.addresses; P=p.probabilities; Ws=w[a].sum()
                ex=w[a]/Ws if Ws>0 else np.full(len(a),1/len(a)); un=np.full(len(a),1/len(a))
                np.add.at(act_cfg,inv[a],n*P); np.add.at(exa_cfg,inv[a],n*ex)
                for mn,ma in masks.items():
                    per.append(dict(round=r,n=n,mask=mn,actual=P[ma[a]].sum(),uniform=un[ma[a]].sum(),exact=ex[ma[a]].sum()))
            per=pd.DataFrame(per)
            for scope,sel in (('all rounds',per),('rounds 2+',per[per['round']>1]),('last round',per[per['round']==per['round'].max()])):
                for mn,g in sel.groupby('mask'):
                    M.append(dict(system=name,R=R,rep=rep,scope=scope,mask=mn,shots=g.n.sum(),actual=(g.n*g.actual).sum()/g.n.sum(),uniform=(g.n*g.uniform).sum()/g.n.sum(),exact=(g.n*g.exact).sum()/g.n.sum()))
            T[-1].update(mis_act_med=np.median(act_cfg[inv[outS]]) if len(outS) else np.nan,mis_exa_med=np.median(exa_cfg[inv[outS]]) if len(outS) else np.nan,
                         mis_act_mean=act_cfg[inv[outS]].mean() if len(outS) else np.nan,mis_exa_mean=exa_cfg[inv[outS]].mean() if len(outS) else np.nan)
            # the S tail: expected shots of SDs in S that HCI does not use
            tail=np.setdiff1d(st.addresses,H)
            T[-1].update(tail_n=len(tail),tail_act_med=np.median(act_cfg[inv[tail]]),tail_exa_med=np.median(exa_cfg[inv[tail]]),tail_w=w[tail].sum())
            print(name,R,rep,'ok',flush=True)
    # coverage by shot budget, from the round files
    for shots in (10**4,10**5,10**6,10**7):
        for R in (3,5):
            for rep in (1,2,3):
                if not L.has_run(s,'fully adaptive',R,shots,rep): continue
                h=L.run_history(s,'fully adaptive',R,shots,rep); last=np.sort(h[(h['round']==h['round'].max())&h.admitted].label.to_numpy())
                rr=L.run_row(s,'fully adaptive',R,shots,rep)
                B.append(dict(system=name,R=R,shots=shots,rep=rep,dim=rr.dim,E_S=1e3*(rr.E_before-s.fci.energy),**oracle_rows(s,last)))
    print(name,'budgets ok',flush=True)
pd.DataFrame(T).to_csv(SCR/'pinpoint_runs.csv',index=False); pd.DataFrame(M).to_csv(SCR/'pinpoint_mass.csv',index=False); pd.DataFrame(B).to_csv(SCR/'pinpoint_budget.csv',index=False)
print('solves',L.NEW_SUBSPACE_SOLVES[0])
