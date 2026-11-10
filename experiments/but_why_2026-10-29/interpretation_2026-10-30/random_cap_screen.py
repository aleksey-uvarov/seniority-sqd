"""Frozen counterfactual for a random per-angle cap: the run's own admitted sectors, per-state shots and psi_0 (so its raw angles), only the cap changes.
Raw angles come from the run's own rebuild path with THETA_CAP lifted and its cache off; clipping them at pi/4 must reproduce the stored angles. Round 1's state is left as run.
Not a run: psi_0, admission and allocation would all respond to the states. Nothing is written to a run folder."""
from chem_common import *
import per_csf_thetas
from sqdlab import subspace_states as kernel
from sqdlab.config import load_study
from sqdlab.load import load_runs
pd.set_option('display.width',230,'display.max_columns',None,'display.max_rows',None)
Q=np.pi/4; FU=L.OUT/'followup_2026-10-30'; KEY={'N2 10o 1.50':'1.50','N2 10o 2.50':'2.50'}
def fu(name):
    st=load_study(FU/'n2_10o_no_seniority_cap.toml'); return L.System(name,st,KEY[name],load_runs(st)[0])
VARIANTS={'pi/4 (as run)':lambda t,g:np.sign(t)*np.minimum(np.abs(t),Q),'no cap':lambda t,g:t}
for lo,hi in ((0.6,1.4),(0.8,1.2),(0.6,1.0),(0.8,1.0),(0.9,1.0),(1.0,1.4)):
    VARIANTS[f'random {lo}-{hi} x pi/4']=lambda t,g,lo=lo,hi=hi:np.sign(t)*np.minimum(np.abs(t),g.uniform(lo,hi,len(t))*Q)
for f in (0.9,):
    VARIANTS[f'fixed {f} x pi/4']=lambda t,g,f=f:np.sign(t)*np.minimum(np.abs(t),f*Q)
def conf_p(state):
    a,b=kernel.occupation_strings(np.asarray(state[0])); _,inv=np.unique(a&b,return_inverse=True)
    return np.bincount(inv,weights=np.abs(np.asarray(state[2],dtype=float))**2)
def raw_angles(s,row,history):
    st=L.run_states(row); builder=st.builder; export=L.round_export_path(row,int(row.rounds),int(row.shots))
    out={}; saved=[]; orig=per_csf_thetas.compute_per_csf_thetas
    def rec(*a,**k):
        r=orig(*a,**k); saved.append(r[0]); return r
    cap,cdir=per_csf_thetas.THETA_CAP,builder.cache_dir
    with np.load(export) as ex:
        occ=L.interleaved_occupations(ex['alpha_strings'],ex['beta_strings'],int(ex['norb'])); rs=[int(x) for x in ex['round']]
        for r in rs[1:]:
            uids=sorted(history.uid[(history['round']==r)&history.candidate].astype(str),key=st.index_of_uid.__getitem__)
            if not uids: continue
            k=rs.index(r-1); bag=occ[:int(ex['bag_size'][k])]; psi0=np.asarray(ex[f'coefficients_round{r-1}'],dtype=float); E0=float(ex['energy'][k])
            stored=builder._load(builder._fingerprint(uids,bag,psi0,E0),uids)[0]
            per_csf_thetas.THETA_CAP=np.inf; per_csf_thetas.compute_per_csf_thetas=rec; builder.cache_dir=None; builder.verbose=False
            try: builder(uids,[[[o]] for o in bag],E0,psi0)
            finally: per_csf_thetas.THETA_CAP=cap; per_csf_thetas.compute_per_csf_thetas=orig; builder.cache_dir=cdir
            raw=saved[-1]
            worst=max((np.abs(np.sign(np.array(a,float))*np.minimum(np.abs(np.array(a,float)),Q)-np.array(b,float)).max() if len(a) else 0.0) for a,b in zip(raw,stored))
            assert worst<1e-10,f'clipping raw angles does not reproduce the stored ones: {worst}'
            out[r]=(uids,[builder.index_of_uid[u] for u in uids],raw)
    return out,builder,worst
def frozen(row,s,history,builder,raw,fn,cap_seed,draw_seed,scale):
    rng_cap=np.random.default_rng(cap_seed); rng=np.random.default_rng(draw_seed)
    prepared,_=L.run_round_preparations(s,'fully adaptive',int(row.rounds),replicate=int(row.replicate))
    current={}; w=s.fci_weights; mag=np.abs(s.fci_coefficients); cfg=s.fci.configurations
    drawn=[]; n_tot=0; imp=0.0; imp4=0.0; ps=[]; fund=history[history.funded]; maxp={}
    states_by_round={}
    for r,(uids,idx,th) in raw.items():
        new=[[float(x) for x in fn(np.array(g,dtype=float),rng_cap)] if len(g) else [] for g in th]
        built=builder._states(idx,new)
        states_by_round[r]=dict(zip(uids,built)); ps+= [conf_p(x) for x in built]
    prev=set()
    for r in sorted(history['round'].unique()):
        now=history[history['round']==r]; active=set(now.uid[now.admitted].astype(str))
        for u in sorted(active-prev):
            if int(r)>1 and u in states_by_round.get(int(r),{}):
                x=states_by_round[int(r)][u]; current[u]=L.preparation_from_state(s,np.array([np.asarray(o) for o in x[0]]),x[2],'variant')
            else:
                current[u]=prepared[int(r)][u]
        prev=active
        for u,n in zip(now.uid[now.funded].astype(str),now.shots_round_total[now.funded]):
            p=current[u]; k=int(round(n*scale)); a=p.addresses; P=p.probabilities
            if k>0: drawn.append(a[rng.multinomial(k,P/P.sum())>0])
            n_tot+=n; imp+=n*P[mag[a]>1e-3].sum(); imp4+=n*P[mag[a]>1e-4].sum()
    d=np.unique(np.concatenate(drawn)); S=np.flatnonzero(np.isin(cfg,cfg[d]))
    pall=np.concatenate(ps)
    above=(mag[S]>1e-3).sum()
    return dict(dim=len(S),err=1e3*(L.subspace_energy(s,S)-s.fci.energy),miss=1-w[S].sum(),above=int(above),below_per_above=(len(S)-above)/max(above,1),sum_p_imp=imp/n_tot,sum_p_imp4=imp4/n_tot,conf=len(pall),p_lt_1e20=int((pall<1e-20).sum()),p_lt_1e4=int((pall<1e-4).sum()))
if __name__=='__main__':
    rows=[];rawinfo=[]
    for name,sys_,scales in (('Fe2S2 10o',L.load_system('Fe2S2 10o'),(1,.1,.01,.001)),('N2 10o 1.50',fu('N2 10o 1.50'),(1,)),('N2 10o 2.50',fu('N2 10o 2.50'),(1,))):
        ROW=L.run_row(sys_,'fully adaptive',3,10**7,2); hist=L.run_history(sys_,'fully adaptive',3,10**7,2)
        raw,builder,worst=raw_angles(sys_,ROW,hist)
        allr=np.abs(np.concatenate([np.array(g,float) for r,(u,i,th) in raw.items() for g in th if len(g)]))
        rawinfo.append(dict(system=name,angles=len(allr),check=worst,frac_above_pi4=(allr>Q+1e-12).mean(),frac_above_1p4=(allr>1.4*Q).mean(),frac_below_0p6=(allr<.6*Q).mean(),zero=(allr<1e-14).mean(),median_deg=np.degrees(np.median(allr)),p90_deg=np.degrees(np.quantile(allr,.9)),max_deg=np.degrees(allr.max())))
        print(rawinfo[-1],flush=True)
        for vn,fn in VARIANTS.items():
            rand=vn.startswith('random')
            for cs in ((1,2) if rand else (1,)):
                for scale in scales:
                    for ds in ((101,) if rand else (101,102)):
                        x=frozen(ROW,sys_,hist,builder,raw,fn,cs,ds+cs,scale)
                        rows.append(dict(system=name,variant=vn,cap_seed=cs,draw_seed=ds,shots=int(1e7*scale),**x))
            print(name,vn,'done',flush=True)
        pd.DataFrame(rows).to_csv(SCR/'random_cap_screen.csv',index=False); pd.DataFrame(rawinfo).to_csv(SCR/'raw_angle_distribution.csv',index=False)
    R=pd.DataFrame(rows)
    print(pd.DataFrame(rawinfo).to_string(float_format=lambda v:f'{v:.4g}',index=False))
    print(R.groupby(['system','shots','variant'],sort=False).agg(n=('dim','size'),dim=('dim','mean'),err=('err','mean'),err_lo=('err','min'),err_hi=('err','max'),miss=('miss','mean'),bpa=('below_per_above','mean'),imp=('sum_p_imp','mean'),imp4=('sum_p_imp4','mean'),conf=('conf','first'),z=('p_lt_1e20','mean'),t=('p_lt_1e4','mean')).to_string(float_format=lambda v:f'{v:.4g}'))
    print('solves',L.NEW_SUBSPACE_SOLVES[0])
