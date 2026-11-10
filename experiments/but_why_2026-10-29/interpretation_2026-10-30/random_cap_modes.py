from random_cap_screen import *
def frozen_sets(s,history,builder,raw,fn,cap_seed,draw_seed):
    """As frozen(), keeping the solve space and each configuration's expected shots."""
    rng_cap=np.random.default_rng(cap_seed); rng=np.random.default_rng(draw_seed)
    prepared,_=L.run_round_preparations(s,'fully adaptive',int(ROW.rounds),replicate=int(ROW.replicate))
    current={}; cfg=s.fci.configurations; drawn=[]; exp=np.zeros(int(cfg.max())+1) if cfg.max()<5e7 else None
    states_by_round={}
    for r,(uids,idx,th) in raw.items():
        new=[[float(x) for x in fn(np.array(g,dtype=float),rng_cap)] if len(g) else [] for g in th]
        states_by_round[r]=dict(zip(uids,builder._states(idx,new)))
    prev=set()
    for r in sorted(history['round'].unique()):
        now=history[history['round']==r]; active=set(now.uid[now.admitted].astype(str))
        for u in sorted(active-prev):
            if int(r)>1 and u in states_by_round.get(int(r),{}):
                x=states_by_round[int(r)][u]; current[u]=L.preparation_from_state(s,np.array([np.asarray(o) for o in x[0]]),x[2],'variant')
            else: current[u]=prepared[int(r)][u]
        prev=active
        for u,n in zip(now.uid[now.funded].astype(str),now.shots_round_total[now.funded]):
            p=current[u]; a=p.addresses; P=p.probabilities
            drawn.append(a[rng.multinomial(int(n),P/P.sum())>0]); np.add.at(exp,cfg[a],n*P)
    d=np.unique(np.concatenate(drawn)); S=np.flatnonzero(np.isin(cfg,cfg[d]))
    return S,exp,1e3*(L.subspace_energy(s,S)-s.fci.energy)
def describe(s,c,exp):
    a=np.flatnonzero(s.fci.configurations==c); w=s.fci_weights[a].sum()
    return dict(sds=len(a),fci_weight=float(w),largest_c=float(np.abs(s.fci_coefficients[a]).max()),seniority=int(bin(int(s.open_shell_patterns[a[0]])).count('1')),expected_shots=float(exp[c]))
R=pd.read_csv(SCR/'random_cap_seeds.csv')
# 1. N2 2.50 A, the run's own rule: which configurations separate the two modes?
s=fu('N2 10o 2.50'); ROW=L.run_row(s,'fully adaptive',3,10**7,2); hist=L.run_history(s,'fully adaptive',3,10**7,2); raw,builder,_=raw_angles(s,ROW,hist)
fn=VARIANTS['pi/4 (as run)']; res=[frozen_sets(s,hist,builder,raw,fn,1,1000+ds) for ds in range(11,21)]
cfg=s.fci.configurations; errs=np.array([r[2] for r in res]); print('N2 2.50 as run',np.round(errs,3).tolist())
low=errs<0.33
inc=np.array([np.isin(np.unique(cfg),cfg[r[0]]) for r in res]); u=np.unique(cfg)
sep=np.flatnonzero(inc[low].all(0)&~inc[~low].any(0)); print('configurations in every low-error draw and in no high-error draw:',len(sep))
for c in u[sep]: print('  ',describe(s,int(c),res[0][1]))
if len(sep):
    base=res[int(np.flatnonzero(~low)[0])][0]; add=np.flatnonzero(np.isin(cfg,u[sep])); print('  high-error draw',round(float(errs[~low][0]),4),'plus these:',round(1e3*(L.subspace_energy(s,np.union1d(base,add))-s.fci.energy),4))
# 2. N2 1.50 A, the worst random draws against a typical one
s=fu('N2 10o 1.50'); ROW=L.run_row(s,'fully adaptive',3,10**7,2); hist=L.run_history(s,'fully adaptive',3,10**7,2); raw,builder,_=raw_angles(s,ROW,hist); cfg=s.fci.configurations
x=R[(R.system=='N2 10o 1.50')&(R.variant=='random 0.9-1.0 x pi/4')].sort_values('err').iloc[-1]; print('worst',x.variant,int(x.cap_seed),round(x.err,3),'miss',x.miss)
S,exp,e=frozen_sets(s,hist,builder,raw,VARIANTS[x.variant],int(x.cap_seed),1000+int(x.cap_seed))
T,exp2,e2=frozen_sets(s,hist,builder,raw,VARIANTS['pi/4 (as run)'],1,1011)
print('recomputed',round(e,3),'as-run draw',round(e2,3))
gone=np.setdiff1d(np.unique(cfg[T]),np.unique(cfg[S])); w=np.array([s.fci_weights[cfg==c].sum() for c in gone]); top=gone[np.argsort(-w)[:4]]
for c in top: print('  missing from the bad draw:',describe(s,int(c),exp),'as-run expected shots',round(float(exp2[c]),1))
add=np.flatnonzero(np.isin(cfg,top[:1])); print('  bad draw plus the heaviest:',round(1e3*(L.subspace_energy(s,np.union1d(S,add))-s.fci.energy),4))
print('solves',L.NEW_SUBSPACE_SOLVES[0])
