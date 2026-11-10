from random_cap_screen import *
keep=['random 0.6-1.4 x pi/4','random 0.8-1.2 x pi/4','random 0.6-1.0 x pi/4','random 0.8-1.0 x pi/4','random 0.9-1.0 x pi/4']
SEEDS=range(11,21)
rows=[]
for name,sys_,scales in (('N2 10o 1.50',fu('N2 10o 1.50'),(1,)),('N2 10o 2.50',fu('N2 10o 2.50'),(1,)),('Fe2S2 10o',L.load_system('Fe2S2 10o'),(1,.01))):
    ROW=L.run_row(sys_,'fully adaptive',3,10**7,2); hist=L.run_history(sys_,'fully adaptive',3,10**7,2)
    raw,builder,worst=raw_angles(sys_,ROW,hist)
    for vn in keep:
        for cs in SEEDS:
            for scale in scales:
                rows.append(dict(system=name,variant=vn,cap_seed=cs,shots=int(1e7*scale),**frozen(ROW,sys_,hist,builder,raw,VARIANTS[vn],cs,1000+cs,scale)))
        print(name,vn,'done',flush=True)
    # the same draws as the run's own rule, for the noise of the draws alone
    for ds in SEEDS:
        for scale in scales:
            rows.append(dict(system=name,variant='pi/4 (as run)',cap_seed=ds,shots=int(1e7*scale),**frozen(ROW,sys_,hist,builder,raw,VARIANTS['pi/4 (as run)'],1,1000+ds,scale)))
    for ds in SEEDS:
        for scale in scales:
            rows.append(dict(system=name,variant='fixed 0.9 x pi/4',cap_seed=ds,shots=int(1e7*scale),**frozen(ROW,sys_,hist,builder,raw,VARIANTS['fixed 0.9 x pi/4'],1,1000+ds,scale)))
    pd.DataFrame(rows).to_csv(SCR/'random_cap_seeds.csv',index=False)
R=pd.DataFrame(rows)
g=R.groupby(['system','shots','variant'],sort=False)
print(g.agg(n=('err','size'),dim=('dim','mean'),gm=('err',lambda x:np.exp(np.log(x).mean())),lo=('err','min'),med=('err','median'),hi=('err','max'),miss_hi=('miss','max'),z=('p_lt_1e20','mean'),t=('p_lt_1e4','mean')).to_string(float_format=lambda v:f'{v:.4g}'))
print('solves',L.NEW_SUBSPACE_SOLVES[0])
