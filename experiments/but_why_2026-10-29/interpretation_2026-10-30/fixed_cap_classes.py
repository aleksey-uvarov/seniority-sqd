"""Fe2S2, replicate 2, R = 3, rebuilt candidates: the configurations with total probability below 1e-20 when the raw angles are clipped at a fixed cap, at and away from pi/4, and how many of those unreachable as run stay so.
A count on the states, per (round, candidate, configuration). Clipping is what a cap does; scaling only the capped angles (capped_angle_rows) is another control. States only, frozen raw angles; no energies."""
from random_cap_screen import *
s=L.load_system('Fe2S2 10o'); ROW=L.run_row(s,'fully adaptive',3,10**7,2); hist=L.run_history(s,'fully adaptive',3,10**7,2)
raw,builder,worst=raw_angles(s,ROW,hist)
def unreachable(fn):
    found=set()
    for r,(uids,idx,th) in raw.items():
        new=[[float(x) for x in fn(np.array(g,dtype=float))] if len(g) else [] for g in th]
        for uid,state in zip(uids,builder._states(idx,new)):
            a,b=kernel.occupation_strings(np.asarray(state[0])); keys,inv=np.unique(a&b,return_inverse=True)
            p=np.bincount(inv,weights=np.abs(np.asarray(state[2],dtype=float))**2)
            found|={(r,uid,int(k)) for k in keys[p<L.TINY_PROBABILITY]}
    return found
clip=lambda f:(lambda t:np.sign(t)*np.minimum(np.abs(t),f*Q))
as_run=unreachable(clip(1.0))
print('as run:',len(as_run),'per (round, candidate, configuration);',len({(u,k) for r,u,k in as_run}),'distinct (state, configuration), in',len({u for r,u,k in as_run}),'states; clip check',worst)
caps=(0.3,0.5,0.7,0.9,0.99,0.999,1.001,1.01,1.05,1.1,1.2,1.4,1.6,1.8,1.95,1.99)
found={f:unreachable(clip(f)) for f in caps}
below=as_run&found[0.99]&found[0.9]&found[0.7]&found[0.5]&found[0.3]
print('unreachable as run and at every cap from 0.3 to 0.99:',len(below))
rows=[dict(cap_over_pi4=f,unreachable=len(found[f]),of_as_run_still=len(found[f]&as_run),of_the_common_class_still=len(found[f]&below)) for f in caps]
none=unreachable(lambda t:t)
rows.append(dict(cap_over_pi4=float('inf'),unreachable=len(none),of_as_run_still=len(none&as_run),of_the_common_class_still=len(none&below)))
t=pd.DataFrame(rows); t.to_csv(SCR/'fixed_cap_classes.csv',index=False); print(t.to_string(index=False))
