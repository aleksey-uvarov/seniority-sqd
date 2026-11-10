"""Read-only, states only: Fe2S2 rebuilt candidates of one run with the angles clipped to another cap, fixed or drawn per angle. No sampling, no energies."""
import sys, numpy as np, pandas as pd
sys.path.insert(0,'notebooks')
import but_why_lib as b
from sqdlab import subspace_states as kernel
pd.set_option('display.width',200)
s=b.load_system('Fe2S2 10o')
row=b.run_row(s,'fully adaptive',3,10**7,2)
states,export=b.run_states(row),b.round_export_path(row,3,10**7)
builder,history=states.builder,b.run_history(s,'fully adaptive',3,10**7,2)
def conf_probs(state):
    a,bb=kernel.occupation_strings(np.asarray(state[0]))
    _,inv=np.unique(a&bb,return_inverse=True)
    return np.bincount(inv,weights=np.abs(np.asarray(state[2],dtype=float))**2)
Q=np.pi/4
def variants():
    yield 'pi/4 (as run)',lambda t,rng:t
    for f in (0.99,0.95,0.9,0.8):
        yield f'fixed {f} x pi/4',lambda t,rng,f=f:np.clip(t,-f*Q,f*Q)
    for lo in (0.99,0.95,0.9,0.8):
        yield f'random per angle, {lo}-1 x pi/4',lambda t,rng,lo=lo:np.sign(t)*np.minimum(np.abs(t),rng.uniform(lo,1,len(t))*Q)
rows=[]
with np.load(export) as ex:
    occ=b.interleaved_occupations(ex['alpha_strings'],ex['beta_strings'],int(ex['norb'])); rs=[int(x) for x in ex['round']]
    cand=[]
    for r in rs[1:]:
        uids=sorted(history.uid[(history['round']==r)&history.candidate].astype(str),key=states.index_of_uid.__getitem__)
        k=rs.index(r-1)
        loaded=builder._load(builder._fingerprint(uids,occ[:int(ex['bag_size'][k])],np.asarray(ex[f'coefficients_round{r-1}'],dtype=float),float(ex['energy'][k])),uids)
        cand.append((uids,[builder.index_of_uid[u] for u in uids],loaded[0]))
for name,fn in variants():
    rng=np.random.default_rng(20261030)
    p=[]
    for uids,idx,thetas in cand:
        new=[[float(x) for x in fn(np.array(g,dtype=float),rng)] if len(g) else [] for g in thetas]
        p+=[conf_probs(st) for st in builder._states(idx,new)]
    p=np.concatenate(p)
    rows.append(dict(cap=name,configurations=len(p),p_below_1e20=int((p<1e-20).sum()),p_below_1e6=int((p<1e-6).sum()),p_below_1e4=int((p<1e-4).sum()),p_below_1e3=int((p<1e-3).sum())))
print(pd.DataFrame(rows).to_string(index=False))
h=history[history.funded]; print('shots per funded state-round: median',int(h.shots_round_total.median()),'by round',h.groupby('round').shots_round_total.median().astype(int).to_dict())
