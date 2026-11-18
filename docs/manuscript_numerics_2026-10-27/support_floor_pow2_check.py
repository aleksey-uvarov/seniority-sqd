import sys, json, numpy as np
base=sys.argv[1]
d=np.load(base+'/dets.npy').astype(np.int8); c=np.load(base+'/coeffs.npy'); off=json.load(open(base+'/manifest.json'))['offsets']
occ=d[:,0::2]+d[:,1::2]; key=(occ.astype(np.int64)*(3**np.arange(10))).sum(-1)
n_zero_states=0; allpow2=0; examples=[]
for s in range(len(off)-1):
    sl=slice(off[s],off[s+1]); k=key[sl]; w=c[sl]**2
    confs=np.unique(k); cw=np.array([w[k==q].sum() for q in confs])
    if (cw<1e-28).any():
        n_zero_states+=1
        nz=cw[cw>1e-28]; lg=np.log2(nz); is_p2=np.allclose(lg,np.round(lg),atol=1e-9)
        allpow2+=is_p2
        if len(examples)<3: examples.append((s,len(confs),int((cw<1e-28).sum()),np.round(nz,6).tolist()))
print('states with an exactly-zero configuration:',n_zero_states,'; of these, all nonzero configuration weights powers of 2:',allpow2)
for e in examples: print(e)
