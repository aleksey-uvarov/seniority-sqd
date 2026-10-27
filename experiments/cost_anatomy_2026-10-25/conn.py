# Combinatorics only: for (22e,16o) M_S=0, how the 4235 single+double excitations of a determinant distribute over target seniority
import itertools, random
from math import comb
from collections import Counter
norb, na = 16, 11
def sen(a, b): return bin(a ^ b).count("1")
def excitations(a, b):
    occa=[p for p in range(norb) if a>>p&1]; vira=[p for p in range(norb) if not a>>p&1]
    occb=[p for p in range(norb) if b>>p&1]; virb=[p for p in range(norb) if not b>>p&1]
    out=[]
    for i in occa:
        for x in vira: out.append((a^(1<<i)^(1<<x), b))
    for i in occb:
        for x in virb: out.append((a, b^(1<<i)^(1<<x)))
    for i,j in itertools.combinations(occa,2):
        for x,y in itertools.combinations(vira,2): out.append((a^(1<<i)^(1<<j)^(1<<x)^(1<<y), b))
    for i,j in itertools.combinations(occb,2):
        for x,y in itertools.combinations(virb,2): out.append((a, b^(1<<i)^(1<<j)^(1<<x)^(1<<y)))
    for i in occa:
        for x in vira:
            for j in occb:
                for y in virb: out.append((a^(1<<i)^(1<<x), b^(1<<j)^(1<<y)))
    return out
random.seed(0)
ndet = {s: comb(s, s//2)*comb(norb-s,(2*na-s)//2) for s in range(0,11,2)}
nlab = {s: comb(norb,s)*comb(norb-s,(2*na-s)//2)//comb(norb-s,(2*na-s)//2) for s in range(0,11,2)}
print("dets per label", {s: comb(s,s//2)*comb(norb-s,(2*na-s)//2) for s in range(0,11,2)})
print("labels", {s: comb(norb,s) if (2*na-s)//2 <= norb-s else 0 for s in range(0,11,2)})
for s in (10, 8, 6):
    cnt=Counter(); n=0
    for _ in range(20):
        opens=random.sample(range(norb), s); rest=[p for p in range(norb) if p not in opens]
        pairs=random.sample(rest,(2*na-s)//2); up=random.sample(opens,s//2)
        a=sum(1<<p for p in pairs+up); b=sum(1<<p for p in pairs+[p for p in opens if p not in up])
        ex=excitations(a,b); n+=1
        assert len(ex)==4235
        cnt.update(sen(x,y) for x,y in ex)
    print(s, {k: round(v/n) for k,v in sorted(cnt.items())})
