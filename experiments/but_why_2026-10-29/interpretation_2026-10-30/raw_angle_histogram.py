"""Magnitudes of the raw rebuilt angles (cap lifted, no clip) in 0.5 degree bins, through the screen's own raw_angles. raw_angle_distribution.csv holds the summary of the same angles."""
from random_cap_screen import *
EDGES=np.arange(0,90.5,0.5); out=[]
for name,sys_ in (('Fe2S2 10o',L.load_system('Fe2S2 10o')),('N2 10o 1.50',fu('N2 10o 1.50')),('N2 10o 2.50',fu('N2 10o 2.50'))):
    ROW=L.run_row(sys_,'fully adaptive',3,10**7,2); hist=L.run_history(sys_,'fully adaptive',3,10**7,2)
    raw,builder,worst=raw_angles(sys_,ROW,hist)
    a=np.degrees(np.abs(np.concatenate([np.array(g,float) for r,(u,i,th) in raw.items() for g in th if len(g)])))
    n,_=np.histogram(a,EDGES); assert n.sum()==len(a)
    out+= [dict(system=name,bin_low_deg=lo,bin_high_deg=hi,angles=int(c)) for lo,hi,c in zip(EDGES[:-1],EDGES[1:],n)]
    print(name,len(a),'above 45 deg',(a>45+1e-9).mean(),'above 63 deg',(a>63).mean(),'worst clip check',worst,flush=True)
pd.DataFrame(out).to_csv(SCR/'raw_angle_histogram.csv',index=False)
