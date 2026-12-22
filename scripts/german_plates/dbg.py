import sys; sys.path.insert(0, sys.argv[1]); import numpy as np, pandas as pd
from load import plate; from astrometry import *; from scipy.spatial import cKDTree
A = pd.read_csv("tables/allow.csv").set_index("plate_id")
D={}
for pid in (16528,16529):
    r=A.loc[pid]; g=gaia(pid,r); d,_,_=plate(pid); X,G,st=refit(d,g,r); D[pid]=(d,X,G,st,len(g)); print(pid,st,len(g))
d,X,G,st,_=D[16528]; o=D[16529]
R=np.hypot(*X.T)/3600
Xo=o[1][((o[0].flag_clean==1)&o[0].ra_icrs.notna()).values]
s=((d.flag_clean==1)&(d.dist_edge>200)&(d.model_prediction>0.9)).values&(R<.5)
gm=cKDTree(G).query(X)[0]<6; pm=cKDTree(Xo).query(X)[0]<6
print(s.sum(),(s&gm).sum(),(s&pm).sum(),(s&gm&pm).sum())
dist,j=cKDTree(Xo).query(X[s&gm]); off=Xo[j]-X[s&gm]; print(np.quantile(dist,[.2,.4,.5,.6]).round(1), np.median(off[dist<20],0).round(1))
