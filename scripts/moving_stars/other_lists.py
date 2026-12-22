import glob,numpy as np,pandas as pd
from scipy.spatial import cKDTree
import os; R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..')); W=R+'/results/moving_stars/'; uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
G=np.vstack([np.loadtxt(f,delimiter=',',skiprows=1) for f in sorted(glob.glob(R+'/downloads/gaia_pm45/g_*.csv'))]); c=np.cos(np.radians(G[:,1])); K={s:cKDTree(uv(G[:,0]+s*G[:,2]*-62.5/3.6e6/c,G[:,1]+s*G[:,3]*-62.5/3.6e6)) for s in(1,-1)}
B=pd.read_csv(R+'/downloads/svo_full/vanish-bruehl26.csv'); B.columns=[x.lstrip('#') for x in B.columns]; L={'vanish-bruehl26':B}
for n in('vanish-possi','vanish-neowise'): X=pd.read_csv(f'https://svocats.cab.inta-csic.es/{n}/cs.php?RA=180&DEC=0&SR=180&VERB=2&format=ascii',index_col=False); X.columns=[x.lstrip('#') for x in X.columns]; L[n]=X
out=[]
for n,X in L.items():
    X=X[X.DEC>-3.9]; U=uv(X.RA.values,X.DEC.values); m=np.degrees(K[1].query(U)[0])*3600<3; r=np.degrees(K[-1].query(U)[0])*3600<3
    for lo,hi in((-4,30),(30,55),(55,91),(-4,91)): b=X.DEC.between(lo,hi).values; out.append(dict(list=n,dec=f'{lo}..{hi}',entries=int(b.sum()),moved=int(m[b].sum()),reversed=int(r[b].sum()),pct=round(100*m[b].mean(),2)))
    if n!='vanish-bruehl26': print(n,'also in bruehl26 (3"):',int((np.degrees(cKDTree(uv(B.RA.values,B.DEC.values)).query(U)[0])*3600<3).sum()),'of',len(X))
O=pd.DataFrame(out); O.to_csv(W+'other_lists.csv',index=False); print(O.to_string())
