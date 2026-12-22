#!/usr/bin/env python3
"""Preregistered tests on both-copy (B) and one-copy (S) marks; follows prereg.md. Reads only files in its own folder.
  run_confirmed.py --shuffle SEED [--shadow D] [--dates X]   counts shuffled between plates, optional injected effect (tests of the script)
  run_confirmed.py --real                                    the one real run"""
import sys,os; H=os.path.dirname(os.path.abspath(__file__))+'/'; sys.path.insert(0,H)
import argparse,numpy as np,pandas as pd
from shadowstat import stat,perms
ap=argparse.ArgumentParser(); ap.add_argument('--shuffle',type=int); ap.add_argument('--real',action='store_true'); ap.add_argument('--shadow',type=float,default=0.); ap.add_argument('--dates',type=float,default=0.); ap.add_argument('--out'); ap.add_argument('--quick',action='store_true'); a=ap.parse_args()
assert a.real!=(a.shuffle is not None),'choose --real or --shuffle SEED'; assert not(a.real and (a.shadow or a.dates or a.quick))
SEED=20261222; NP,NB=(1999,200) if a.quick else (19999,2000)
t=pd.read_csv(H+'per_plate_counts_v2.csv',index_col='name').sort_index(); B,S=t['counterpart'].values.astype(int),t['no counterpart'].values.astype(int)
c=pd.read_csv(H+'copy2_status_v2.csv.gz',keep_default_na=False,usecols=['name','excluded','copy2']); c=c[c.excluded==''].groupby(['name','copy2']).size().unstack(fill_value=0); assert (c.loc[t.index,'counterpart'].values==B).all() and (c.loc[t.index,'no counterpart'].values==S).all() and B.sum()==81332 and S.sum()==17217
U=pd.read_csv(H+'umbra_fractions.csv').set_index('plate').loc[t.index]; Z=pd.read_csv(H+'plate_times_corrected.csv').set_index('plate').loc[t.index]; assert U[['f10000','f15000','f20200','f35786','glat','ra0','de0']].notna().all().all()
W=pd.read_csv(H+'test_windows.csv').set_index('date').window; day={'corrected':Z.corrected_time_utc.str[:10].values,'published':Z.svo_published_time_utc.str[:10].values}
if a.shuffle is not None:
    g=np.random.default_rng(a.shuffle); q=g.permutation(len(B)); B,S=B[q],S[q]
    if a.shadow: B=g.binomial(B,1-a.shadow*U.f15000.values)
    if a.dates: B=B+g.poisson(B*a.dates*W.reindex(day['corrected']).fillna(0).values)
ok=B+S>=10
def shadow(name,alt,y,sub=None):
    k=ok if sub is None else ok&sub; u=U[k]; f=u[f'f{alt}'].values; st=(u.ra0//30*30).astype(int).values; cv=np.c_[u.glat.abs(),u.de0]; z=np.expm1(y[k]); one=lambda i:stat(z[i],f[i],st[i],cv[i],np.arange(len(i))[None,:])[2]
    _,p,ratio,_=stat(z,f,st,cv,perms(st,NP,SEED)); r=np.random.default_rng(SEED+1); L=[]
    for _ in range(NB):
        i=np.concatenate([r.choice(np.flatnonzero(st==s),(st==s).sum()) for s in np.unique(st)])
        if f[i].var()>0: L.append(one(i))
    return dict(test=name,n=int(k.sum()),n_in=int((f>0).sum()),effect=ratio,lo95=np.percentile(L,5),hi95=np.percentile(L,95),p=p)
def dates(name,which):
    d=pd.DataFrame(dict(d=day[which],B=B,S=S)).groupby('d').sum().sort_index(); d=d[d.B+d.S>=10]; y=np.log((d.B+.5)/(d.S+.5)).values; w=W.reindex(d.index).fillna(0).values.astype(bool); v=lambda w:y[w].mean()-y[~w].mean(); g=v(w); n=len(y); nul=np.array([v(np.roll(w,j)) for j in range(5,n-4)]); r=np.random.default_rng(SEED+2); L=[]
    for _ in range(NB): L.append(r.choice(y[w],w.sum()).mean()-r.choice(y[~w],(~w).sum()).mean())
    return dict(test=name,n=n,n_in=int(w.sum()),effect=np.exp(g),lo95=np.exp(np.percentile(L,5)),hi95=np.exp(np.percentile(L,95)),p=((nul>=g).sum()+1)/(len(nul)+1))
y=np.log((B+.5)/(S+.5)); R=[shadow('P1 shadow 15000 km, ln(B/S)',15000,y),dates('P2 test dates +-1 d, corrected, ln(B/S)','corrected')]
R+=[shadow(f'S shadow {h} km, ln(B/S)',h,y) for h in (10000,20200,35786)]+[shadow('S shadow 15000 km, RA 100-250 Dec>3',15000,y,(U.ra0.between(100,250)&(U.de0>3)).values),shadow('S shadow 15000 km, ln(1+B)',15000,np.log1p(B)),dates('S test dates, published','published'),shadow('CONTROL shadow 15000 km, ln(1+S)',15000,np.log1p(S))]
R=pd.DataFrame(R)
def holm(p): o=np.argsort(p); h=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*np.asarray(p)[o])); z=np.empty(len(p)); z[o]=h; return z
R['holm']=np.nan; R.loc[0:1,'holm']=holm(R.p[0:2].values); R.loc[2:7,'holm']=holm(R.p[2:8].values)
print('REAL RUN' if a.real else f'SHUFFLED COUNTS seed {a.shuffle} injected shadow {a.shadow} dates {a.dates}'); print(R.to_string(index=False,float_format=lambda v:f'{v:.4f}'))
if a.out: R.to_csv(a.out,index=False,float_format='%.6f')
