#!/usr/bin/env python3
"""FROZEN test of the Earth-shadow deficit on POSS-I plates that are not in the SVO list. Run once, after prereg.md is committed.
Usage: run_test.py CANDDIR HPMDIR PLATE_LIST F_DISC NEW_E_SAMPLE O_SAMPLE OUT.csv [BELTFLAG]   (--dry replaces every count by random numbers)"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd
from cleanlib import *; from shadowstat import *
dry='--dry' in sys.argv; A=[a for a in sys.argv[1:] if a!='--dry']; CD,HD,PL,FD,NE,OS,OUT=A[:7]
L=pd.read_csv(PL).set_index('plate'); F=pd.read_csv(FD).set_index('plate'); rng=np.random.default_rng(4)
def counts(plates,belt=()):
    rows=[]
    for p in plates:
        r=dict(plate=p,ok=False)
        if dry: r.update(ok=True,n30=rng.poisson(60),n15=rng.poisson(120),cov=1.)
        else:
            try:
                if p in belt: X,cov=load_belt(p,L.ra0[p],L.de0[p]); tiles=37
                else: X,J=load_new(CD,p); cov=J['coverage']; tiles=sum(1 for m in J['metas'] if m.get('ok'))
                H=read_hpm(f'{HD}/{p}_hpm.tsv'); y=float(L.night[p][:4])+.5
                a,i=clean(X,H,y,30,(.85,1.3)); b,_=clean(X,H,y,15,(.8,1.4))
                r.update(cov=cov,tiles=tiles,ref=i.get('ref'))
                if a is not None: r.update(n30=len(a),n15=len(b),ok=cov>=.80)
                else: r['why']='fewer than 10 reference stars'
            except Exception as e: r['why']=repr(e)[:80]
        rows.append(r)
    return pd.DataFrame(rows).set_index('plate')
def test(name,C,S,alt,col,seed=20261222):
    S=S[C.ok.reindex(S.index).fillna(False).astype(bool)]; f=F[f'f{alt}'].reindex(S.index).values; y=(C[col]/C['cov']).reindex(S.index).values.astype(float); st=S.rab.values; cv=np.c_[S.glat.abs(),S.row]
    P=perms(st,19999,seed); g,p,ratio,_=stat(y,f,st,cv,P); g0=lambda i:stat(y[i],f[i],st[i],cv[i],np.arange(len(i))[None,:])[2]
    b=np.random.default_rng(seed+1); B=[]
    for _ in range(2000):
        i=np.concatenate([b.choice(np.flatnonzero(st==u),(st==u).sum()) for u in np.unique(st)])
        if f[i].var()>0: B.append(g0(i))
    um=np.flatnonzero(f>0); loo=[stat(np.delete(y,j),np.delete(f,j),np.delete(st,j),np.delete(cv,j,0),np.arange(len(y)-1)[None,:])[2] for j in um]
    return dict(test=name,alt_km=alt,plates=len(S),umbra_plates=len(um),plate_equiv=round(f.sum(),1),ratio=ratio,lo95=np.percentile(B,5),hi95=np.percentile(B,95),p_deficit=p,loo_min=min(loo) if loo else np.nan,loo_max=max(loo) if loo else np.nan)
E=pd.read_csv(NE,index_col=0); R=[]; C=counts(E.index)
print('new E usable',int(C.ok.sum()),'of',len(C),'; umbra usable',int((C.ok&(F.f15000.reindex(C.index)>0)).sum()),'of',int((F.f15000.reindex(C.index)>0).sum()))
R.append(test('PRIMARY new E',C,E,15000,'n30'))
for h in (10000,20200,35786): R.append(test('S new E',C,E,h,'n30'))
R.append(test('S new E, S/N>=15',C,E,15000,'n15'))
B=L[(L.index.str.startswith('XE'))&(L.de0.between(-8.5,-3.5))&~L.in_list.astype(bool)&(L.glat.abs()>10)].copy(); B['rab']=(B.ra0//30*30).astype(int); B['row']=-6
CB=counts(B.index,belt=set(B.index)); R.append(test('S new E + belt plates (already seen)',pd.concat([C,CB]),pd.concat([E[['glat','rab','row']],B[['glat','rab','row']]]),15000,'n30'))
if OS!='none':
    O=pd.read_csv(OS,index_col=0); CO=counts(O.index); R.append(test('S her region, O plates',CO,O,15000,'n30')); C=pd.concat([C,CO])
R=pd.DataFrame(R); s=R.index[1:]; q=R.p_deficit[s].sort_values(); m=6; h=np.minimum(1,np.maximum.accumulate([(m-k)*v for k,v in enumerate(q)])); R['holm']=pd.Series(h,index=q.index)
R.to_csv(OUT,index=False,float_format='%.4f'); print(R.to_string()); pd.concat([C,CB]).to_csv(OUT.replace('.csv','_counts.csv'))
