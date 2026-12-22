"""Check moved stars without Gaia proper motions: 60 random list entries flagged as moved, 60 random unflagged entries at Dec>55.
Test: a UCAC4 or PPMXL star (independent astrometry, PPMXL uses USNO-B plates) whose own proper motion takes it back to within 4 arcsec of the listed position."""
import requests,numpy as np,pandas as pd,time
import os; R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..')); W=R+'/results/moving_stars/'; T=pd.read_csv(R+'/downloads/svo_full/vanish-bruehl26.csv'); T.columns=[c.lstrip('#') for c in T.columns]
M=set(pd.read_csv(W+'moved_stars.csv').id); H=T[T.DEC>55]; S=pd.concat([H[H.id.isin(M)].sample(60,random_state=1).assign(flag='moved'),H[~H.id.isin(M)].sample(60,random_state=1).assign(flag='other')]); out=[]
def q(src,cols,ra,de):
    for k in range(4):
        try:
            t=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':src,'-c':f'{ra:.6f} {de:+.6f}','-c.rs':'60','-out':cols,'-out.max':'500'},timeout=60).text
            if '#INFO' in t: break
        except requests.RequestException: time.sleep(5)
    r=[]
    for l in t.splitlines():
        try: r.append([float(v) for v in l.split('\t')])
        except ValueError: pass
    return np.array(r)
for x in S.itertuples():
    t=pd.Timestamp(x.ut_observation); y=t.year+t.dayofyear/365.25; o=dict(id=x.id,flag=x.flag,dec=x.DEC)
    for nm,src,cols,sc in(('UCAC4','I/322A/out','RAJ2000,DEJ2000,pmRA,pmDE',1.),('PPMXL','I/317/sample','RAJ2000,DEJ2000,pmRA,pmDE',1.)):
        a=q(src,cols,x.RA,x.DEC)
        if len(a)==0: o[nm]=np.nan; o[nm+'_nopm']=np.nan; continue
        dt=y-2000; c=np.cos(np.radians(a[:,1])); s=lambda k:np.hypot((a[:,0]+k*a[:,2]*dt/3.6e6/c-x.RA)*c,a[:,1]+k*a[:,3]*dt/3.6e6-x.DEC)*3600
        big=np.hypot(a[:,2],a[:,3])>45; o[nm]=s(1)[big].min() if big.any() else 99; o[nm+'_nopm']=s(0).min()
    out.append(o)
O=pd.DataFrame(out); O.to_csv(W+'second_catalogue.csv',index=False)
for c in('UCAC4','PPMXL'): print(c,O.groupby('flag')[c].agg(n='size',within4=lambda v:(v<4).sum(),none=lambda v:(v>=4).sum()+v.isna().sum()))
