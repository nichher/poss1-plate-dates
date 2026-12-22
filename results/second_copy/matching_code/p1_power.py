"""Power for the confirmed-subset shadow test. BLIND: observed counts are shuffled between plates before anything is computed with the umbra fraction; no observed slope is formed."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts'); sys.path.insert(0,'/home/claude/vasco/extra_plates/prereg')
from lib import *; from shadowstat import *
r=pd.read_pickle(W+'props.pkl'); r=r[r['cov']&r['true']]; t=r.groupby('name').agg(nc=('c','sum'),n=('c','size')); t['nu']=t.n-t.nc
U=pd.read_csv('/home/claude/vasco/extra_plates/blind_geometry/umbra_fractions.csv').set_index('plate').loc[P.index]; rg=np.random.default_rng(20261222); rows=[]
def sim(U,f,share,deficit,nsim=400,npe=199,mode='diff'):
    st=(U.ra0//30*30).astype(int).values; cv=np.c_[U.glat.abs(),U.de0]; hit=0; T=t.values
    for s in range(nsim):
        q=T[rg.integers(0,len(T),len(U))].astype(float); keep=1-share*deficit*f; nc=rg.binomial(q[:,0].astype(int),keep); y=np.log((nc+.5)/(q[:,2]+.5)) if mode=='diff' else np.log(nc+1.)
        g,p,_,_=stat(np.expm1(y),f,st,cv,perms(st,npe,int(rg.integers(1e9)))); hit+=p<.05
    return hit/nsim
R={'all sky':U,'RA 100-250, Dec>3':U[U.ra0.between(100,250)&(U.de0>3)]}
for nm,u in R.items():
    for h in (10000,15000,20200,35786):
        f=u[f'f{h}'].fillna(0).values
        if (f>0).sum()<2: continue
        for mode in ('diff','count'):
            for share,d in ((1,0),(1,.4),(.5,.4),(.3,.4),(1,1)): rows.append((nm,h,(f>0).sum(),round(f.sum(),1),mode,share,d,sim(u,f,share,d))); print(*rows[-1],flush=True)
pd.DataFrame(rows,columns='region alt_km umbra_plates plate_equiv statistic share deficit power'.split()).to_csv('/home/claude/vasco/copies/tables/power_confirmed.csv',index=False)
