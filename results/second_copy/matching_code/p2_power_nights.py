"""Power for the confirmed-subset date test. BLIND: night values are shuffled over nights; the 'window' nights are drawn at random as one block pattern of the right size (47 of ~309 nights, from nuke/report.md), no test date is read."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *
r=pd.read_pickle(W+'props.pkl'); r=r[r['cov']&r['true']]; night=pd.read_csv(W+'marks.csv.gz').drop_duplicates('name').set_index('name').night; r['night']=r.name.map(night); t=r.groupby('night').agg(nc=('c','sum'),n=('c','size')); t['nu']=t.n-t.nc; T=t[['nc','nu']].values; rg=np.random.default_rng(5)
NN=night.nunique(); k=round(47/309*NN); print('nights',NN,'window nights',k,'nights with data now',len(T)); rows=[]
for share in (1,.5,.3):
    for inc in (0,.2,.45,.8,1.5):
        h=0
        for s in range(1000):
            q=T[rg.integers(0,len(T),NN)].astype(float); w=np.zeros(NN,bool); st=rg.integers(0,NN,k//2+1); w[st]=w[(st+1)%NN]=True; nc=q[:,0]+rg.poisson(q[:,0]*share*inc*w); y=np.log((nc+.5)/(q[:,1]+.5)); g=y[w].mean()-y[~w].mean(); nul=np.array([y[np.roll(w,j)].mean()-y[~np.roll(w,j)].mean() for j in rg.integers(5,NN-5,199)]); h+=((nul>=g).sum()+1)/200<.05
        rows.append((share,inc,h/1000)); print(rows[-1],flush=True)
pd.DataFrame(rows,columns=['share','increase','power']).to_csv('/home/claude/vasco/copies/tables/power_nights.csv',index=False)
