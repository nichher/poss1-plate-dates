"""confirmed marks vs Gaia (G<19.5, moved to plate epoch) using scan B positions; plates with a local Gaia file"""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *
L=pd.read_pickle(W+'local.pkl'); mv=set(pd.read_csv('/home/claude/vasco/extra_plates/deliver/results/moving_stars/moved_stars.csv').id); o=[]
for n in L.name.unique():
    if not os.path.exists(f'{W}gaia/{n}.npz'): continue
    g=gaia(n); T=cKDTree(g[['x','y']].values); q=L[L.name==n].copy(); bx,by=tan(q.bra.values,q.bde.values,P.ra0[n],P.de0[n]); q['gB'],i=T.query(np.c_[bx,by]); q['G']=g.G.values[i]; q['gL']=T.query(np.c_[q.x,q.y])[0]; q['gS']=T.query(np.c_[bx+40,by])[0]; o.append(q)
q=pd.concat(o); q['moved']=q.id.isin(mv); q['off']=np.hypot(q.lx,q.ly); q.to_pickle(W+'gaiaB.pkl'); c=q[(q.dl<1.5)&(q.votes>0)]
print(c[~c.moved].groupby('name').agg(n=('gB','size'),off=('off','median'),B_lt1=('gB',lambda v:(v<1).mean()),B_lt2=('gB',lambda v:(v<2).mean()),B5=('gB',lambda v:(v<5).mean()),list1=('gL',lambda v:(v<2).mean()),list5=('gL',lambda v:(v<5).mean()),chance2=('gS',lambda v:(v<2).mean())).round(3)); print('moved',(c[c.moved].gB<1.5).mean())
for a,b in ((0,1),(1,2),(2,3),(3,4),(4,5),(5,7),(7,15)):
    g=c[~c.moved&(c.off>=a)&(c.off<b)]; print('offset',a,b,len(g),'Gaia within 1.5 of B pos',round((g.gB<1.5).mean(),3) if len(g) else '')
