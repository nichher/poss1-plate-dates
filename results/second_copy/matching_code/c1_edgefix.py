"""Rows at or beyond the edge of scan B, decided locally and without looking at the match result: for marks >2.8 deg out on either axis, the own-plate scan-B detections 5-75" away leave a gap in direction of more than 180 deg (nothing on one side), or there are none. The mark's own counterpart (<5") is never used."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *
r=pd.read_pickle(W+'props.pkl'); e=pd.read_csv('/home/claude/vasco/copies/tables/scanB_edges_51_plates.csv').set_index('name').dropna(); g=np.full(len(r),0.); N=np.zeros(len(r),int); pos=0; r=r.reset_index(drop=True)
for n,q in r.groupby('name'):
    b,_=loadB(n,'near'); X=b[['x','y']].values; T=cKDTree(X); p=q[['x','y']].values+q[['lx','ly']].values*(np.hypot(q.lx,q.ly).values[:,None]<20); L=T.query_ball_point(p,75)
    for i,l,c in zip(q.index,L,p):
        d=X[l]-c; d=d[np.hypot(*d.T)>5]; N[i]=len(d)
        if len(d)<2: g[i]=360; continue
        a=np.sort(np.degrees(np.arctan2(d[:,1],d[:,0]))); g[i]=max(np.diff(a).max(),360-(a[-1]-a[0]))
r['gap']=g; r['nring']=N; r['edge']=(r.side>2.8)&(r.gap>180); r['cov0']=r['cov']; r['cov']=r['cov']&~r.edge; r.to_pickle(W+'props.pkl')
t=r[r.true&r.cov0] if 'true' in r else None; t=r[r['true']&r.cov0]; print('clean rows newly not covered',t.edge.sum(),'of which had counterpart',(t.edge&t.c).sum(),'one-copy',(t.edge&~t.c).sum()); print(t.groupby(pd.cut(t.side,[0,2.6,2.8,2.9,2.95,3,3.05,3.1,3.4])).agg(n=('c','size'),onecopy=('c',lambda v:(~v).mean()),gap180=('gap',lambda v:(v>180).mean()),nring=('nring','median')).round(3)); u=t[~t.edge]; print('after:',u.groupby(pd.cut(u.side,[0,2.6,2.8,2.9,2.95,3,3.05,3.1,3.4])).c.agg(n='size',onecopy=lambda v:(~v).mean()).round(3))
k=t[t.name.isin(e.index)&(t.side>2.8)]; E=e.loc[k.name]; ins=np.min([E.E.values-k.x/3600,E.W.values+k.x/3600,E.N.values-k.y/3600,E.S.values+k.y/3600],0)*3600; print('check on measured edges: rule vs distance to edge (arcsec)'); print(pd.crosstab(pd.cut(pd.Series(ins,index=k.index),[-9999,-75,0,30,75,300,9999]),[k.edge,k.c]))
