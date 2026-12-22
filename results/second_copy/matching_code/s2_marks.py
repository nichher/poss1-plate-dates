"""Marks vs B catalogue, all plates available in Bnear (or Bfull). Offset per plate from the marks themselves (mode within 6", then linear), shifted controls treated identically.
usage: s2_marks.py  -> work/marks_match.pkl. Needs params.json (frozen from stars)."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *
SH=[(45,0),(-45,0),(0,45),(0,-45),(32,32),(-32,32),(32,-32),(-32,-32)]
def fit(p,T,b,rmax=6.):
    """offset model for positions p (n,2) onto B tree"""
    L=T.query_ball_point(p,rmax); I=np.repeat(np.arange(len(p)),[len(l) for l in L]); J=np.concatenate([np.asarray(l,int) for l in L]) if len(I) else np.array([],int)
    if len(I)<8: return np.zeros(2),np.zeros((2,2)),0
    d=b[J]-p[I]; K=cKDTree(d); 
    w=np.array([np.exp(-((d[q]-d[k])**2).sum(1)/2/.5**2).sum() for k,q in enumerate(K.query_ball_point(d,1.5))]); c=d[w.argmax()]
    for _ in range(4): q=np.hypot(*(d-c).T)<1.5; c=np.median(d[q],0)
    n=q.sum(); A=np.zeros((2,2))
    if n>=40:
        q=np.hypot(*(d-c).T)<2.; X=np.c_[np.ones(q.sum()),p[I][q]/11700]
        for _ in range(4):
            C=np.linalg.lstsq(X,d[q],rcond=None)[0]; r=np.hypot(*(d-np.c_[np.ones(len(I)),p[I]/11700]@C).T); q=r<1.5; X=np.c_[np.ones(q.sum()),p[I][q]/11700]
        c,A=C[0],C[1:]
    return c,A,int(n)
def one(n,m,mode='near'):
    b,info=loadB(n,mode); bx=b[['x','y']].values; T=cKDTree(bx); m=m.copy(); m['x'],m['y']=tan(m.ra.values,m.dec.values,P.ra0[n],P.de0[n]); p=m[['x','y']].values
    c,A,k=fit(p,T,bx); q=p+c+p/11700@A; d,j=T.query(q); m['ox'],m['oy']=(q-p).T; m['d']=d; m['nfit']=k
    # brightest B detection within 5" and nearest one
    for col in ('R','area','cls','n01','blend','qual','aI','bI'): m['b_'+col]=b[col].values[j]
    m['bdx'],m['bdy']=(bx[j]-q).T
    for s,(a,e) in enumerate(SH):
        ps=p+[a,e]; c2,A2,_=fit(ps,T,bx); m[f's{s}']=T.query(ps+c2+ps/11700@A2)[0]; m[f'u{s}']=T.query(q+[a,e])[0]
    m['ntotB']=info['ntot']; return m
if __name__=='__main__':
    assert os.path.exists('/home/claude/vasco/copies/params.json')
    M=pd.read_csv(W+'marks.csv.gz'); f=W+'marks_match.pkl'; o=[]
    for n,m in M.groupby('name'):
        if os.path.exists(f'{W}Bnear/{n}.npz'): o.append(one(n,m))
        elif os.path.exists(f'{W}Bfull/{n}.npz'): o.append(one(n,m,'full'))
    r=pd.concat(o); r.to_pickle(f); print('plates',r.name.nunique(),'marks',len(r))
