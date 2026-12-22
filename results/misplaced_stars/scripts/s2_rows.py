"""Row by row: shift predicted from the neighbours only, match, posterior, turned-shift control. Writes work/rows.pkl"""
import sys;sys.path.insert(0,'WORKDIR/scripts')
from lib import *; from scipy.spatial import cKDTree; import json
F=json.load(open(W+'flag.json')); T=rows(); allp=pairs(T); rr=np.hypot(allp.x,allp.y).values; T['dens']=np.bincount(allp.r.values[(rr>22)&(rr<44)],minlength=len(T))/(np.pi*(44**2-22**2)); C=pd.read_pickle(W+'cells.pkl.gz').reset_index(drop=True); R=1.5; out=[]
def predict(xy,seed,sv,k=15,rmax=.5):
    """robust local linear fit of the seed shifts (sv) at every row, the row itself left out"""
    t=cKDTree(xy[seed]); d,i=t.query(xy,min(k+1,len(seed))); d=np.atleast_2d(d); i=np.atleast_2d(i); P=np.full((len(xy),2),np.nan)
    for r in range(len(xy)):
        j=[a for a,b in zip(i[r],d[r]) if seed[a]!=r and b<rmax][:k]
        if len(j)<3: continue
        u=xy[seed[j]]-xy[r]; v=sv[j]
        if len(j)>=8:
            A=np.c_[np.ones(len(j)),u]; w=np.ones(len(j))
            for _ in range(4): B_=np.linalg.lstsq(A*w[:,None],v*w[:,None],rcond=None)[0]; e=np.hypot(*(v-A@B_).T); w=1/np.sqrt(1+(e/.5)**2)
            P[r]=B_[0]
        else: P[r]=np.median(v,0)
    return P
def match(P,q,n):
    e=np.hypot(q.x.values-P[q.l.values,0],q.y.values-P[q.l.values,1]); s=pd.DataFrame(dict(l=q.l.values,e=e,j=np.arange(len(q)))).dropna().sort_values('e').drop_duplicates('l'); E=np.full(n,np.inf); J=np.full(n,-1); E[s.l]=s.e; J[s.l]=s.j; return E,J
for nm in F['plates']:
    d=T[(T.name==nm)&~T.moved]; n=len(d); c=C[(C.plate==nm)&(C.score>F['thr'])]; a0,d0=C[C.plate==nm][['a0','d0']].iloc[0]; x,y=tan(d.RA.values,d.DEC.values,a0,d0); xy=np.c_[x,y]
    loc=pd.Series(np.arange(n),index=d.index); q=allp[allp.r.isin(d.index)].copy(); q['l']=loc.reindex(q.r).values; near=np.hypot(q.x,q.y)<22; q=q[near].reset_index(drop=True)
    # seeds from the significant cells, best cell first per row
    seed={}
    for b in c.sort_values('score',ascending=False).itertuples():
        h=(np.hypot(q.x-b.sx,q.y-b.sy)<R)&(np.hypot(x[q.l]-b.cx,y[q.l]-b.cy)<b.rad)
        for j in np.flatnonzero(h):
            l=q.l[j]
            if l not in seed: seed[l]=j
    for it in range(12):
        k=np.array(sorted(seed)); sv=q[['x','y']].values[[seed[l] for l in k]]; P=predict(xy,k,sv); E,J=match(P,q,n); new={l:J[l] for l in np.flatnonzero(E<R)}
        if set(new)==set(seed) or len(new)<4: break
        seed=new
    big=np.hypot(*np.nan_to_num(P).T)>=3; hit=(E<R)&big; inreg=np.isfinite(P[:,0])&big
    # local share of matched rows (20 nearest rows in the region, itself left out) -> posterior
    I=np.flatnonzero(inreg); f=np.zeros(n)
    if len(I)>1: _,i=cKDTree(xy[I]).query(xy[I],min(21,len(I))); H=hit[I][i]; f[I]=(H.sum(1)-hit[I])/(H.shape[1]-1)
    lam=d.dens.values*np.pi*R*R; post=np.where(hit,f/(f+(1-f)*lam+1e-12),0.)
    ctl=[]
    for a in (90,180,270): cs,sn=np.cos(np.radians(a)),np.sin(np.radians(a)); ctl.append(match(np.c_[P[:,0]*cs-P[:,1]*sn,P[:,0]*sn+P[:,1]*cs],q,n)[0]<R)
    ctl=np.array(ctl)&inreg; o=d[['id','name','RA','DEC','yr','prob']].copy(); o['px'],o['py']=P.T; o['inreg'],o['hit'],o['post'],o['lam'],o['floc'],o['resid']=inreg,hit,post,lam,f,E; o['chance']=ctl.mean(0)
    s=np.where(J>=0,J,0); o['sx'],o['sy'],o['G'],o['sid']=q.x.values[s],q.y.values[s],q.g.values[s],q.sid.values[s]; o['mis']=hit&(post>=.9); out.append(o)
    print(nm,'rows',n,'+moved',int(T[T.name==nm].moved.sum()),'| in region',inreg.sum(),'matched',hit.sum(),'post>=.9',o.mis.sum(),'| turned %.1f lam-sum %.1f'%(ctl.sum(1).mean(),lam[inreg].sum()),'| resid med %.2f | shift %.1f-%.1f'%(np.median(E[hit]),*np.hypot(o.sx,o.sy)[hit].quantile([0,1])),'it',it,flush=True)
O=pd.concat(out); O.to_pickle(W+'rows.pkl'); m=O.mis; print('TOTAL misplaced',m.sum(),'plates',O[m].name.nunique(),'| expected false: posterior %.1f, turned shifts %.1f'%((1-O.post[m]).sum(),O.chance.sum()),'| region rows without star',(O.inreg&~O.hit).sum())
