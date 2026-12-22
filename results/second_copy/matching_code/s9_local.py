"""Full list, POST HOC registration: leave-one-out local offset. For each mark: the 30 nearest other marks (<0.8 deg) vote with all their B displacements <15"; densest 0.6" clump, then local linear fit. Fallback: plate linear fit (s2). Shifted controls: identical procedure. Resumable -> work/local.pkl"""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; from s2_marks import fit,SH
def local(p,T,bx,self_=None,rmax=15.,kn=30):
    n=len(p); c,A,nf=fit(p,T,bx); base=c+p/11700@A; o=base.copy(); v=np.zeros(n,int)
    if n<6: return o,v
    L=T.query_ball_point(p,rmax); D_=[bx[l]-p[i] if len(l) else np.zeros((0,2)) for i,l in enumerate(L)]; dd,ii=cKDTree(p).query(p,k=min(kn+1,n))
    for i in range(n):
        nb=ii[i][(dd[i]>0)&(dd[i]<2900)]
        if len(nb)<5: continue
        d=np.concatenate([D_[j] for j in nb]); w=np.concatenate([np.full(len(D_[j]),j) for j in nb]); 
        if len(d)<5: continue
        g=((d[:,None]-d[None])**2).sum(2); k=(np.exp(-g/2/.6**2)).sum(1); a=k.argmax(); q=g[a]<1.5**2
        for _ in range(3):
            if q.sum()<5: break
            m=np.median(d[q],0); r=d-m
            if q.sum()>=9:
                X=np.c_[np.ones(len(w)),(p[w]-p[i])/1000]; C=np.linalg.lstsq(X[q].T@X[q]+np.diag([0,.5,.5]),X[q].T@d[q],rcond=None)[0]; r=d-X@C; m=C[0]
            q=np.hypot(*r.T)<1.5
        u=len(np.unique(w[q]))
        if u>=max(5,.3*len(nb)): o[i]=m; v[i]=u
    return o,v
if __name__=='__main__':
    F=W+'local.pkl'; old=pd.read_pickle(F) if os.path.exists(F) else None; done=set(old.name) if old is not None else set(); O=[old] if old is not None else []
    M=pd.read_csv(W+'marks.csv.gz')
    for n,m in M.groupby('name'):
        if n in done or not os.path.exists(f'{W}Bnear/{n}.npz'): continue
        b,_=loadB(n,'near')
        if len(b)==0: print(n,'not on scan B'); continue
        bx=b[['x','y']].values; T=cKDTree(bx); x,y=tan(m.ra.values,m.dec.values,P.ra0[n],P.de0[n]); p=np.c_[x,y]; o,v=local(p,T,bx); d,j=T.query(p+o)
        r=pd.DataFrame(dict(id=m.id.values,name=n,x=x,y=y,lx=o[:,0],ly=o[:,1],votes=v,dl=d,bra=b.ra.values[j],bde=b.dec.values[j],bR=b.R.values[j],barea=b.area.values[j],bcls=b.cls.values[j],bn01=b.n01.values[j],bblend=b.blend.values[j],bqual=b['qual'].values[j]))
        for s in (0,3,5,6):
            ps=p+np.array(SH[s]); os_,_=local(ps,T,bx); r[f'c{s}']=T.query(ps+os_)[0]; r[f'e{s}']=T.query(p+o+np.array(SH[s]))[0]
        O.append(r)
        if len(O)%40==0: pd.concat(O).to_pickle(F)
    r=pd.concat(O); r.to_pickle(F); mv=set(pd.read_csv('/home/claude/vasco/extra_plates/deliver/results/moving_stars/moved_stars.csv').id); k=r.id.isin(mv)
    for nm,g in (('moved',r[k]),('not moved',r[~k]),('not moved, no XE524',r[~k&(r.name!='XE524')])): print(nm,len(g),g.name.nunique(),{q:(round((g.dl<q).mean(),4),'c',round(np.mean([(g[f'c{s}']<q).mean() for s in (0,3,5,6)]),4),round(np.mean([(g[f'e{s}']<q).mean() for s in (0,3,5,6)]),4)) for q in (1,1.5,2.5,5)},'voted',round((g.votes>0).mean(),3))
    g=r.assign(off=np.hypot(r.lx,r.ly)); g=g[g.votes>0]; print('offset amplitude pct 50 90 99',np.percentile(g.off,[50,90,99]).round(2),'marks with |off|>3:',(g.off>3).sum(),'>4:',(g.off>4).sum()); print(g[g.off>3].name.value_counts().head(12).to_dict())
