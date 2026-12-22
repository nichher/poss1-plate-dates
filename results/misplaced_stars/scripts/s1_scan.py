"""All-plate scan: python3 s1_scan.py NREP. Writes work/cells.pkl (real) and work/null.npy (max score per repeat and plate)"""
import sys;sys.path.insert(0,'WORKDIR/scripts')
from lib import *;import time
from multiprocessing import Pool
T=rows(); p=pairs(T); lamA=np.pi*1.5**2/(np.pi*(44**2-22**2)); rr=np.hypot(p.x,p.y).values; T['lam']=np.bincount(p.r.values[(rr>22)&(rr<44)],minlength=len(T))*lamA
# smooth the density over the 30 nearest rows of the plate so an empty annulus is not zero
from scipy.spatial import cKDTree
RAD=(.15,.3,.6); NREP=int(sys.argv[1]); q=p[(rr<20)&~T.moved.values[p.r.values]]
def one(nm):
    d=T[(T.name==nm)&~T.moved]; 
    if len(d)<4: return nm,None,np.zeros(NREP)
    m=np.arctan2(np.sin(np.radians(d.RA)).mean(),np.cos(np.radians(d.RA)).mean()); a0,d0=np.degrees(m)%360,(d.DEC.min()+d.DEC.max())/2; x,y=tan(d.RA.values,d.DEC.values,a0,d0)
    _,i=cKDTree(np.c_[x,y]).query(np.c_[x,y],min(30,len(d))); lam=np.maximum(d.lam.values[i].mean(1),1e-5)
    loc=pd.Series(np.arange(len(d)),index=d.index.values); z=q[q.r.isin(d.index)]; r=loc.reindex(z.r.values).values; ps=np.searchsorted(r,np.arange(len(d)+1)); ox,oy=z.x.values,z.y.values
    g=np.arange(-4.,4.01,.15); X,Y=np.meshgrid(g,g); C=np.c_[X.ravel(),Y.ravel()]; near=cKDTree(np.c_[x,y]).query(C)[0]; out=[]; N=np.zeros(NREP); rng=np.random.default_rng([2026,int(nm[2:])])
    TH=rng.uniform(0,2*np.pi,(NREP,len(d)))
    for rad in RAD:
        c=C[near<rad]; o=scan(x,y,ps,ox,oy,lam,c[:,0],c[:,1],rad); out.append(np.c_[np.full(len(c),rad),c,o])
        for k in range(NREP):
            t=TH[k][r]; cs,sn=np.cos(t),np.sin(t); N[k]=max(N[k],scan(x,y,ps,ox*cs-oy*sn,ox*sn+oy*cs,lam,c[:,0],c[:,1],rad)[:,5].max())
    o=pd.DataFrame(np.concatenate(out),columns=['rad','cx','cy','n','k','sx','sy','lam','score']); o.insert(0,'plate',nm); o['a0'],o['d0']=a0,d0; return nm,o,N
if __name__=='__main__':
    t0=time.time(); P=sorted(T.name.unique()); 
    with Pool(2) as pool: R=pool.map(one,P,chunksize=4)
    pd.concat([o for _,o,_ in R if o is not None]).to_pickle(W+'cells.pkl.gz'); np.savez(W+'null.npz',plates=np.array(P),N=np.array([n for *_,n in R])); M=np.array([n for *_,n in R]).max(0)
    print('time',round(time.time()-t0),'null max per repeat: median %.2f, 95%% %.2f, 99%% %.2f, max %.2f'%(*np.quantile(M,[.5,.95,.99]),M.max()))
