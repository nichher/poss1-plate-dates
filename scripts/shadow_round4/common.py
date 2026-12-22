import numpy as np, pandas as pd, ctypes, os
W3='../round3_work/'; W='results/shadow_round4/'; REPO='./'
Z=np.load(W3+'prep.npz'); L=ctypes.CDLL(W+'scripts/kmat.so'); ptr=lambda x:x.ctypes.data_as(ctypes.c_void_p); NP=635
ALT=np.array([500,1000,2000,3500,5000,7500,10000,15000,20200,25000,30000,35786,45000,60000,80000,100000,150000,200000.]); RG=ALT+6378.137; RG[11]=42164.; NA=18
F=np.ascontiguousarray(Z['F']); O=np.ascontiguousarray(Z['t_repo_mid_O']); S=np.ascontiguousarray(Z['t_repo_mid_S']); names=Z['plates'].astype(str); ra,de=Z['ra0'],Z['de0']
cut=(ra>100)&(ra<250)&(de>3); ALLJ=np.arange(NP,dtype=np.int32); H=dict(h10=6,h15=7,h20=8,geo=11)
raw=pd.read_csv(REPO+'downloads/svo_full/vanish-bruehl26.csv'); raw.columns=[c.lstrip('#') for c in raw.columns]
def order():
    # prep.npz was built from the same file; confirm row order by RA/DEC
    assert len(raw)==len(Z['tra']) and np.allclose(raw.RA.values,Z['tra']) and np.allclose(raw.DEC.values,Z['tde'])
order(); MOV=raw.id.isin(set(pd.read_csv(REPO+'results/moving_stars/moved_stars.csv').id)).values; assert MOV.sum()==2695
def pts(sel):
    g=Z['tp'][sel]; o=np.argsort(g,kind='stable'); l=np.ascontiguousarray(Z['tl'][sel][o]); g=g[o]; st=np.searchsorted(g,np.arange(NP+1)).astype(np.int32); return l,g.astype(np.int32),st
def kmat(l,st,js=ALLJ,np_=NP,F_=F,O_=O,S_=S):
    js=np.asarray(js,np.int32); K=np.zeros((np_,len(js),NA),np.uint16); L.kmat(np_,ptr(st),ptr(l),ptr(F_),ptr(O_),ptr(S_),NA,ptr(RG),len(js),ptr(js),ptr(K)); return K
def flags(l,g,O_=O,S_=S):
    o=np.zeros((len(g),NA),np.uint8); l=np.ascontiguousarray(l); g=np.ascontiguousarray(g.astype(np.int32)); L.flags(len(g),ptr(l),ptr(g),ptr(F),ptr(O_),ptr(S_),NA,ptr(RG),ptr(o)); return o
def Kget(mode):
    f=W+f'K_{mode}.npy'
    if not os.path.exists(f): l,g,st=pts(~MOV if mode=='out' else np.ones(len(MOV),bool)); np.save(f,kmat(l,st))
    return np.load(f)
def dense(m=60):
    f=W+'fdense.npy'
    if not os.path.exists(f):
        x=(np.arange(m)+.5)/m*6-3; X,Y=np.radians(np.meshgrid(x,x)); v=np.c_[X.ravel(),Y.ravel(),np.ones(m*m)]; v/=np.linalg.norm(v,axis=1)[:,None]
        out=np.zeros((NP,NA))
        for i in range(NP): out[i]=flags(v,np.full(m*m,i)).mean(0)
        np.save(f,out)
    return np.load(f)
def f180(): u=flags(Z['ul'],Z['up']).astype(float); return np.stack([np.bincount(Z['up'],weights=u[:,a],minlength=NP) for a in range(NA)],1)/180
def swaps(K,idx,src,strata,nr,seed):
    """idx: plate positions (global), src: pattern at each position, strata: label per position."""
    o=np.argsort(strata,kind='stable'); st=np.asarray(strata)[o]; b=np.r_[0,np.flatnonzero(st[1:]!=st[:-1])+1,len(st)].astype(np.int32)
    jp=np.asarray(idx)[o].astype(np.int32); s=np.asarray(src)[o].astype(np.int32); out=np.zeros((nr,NA),np.int32)
    L.swaps(len(jp),ptr(jp),ptr(s),len(b)-1,ptr(b),nr,NA,K.shape[1],ptr(K),ctypes.c_uint64(seed),ptr(out)); return out
def tests(obs,X):
    """marginal p per altitude, planned max-z global p, min-p (joint-rank) global p"""
    R=len(X); mu,sd=X.mean(0),X.std(0); ok=sd>0; zo=np.where(ok,(mu-obs)/np.where(ok,sd,1),0); zn=np.where(ok,(mu-X)/np.where(ok,sd,1),0)
    p1=(1+(X<=obs).sum(0))/(R+1); pz=(1+(zn.max(1)>=zo.max()-1e-12).sum())/(R+1)
    mn=np.ones(R+1)
    for a in range(NA): v=np.r_[obs[a],X[:,a]]; c=np.cumsum(np.bincount(v)); mn=np.minimum(mn,c[v]/(R+1))
    return p1,zo,pz,(mn<=mn[0]+1e-12).mean(),mn[0]
def bins(w,off=0,d=None):
    if not w: r=np.zeros(NP,int)
    else: r=np.floor((ra-off)%360/w).astype(int)
    return r if d is None else r*100+np.floor((de+90)/d).astype(int)
