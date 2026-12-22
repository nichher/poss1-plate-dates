"""HTM level-N ids (Kunszt/Szalay numbering) for numpy arrays; ranges at level 20 covering a small box around each position."""
import numpy as np
V=np.array([[0,0,1],[1,0,0],[0,1,0],[-1,0,0],[0,-1,0],[0,0,-1]],float)
T={'S0':(1,5,2),'S1':(2,5,3),'S2':(3,5,4),'S3':(4,5,1),'N0':(1,0,4),'N1':(4,0,3),'N2':(3,0,2),'N3':(2,0,1)}
ID={'S0':8,'S1':9,'S2':10,'S3':11,'N0':12,'N1':13,'N2':14,'N3':15}
def xyz(ra,de):
    r,d=np.radians(ra),np.radians(de); return np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],-1)
def _in(p,a,b,e=-1e-15): return np.einsum('ij,ij->i',np.cross(a,b),p)>=e
def lookup(ra,de,level=20):
    p=np.atleast_2d(xyz(np.asarray(ra,float),np.asarray(de,float))); n=len(p); idn=np.zeros(n,np.int64); A=np.zeros((n,3));B=A.copy();C=A.copy(); todo=np.ones(n,bool)
    for k,(a,b,c) in T.items():
        a,b,c=(np.broadcast_to(V[i],(n,3)) for i in (a,b,c)); m=todo&_in(p,a,b)&_in(p,b,c)&_in(p,c,a)
        idn[m]=ID[k];A[m]=a[m];B[m]=b[m];C[m]=c[m];todo&=~m
    assert not todo.any()
    nz=lambda v:v/np.linalg.norm(v,axis=1,keepdims=True)
    for _ in range(level):
        w0,w1,w2=nz(B+C),nz(A+C),nz(A+B)
        c0=_in(p,A,w2)&_in(p,w2,w1)&_in(p,w1,A); c1=~c0&_in(p,B,w0)&_in(p,w0,w2)&_in(p,w2,B); c2=~c0&~c1&_in(p,C,w1)&_in(p,w1,w0)&_in(p,w0,C); c3=~(c0|c1|c2)
        idn=idn*4+np.select([c0,c1,c2],[0,1,2],3)
        nA=np.where(c0[:,None],A,np.where(c1[:,None],B,np.where(c2[:,None],C,w0)))
        nB=np.where(c0[:,None],w2,np.where(c1[:,None],w0,w1)); nC=np.where(c0[:,None],w1,np.where(c1[:,None],w2,np.where(c2[:,None],w0,w2)))
        A,B,C=nA,nB,nC
    return idn
def ranges(ids,ra,de,rad=8.,lev=13):
    """rows (id,h1,h2): level-20 ranges of all level-`lev` trixels touching a dense grid over the box +-rad arcsec. Level 13 trixel side ~40 arcsec"""
    import pandas as pd
    g=np.linspace(-1,1,5)*rad/3600; out=[]
    for dx in g:
        for dy in g:
            h=lookup(np.asarray(ra)+dx/np.cos(np.radians(de)),np.clip(np.asarray(de)+dy,-90,90),lev); out.append(pd.DataFrame(dict(id=ids,h=h)))
    d=pd.concat(out).drop_duplicates(); s=2*(20-lev); return pd.DataFrame(dict(id=d.id.values,h1=d.h.values<<s,h2=((d.h.values+1)<<s)-1)).sort_values(['id','h1']).reset_index(drop=True)
