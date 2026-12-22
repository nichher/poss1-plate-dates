"""One definition of a clean candidate list, used for old check/control plates and, after the freeze, unchanged for the new plates.
Input: detections that are isolated (no other within 10"), >=6 px, elongation<1.3, peak S/N>=8, FWHM 1.5-5 px, >30 px from a tile edge, >5" from Gaia DR3 and
Pan-STARRS1, outside the masks round G<14 stars, within 2.9 deg of the plate centre; `ir` = >5" from AllWISE."""
import numpy as np,pandas as pd,glob,json,os
from scipy.spatial import cKDTree
uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
def tanp(ra,dec,ra0,de0):
    a,d,a0,d0=map(np.radians,(ra,dec,ra0,de0)); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    return np.degrees(np.cos(d)*np.sin(a-a0)/c),np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c)
def read_hpm(f):
    H=[]
    for l in open(f):
        try: H.append([float(v) for v in l.split('\t')])
        except ValueError: pass
    return np.array(H)
def clean(X,H,year,snr=30,rel=(.85,1.3)):
    """Returns (list, info). Star removal: Gaia PM>20 mas/yr stars moved back to the plate year; plate offset = median over stars within 6"; match 4".
    FWHM scale = median FWHM of those stars with S/N>25 on the same plate."""
    dt=year-2016; de=H[:,1]+H[:,3]*dt/3.6e6; ra=H[:,0]+H[:,2]*dt/3.6e6/np.cos(np.radians(H[:,1])); K=cKDTree(uv(ra,de))
    d,i=K.query(uv(X.ra.values,X.dec.values)); ok=np.degrees(d)*3600<6; cd=np.cos(np.radians(X.dec.values)); w=((X.ra.values-ra[i]+180)%360-180)*cd
    if ok.sum()<10: return None,dict(ref=int(ok.sum()))
    ox,oy=np.median(w[ok]),np.median((X.dec.values-de[i])[ok]); star=np.degrees(K.query(uv(X.ra.values-ox/cd,X.dec.values-oy))[0])*3600<4
    ref=star&(X.snr.values>25); 
    if ref.sum()<10: return None,dict(ref=int(ref.sum()))
    med=np.median(X.fwhm.values[ref]); q=X.fwhm.values/med
    keep=(~star)&X.ir.values&(X.snr.values>=snr)&(q>=rel[0])&(q<=rel[1])
    return X[keep],dict(ref=int(ref.sum()),fwhm=float(med),off=float(np.hypot(ox,oy)*3600))
def load_new(D,p):
    X=pd.read_csv(f'{D}/{p}.csv.gz'); X['ir']=X.level>=2; J=json.load(open(f'{D}/{p}.json')); return X,J
def load_belt(p,ra0,de0,W='/home/claude/vasco/belt_work_pub'):
    A=[]; F=[]
    for f in sorted(glob.glob(f'{W}/{p}/tile_*.npz')):
        z=np.load(f,allow_pickle=True)
        if int(z['skip']): continue
        w=f.replace('tile_','wise_'); d={k:z[k] for k in('ra','dec','sg','sp','bright','edge','npix','peak','noise','fwhm','elong','nn10')}; d['sw']=np.load(w)['sw']; A.append(pd.DataFrame(d)); F.append(np.c_[z['gra'],z['gde']])
    X=pd.concat(A).sort_values('edge',ascending=False).reset_index(drop=True)
    X=X.drop(index=list({max(q) for q in cKDTree(uv(X.ra.values,X.dec.values)).query_pairs(np.radians(2/3600))}))
    X['snr']=X.peak/X.noise; X['ir']=X.sw>5; x,y=tanp(X.ra.values,X.dec.values,ra0,de0)
    X=X[(np.hypot(x,y)<2.9)&(X.sg>5)&(X.sp>5)&~X.bright.astype(bool)&(X.edge>30)&(X.nn10==0)&(X.npix>=6)&(X.elong<1.3)&(X.snr>=8)&(X.fwhm>=1.5)&(X.fwhm<=5)]
    F=np.vstack(F); fx,fy=tanp(F[:,0],F[:,1],ra0,de0); g=np.arange(-2.9,2.9,.05); gx,gy=np.meshgrid(g,g); k=np.hypot(gx,gy)<2.9
    return X.reset_index(drop=True),float((cKDTree(np.c_[fx,fy]).query(np.c_[gx[k],gy[k]])[0]<.06).mean())
