import numpy as np,pandas as pd,ctypes,glob,os
B='WORKDIR/'; W=B+'work/'; REPO='REPO/'
def rows():
    T=pd.read_csv(REPO+'downloads/svo_full/vanish-bruehl26.csv'); T.columns=[c.lstrip('#') for c in T.columns]
    P=pd.read_csv(REPO+'data/plate_times_corrected.csv').set_index('plate'); t=pd.to_datetime(P.corrected_time_utc,format='ISO8601'); T['yr']=T.name.map(t.dt.year+t.dt.dayofyear/365.25)
    T['moved']=T.id.isin(set(pd.read_csv(REPO+'results/moving_stars/moved_stars.csv').id)); return T
def pairs(T,gmax=19.5):
    """star offsets (star at plate epoch minus list position, arcsec) for every row; columns r (row index in T), x, y, g, sid"""
    F=[np.load(f) for f in sorted(glob.glob(W+'g/*.npz'))]; a={k:np.concatenate([f[k] for f in F]) for k in ('id','sid','pos','pm')}
    m=a['pm'][:,2]<gmax; ix=pd.Series(np.arange(len(T)),index=T.id.values).reindex(a['id'][m]).values; ra,de=a['pos'][m].T; pm=np.nan_to_num(a['pm'][m]); dt=T.yr.values[ix]-2016.; r0,d0=T.RA.values[ix],T.DEC.values[ix]
    y=(de-d0)*3600+pm[:,1]*dt/1e3; x=((ra-r0+180)%360-180)*3600*np.cos(np.radians((de+d0)/2))+pm[:,0]*dt/1e3
    p=pd.DataFrame(dict(r=ix.astype(int),x=x,y=y,g=pm[:,2],sid=a['sid'][m])); return p.sort_values('r',kind='stable').reset_index(drop=True)
def tan(ra,de,a0,d0):
    a,d,a0,d0=map(np.radians,(ra,de,a0,d0)); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0); return np.degrees(np.cos(d)*np.sin(a-a0)/c),np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c)
L=ctypes.CDLL(B+'scripts/scan.so'); ptr=lambda v:v.ctypes.data_as(ctypes.c_void_p)
def scan(x,y,ps,ox,oy,lam,cx,cy,rad,tol=1.5,smax=20.,minhit=4):
    o=np.zeros((len(cx),6)); A=[np.ascontiguousarray(v,float) for v in (x,y,ox,oy,lam,cx,cy)]; ps=np.ascontiguousarray(ps,np.int32)
    L.scan(len(x),ptr(A[0]),ptr(A[1]),ptr(ps),ptr(A[2]),ptr(A[3]),ptr(A[4]),len(cx),ptr(A[5]),ptr(A[6]),ctypes.c_double(rad),ctypes.c_double(tol),ctypes.c_double(smax),minhit,ptr(o)); return o
