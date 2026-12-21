
import numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun
import astropy.units as u
D='/home/claude/vasco'
pal=EarthLocation(lat=33.3563*u.deg, lon=-116.8648*u.deg, height=1712*u.m)
RE=6378.137; RG=42164.0; AU=1.495978707e8; ALPHA=(696000-RE)/AU
def uv(r,d):
    r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
def load():
    X=pd.read_csv(f'{D}/objects.csv.gz')
    g=pd.read_csv(f'{D}/plates_matched.csv',index_col=0)
    P=pd.read_csv(f'{D}/plates.csv',index_col=0)
    P['t_start']=g.t_start; P['cra']=g.cra; P['cdec']=g.cdec
    return X,P
def plate_geom(P):
    t0=Time(list(P.t_start.values),scale='utc')
    out={}
    for lab,tt in [('s',t0),('m',t0+(P.exp.values/2)*u.min),('e',t0+P.exp.values*u.min)]:
        obs=pal.get_gcrs(tt)
        O=np.vstack([obs.cartesian.x.to(u.km).value,obs.cartesian.y.to(u.km).value,obs.cartesian.z.to(u.km).value]).T
        s=get_sun(tt).cartesian; S=np.vstack([s.x.value,s.y.value,s.z.value]).T; S/=np.linalg.norm(S,axis=1)[:,None]
        out[lab]=(O,S)
    return out
def shadow(U,O,S):
    b=U@O; cc=O@O-RG**2; dd=-b+np.sqrt(b*b-cc); Pp=O[None,:]+dd[...,None]*U
    along=-(Pp@S); perp=np.linalg.norm(Pp+along[...,None]*S[None,:],axis=-1)
    return (along>0)&(perp<RE-along*ALPHA)
def rotmats(c,thetas):
    K=np.array([[0,-c[2],c[1]],[c[2],0,-c[0]],[-c[1],c[0],0]])
    return np.array([np.eye(3)+np.sin(t)*K+(1-np.cos(t))*K@K for t in thetas])
