import sys, numpy as np, pandas as pd, warnings, pickle
warnings.filterwarnings('ignore')
sys.path.insert(0,'../pilot1_orbital_signatures')
from geom import *   # pal, uv, rotmats, RE, ALPHA, get_sun etc
from astropy.time import Time
import astropy.units as u
D='./work'
R0=pd.read_csv(f'{D}/geo/datecheck/impact_per_plate.csv')
M=pd.read_csv(f'{D}/plates_matched.csv').set_index('name')
T=pd.read_csv(f'{D}/data/transients.txt').rename(columns={'#RA':'ra'}); C=pd.read_csv(f'{D}/data/control.txt').rename(columns={'#RA':'ra'})
def OS(t0,expm,dday=0):
    tm=Time(pd.Timestamp(t0).to_pydatetime(),scale='utc')+(expm/2)*u.min+dday*u.day
    o=pal.get_gcrs(tm); O=np.array([o.cartesian.x.to(u.km).value,o.cartesian.y.to(u.km).value,o.cartesian.z.to(u.km).value]).ravel()
    s=get_sun(tm).cartesian; S=np.array([s.x.value,s.y.value,s.z.value]).ravel(); S/=np.linalg.norm(S); return O,S
def umbra(Pp,S):
    along=-(Pp@S); perp=np.linalg.norm(Pp+along[...,None]*S,axis=-1); return (along>0)&(perp<RE-along*ALPHA)
def shadow_r(U,O,S,R):
    b=U@O; cc=O@O-R**2; disc=b*b-cc
    dd=-b+np.sqrt(np.maximum(disc,0)); Pp=O[None,:]+dd[...,None]*U
    return umbra(Pp,S)&(disc>0)
def shadow_any(U,O,S,h,nsamp=30):
    # any point on ray with geocentric radius in [RE+h, 70000] inside umbra
    b=U@O; out=np.zeros(U.shape[:-1],bool)
    r1=RE+h
    for R in np.linspace(r1,70000,nsamp): out|=shadow_r(U,O,S,R)
    return out
def rot(U,c,th):  # rotate points U (n,3) about c by angles th (k,) -> (k,n,3)
    Rm=rotmats(c,th); return np.einsum('kij,nj->kni',Rm,U)
