"""Umbra fraction of the 2.9-deg analysis disc at mid-exposure for each plate (plate log only). Writes f_disc.csv."""
import numpy as np,pandas as pd,warnings,sys; warnings.filterwarnings("ignore")
from astropy.utils import iers; iers.conf.auto_download=False
from astropy.time import Time; from astropy.coordinates import EarthLocation,get_sun; import astropy.units as u
RE=6378.137; AL=(696000-RE)/1.495978707e8; pal=EarthLocation(lat=33.3563*u.deg,lon=-116.8648*u.deg,height=1712*u.m)
L=pd.read_csv(sys.argv[1]); L=L[L.t_start_ut.notna()]; g=np.linspace(-2.9,2.9,59); GX,GY=np.meshgrid(g,g); k=np.hypot(GX,GY)<2.9; GX,GY=np.radians(GX[k]),np.radians(GY[k]); out=[]
for r in L.itertuples():
    a0,d0=np.radians(r.ra0),np.radians(r.de0); den=np.cos(d0)-GY*np.sin(d0); a=a0+np.arctan2(GX,den); d=np.arctan2(np.sin(d0)+GY*np.cos(d0),np.hypot(GX,den)); U=np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
    t=Time(pd.Timestamp(r.t_start_ut).to_pydatetime(),scale='utc')+r.exp/2*u.min; o=pal.get_gcrs(t).cartesian; O=np.array([o.x.to(u.km).value,o.y.to(u.km).value,o.z.to(u.km).value]); S=get_sun(t).cartesian; S=np.array([S.x.value,S.y.value,S.z.value]).ravel(); S/=np.linalg.norm(S); b=U@O; q=dict(plate=r.plate)
    for h in (10000,15000,20200,35786):
        dd=-b+np.sqrt(b*b-(O@O-(RE+h)**2)); P=O+dd[:,None]*U; al=-(P@S); q[f'f{h}']=((al>0)&(np.linalg.norm(P+al[:,None]*S,axis=1)<RE-al*AL)).mean()
    out.append(q)
pd.DataFrame(out).to_csv(sys.argv[2],index=False,float_format='%.5f')
