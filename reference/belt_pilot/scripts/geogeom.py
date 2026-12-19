import numpy as np, warnings
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun
import astropy.units as u
pal=EarthLocation(lat=33.3563*u.deg, lon=-116.8648*u.deg, height=1712*u.m)
RE=6378.137; RG=42164.0; AU=1.495978707e8; ALPHA=(696000-RE)/AU
def uv(r,d):
    r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
# observer in Earth-fixed frame (equatorial of date, x toward local meridian at HA=0)
_lat=np.radians(33.3563); _rho_eq=(RE+1.712)*np.cos(np.radians(33.17)); _rho_z=(RE+1.712)*np.sin(np.radians(33.17))
# geocentric latitude ~33.17 deg for Palomar
def geo_topo(ha_geo_deg, incl_dec=0.0):
    """Topocentric (HA,Dec) of a GEO point at geocentric HA ha_geo (deg, rel. to Palomar meridian), geocentric dec incl_dec."""
    h=np.radians(ha_geo_deg); d=np.radians(incl_dec)
    S=RG*np.c_[np.cos(d)*np.cos(h),-np.cos(d)*np.sin(h),np.sin(d)*np.ones_like(h)]
    O=np.array([_rho_eq,0,_rho_z])
    L=S-O; L/=np.linalg.norm(L,axis=1)[:,None]
    return np.degrees(np.arctan2(-L[:,1],L[:,0])), np.degrees(np.arcsin(L[:,2]))
_hg=np.linspace(-120,120,4801); _ht,_dt=geo_topo(_hg)
def belt_dec_topo(ha_topo_deg):
    """Topocentric dec of the geostationary belt at topocentric hour angle (deg)."""
    h=((np.asarray(ha_topo_deg)+180)%360)-180
    return np.interp(h,_ht,_dt)
def shadow_dirs(U,t):
    """U: (n,3) unit vectors (equatorial, ~of date); t: astropy Time. True where line of sight hits GEO sphere inside umbra."""
    obs=pal.get_gcrs(t); O=np.array([obs.cartesian.x.to(u.km).value,obs.cartesian.y.to(u.km).value,obs.cartesian.z.to(u.km).value]).ravel()
    s=get_sun(t).cartesian; S=np.array([s.x.value,s.y.value,s.z.value]).ravel(); S/=np.linalg.norm(S)
    b=U@O; cc=O@O-RG**2; dd=-b+np.sqrt(b*b-cc); Pp=O[None,:]+dd[:,None]*U
    along=-(Pp@S); perp=np.linalg.norm(Pp+along[:,None]*S[None,:],axis=-1)
    return (along>0)&(perp<RE-along*ALPHA)
