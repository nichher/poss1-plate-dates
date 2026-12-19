# Build per-object table (transients T + control C) with times, Earth-fixed coords, shadow geometry.
import sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
from astropy.time import Time
from astropy.coordinates import EarthLocation, get_sun, SkyCoord, GCRS, AltAz, ICRS
import astropy.units as u
D=sys.argv[1]
t=pd.read_csv(f'{D}/data/transients.txt').rename(columns={'#RA':'ra','DEC':'dec'}); t['set']='T'
c=pd.read_csv(f'{D}/data/control.txt').rename(columns={'#RA':'ra','DEC':'dec'}); c['set']='C'
g=pd.read_csv(f'{D}/plates_matched.csv',index_col=0)
pal=EarthLocation(lat=33.3563*u.deg, lon=-116.8648*u.deg, height=1712*u.m)
# per-plate times
P=pd.DataFrame(index=g.index)
P['t0']=Time(list(g.t_start.values),scale='utc')
P['tc']=Time(list(g.t_ctrl.values),scale='utc')
P['exp']=g.Eexp.astype(float)
P['ra0']=g.ra0; P['de0']=g.de0
tm=Time(list(g.t_start.values),scale='utc')+ (P.exp.values/2)*u.min
P['tmid_iso']=tm.iso
lst_mid=tm.sidereal_time('apparent',longitude=pal.lon).deg
P['lst_mid']=lst_mid
P['lst0']=Time(list(g.t_start.values),scale='utc').sidereal_time('apparent',longitude=pal.lon).deg
# plate HA of centre at mid (approx; lst is of date, ra0 J2000 -> precession ~ few 0.1 deg; corrected below per-object)
sun_c=get_sun(Time(list(g.t_ctrl.values),scale="utc"))
sun_m=get_sun(tm)
P['asra_c']=(sun_c.ra.deg+180)%360; P['asde_c']=-sun_c.dec.deg
P['asra_m']=(sun_m.ra.deg+180)%360; P['asde_m']=-sun_m.dec.deg
P['sunalt_mid']=get_sun(tm).transform_to(AltAz(obstime=tm,location=pal)).alt.deg
# local night label: UT-8h date (PST evening date)
P['night']=(pd.to_datetime(g.t_start)-pd.Timedelta(hours=8)).dt.strftime('%Y-%m-%d')
P['utdate']=pd.to_datetime(g.t_start).dt.strftime('%Y-%m-%d')
P['n_tr']=g.n_tr
P.drop(columns=['t0','tc']).to_csv(f'{D}/plates.csv')
X=pd.concat([t[['ra','dec','name','set','id']],c[['ra','dec','name','set','id','in_earth_shadow','angular_dist_from_antisolar_deg']]],ignore_index=True)
X=X.join(P.drop(columns=['t0','tc']),on='name')
def sep(r1,d1,r2,d2):
    r1,d1,r2,d2=map(np.radians,(r1,d1,r2,d2))
    return np.degrees(np.arccos(np.clip(np.sin(d1)*np.sin(d2)+np.cos(d1)*np.cos(d2)*np.cos(r1-r2),-1,1)))
X['as_geo_c']=sep(X.ra,X.dec,X.asra_c,X.asde_c)
X['as_geo_m']=sep(X.ra,X.dec,X.asra_m,X.asde_m)
# Earth-fixed: apparent HA/Dec of date at mid exposure (precess ICRS->CIRS-ish via astropy AltAz then back is heavy; use
# precession via FK5 of date)
from astropy.coordinates import FK5
tmo=Time(list(X.tmid_iso.values),scale='utc')
sc=SkyCoord(X.ra.values*u.deg,X.dec.values*u.deg,frame='icrs')
fk=sc.transform_to(FK5(equinox=tmo))
X['ra_date']=fk.ra.deg; X['dec_date']=fk.dec.deg
X['ha_mid']=((X.lst_mid-X.ra_date+180)%360)-180
# altitude/az at mid
lat=np.radians(33.3563); H=np.radians(X.ha_mid); d=np.radians(X.dec_date)
alt=np.arcsin(np.sin(lat)*np.sin(d)+np.cos(lat)*np.cos(d)*np.cos(H))
az=np.arctan2(-np.cos(d)*np.sin(H), np.sin(d)*np.cos(lat)-np.cos(d)*np.cos(H)*np.sin(lat))
X['alt_mid']=np.degrees(alt); X['az_mid']=np.degrees(az)%360
# topocentric GEO-altitude umbra test at start, mid, end of exposure
RE=6378.137; RG=42164.0; AU=1.495978707e8; alpha=(696000-RE)/AU
def topo_shadow(times):
    obs=pal.get_gcrs(times)
    O=np.vstack([obs.cartesian.x.to(u.km).value,obs.cartesian.y.to(u.km).value,obs.cartesian.z.to(u.km).value]).T
    s=get_sun(times).cartesian; S=np.vstack([s.x.value,s.y.value,s.z.value]).T; S/=np.linalg.norm(S,axis=1)[:,None]
    U=sc.cartesian.xyz.value.T
    b=np.sum(O*U,1); cc=np.sum(O*O,1)-RG**2
    dd=-b+np.sqrt(b*b-cc)
    Pp=O+dd[:,None]*U
    along=-np.sum(Pp*S,1)      # distance behind Earth along anti-sun axis
    perp=np.linalg.norm(Pp+along[:,None]*S,axis=1)
    rad=RE-along*alpha
    return (along>0)&(perp<rad), perp, along
t0=Time(list(pd.Series(g.t_start).reindex(X.name).values),scale='utc')
for lab,tt in [('s',t0),('m',tmo),('e',t0+X.exp.values*u.min)]:
    sh,perp,al=topo_shadow(tt); X['topo_'+lab]=sh.astype(int)
X.to_csv(f'{D}/objects.csv.gz',index=False)
cc=X[X.set=='C']
print('control flag vs my geo(ctrl time)<8.69:', pd.crosstab(cc.in_earth_shadow, cc.as_geo_c<8.69))
print('their antisolar - mine:', (cc.angular_dist_from_antisolar_deg-cc.as_geo_c).describe())
print(X.groupby('set')[['topo_s','topo_m','topo_e']].sum(), X.groupby('set').apply(lambda d:(d.as_geo_m<8.69).sum()))
print(X.groupby('set')[['ha_mid','alt_mid']].describe().T)
