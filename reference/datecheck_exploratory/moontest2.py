import numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
from astropy.time import Time
from astropy.coordinates import EarthLocation, AltAz, get_body, get_sun, GeocentricTrueEcliptic
import astropy.units as u
loc=EarthLocation.from_geodetic(-116.8630*u.deg,33.3564*u.deg,1706*u.m)
D=pd.read_csv('moontest_all.csv'); D=D[D.ok].copy()
hr=D.ObsE.str.split(':').str[0].astype(int)
base=pd.to_datetime(D.Obs+' '+D.ObsE)+pd.to_timedelta((hr<12).astype(int),unit='D')+pd.Timedelta(hours=8)
t0=Time(base.dt.to_pydatetime(),scale='utc')
def lon(b,t): return b.transform_to(GeocentricTrueEcliptic(obstime=t)).lon.deg
el=(lon(get_body('moon',t0),t0)-lon(get_sun(t0),t0))%360
D['waxing']=el<180
D['y1953']=D.svo.str[:4]=='1953'
shifts=np.arange(-2.5,2.51,0.5)
for s in shifts:
    t=Time((base+pd.Timedelta(days=float(s))).dt.to_pydatetime(),scale='utc')
    D[f'alt_{s:+.1f}']=get_body('moon',t,loc).transform_to(AltAz(obstime=t,location=loc)).alt.deg
D.to_csv('moontest2_all.csv',index=False)
def show(mask,name):
    d=D[mask]; print(f'\n{name}: N={len(d)}  waxing {int(d.waxing.sum())} waning {int((~d.waxing).sum())}')
    print(' shift(d) | moon-up(alt>0) waxing | waning | (alt>-6) waxing | waning')
    for s in shifts:
        a=d[f'alt_{s:+.1f}']; w=d.waxing
        print(f' {s:+.1f}    | {100*(a[w]>0).mean():5.1f} | {100*(a[~w]>0).mean():5.1f} | {100*(a[w]>-6).mean():5.1f} | {100*(a[~w]>-6).mean():5.1f}')
show(D.y1953==False,'non-1953 plates (SVO date = base-1d)')
show(D.y1953,'1953 plates (SVO date = base)')
