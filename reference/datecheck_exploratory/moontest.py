import numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
from astropy.time import Time
from astropy.coordinates import EarthLocation, AltAz, get_body, get_sun, SkyCoord
import astropy.units as u
loc=EarthLocation.from_geodetic(-116.8630*u.deg,33.3564*u.deg,1706*u.m)
D=pd.read_csv('hacheck_all2.csv')
hr=D.ObsE.str.split(':').str[0].astype(int)
base=pd.to_datetime(D.Obs+' '+D.ObsE)+pd.to_timedelta((hr<12).astype(int),unit='D')+pd.Timedelta(hours=8)  # HA-consistent UT start
ok=(D['err_night-start-convention'].abs()<0.5*0.98565)   # only plates whose HA clearly fixes the date
c=SkyCoord(D.ra1950.values*u.deg,D.de1950.values*u.deg,frame='fk4',equinox='B1950').icrs
rows=[]
for s in range(-3,4):
    t=Time((base+pd.Timedelta(days=s)).dt.to_pydatetime(),scale='utc')
    fr=AltAz(obstime=t,location=loc)
    m=get_body('moon',t,loc).transform_to(fr); sun=get_sun(t).transform_to(fr)
    sep=get_body('moon',t,loc).separation(c)
    ill=0.5*(1-np.cos(get_sun(t).separation(get_body('moon',t,loc))))   # crude (elongation based) illuminated fraction
    D[f'moonalt_{s}']=m.alt.deg; D[f'sunalt_{s}']=sun.alt.deg; D[f'moonsep_{s}']=sep.deg; D[f'moonill_{s}']=ill.value if hasattr(ill,'value') else ill
D['ok']=ok; D.to_csv('moontest_all.csv',index=False)
for sub,name in ((D.ok,'all HA-consistent plates'),(D.ok&(D.svo.str[:4]!='1953'),'excluding 1953')):
    d=D[sub]; print(name,len(d))
    for s in range(-3,4):
        print(f' shift {s:+d} d: moon up(alt>0) {100*(d[f"moonalt_{s}"]>0).mean():5.1f}%  alt>-6 {100*(d[f"moonalt_{s}"]>-6).mean():5.1f}%  median moon alt {d[f"moonalt_{s}"].median():6.1f}  median illum {d[f"moonill_{s}"].median():.2f} sun alt max {d[f"sunalt_{s}"].max():.1f}')
