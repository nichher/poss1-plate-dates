# Independent recompute: for each SVO plate matched to VI/25, find which UT date (relative to several conventions)
# makes (LST(start) - RA_of_date) agree with the logged starting hour angle.
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
from astropy.time import Time
from astropy.coordinates import SkyCoord, FK5, Longitude
import astropy.units as u
P=pd.read_csv('./work/plates_matched.csv')
v=pd.read_csv('./work/data/vi25.tsv',sep='\t',comment='#').iloc[2:].reset_index(drop=True)
LON=-116.8630  # Palomar, deg E
def hhmm(s):
    a=str(s).strip().split(':'); return float(a[0])+float(a[1])/60
out=[]
for _,r in P.iterrows():
    vr=v.iloc[int(r.vi)]
    try:
        loc=pd.Timestamp(vr.Obs.strip()+' '+vr.ObsE.strip())
    except Exception:
        continue
    ha0=hhmm(vr.EHA)*15*(1 if vr.EHAew.strip()=='W' else -1)
    ra1950=float(vr._RAB1950); de1950=float(vr._DEB1950)
    # candidate UT start times (all as pandas timestamps)
    cand={'SVO':pd.Timestamp(r.t_start),
          'naive(Obs+ObsE+8h)':loc+pd.Timedelta(hours=8),
          'night-of(+1d)':loc+pd.Timedelta(hours=8)+pd.Timedelta(days=1)}
    # also: Obs date, but with civil-date logic: if local time<12h, civil date = Obs+1 (night-of-start convention)
    civ=loc+pd.Timedelta(days=1) if loc.hour<12 else loc
    cand['night-start-convention']=civ+pd.Timedelta(hours=8)
    res=dict(name=r['name'],Obs=vr.Obs.strip(),fObs=vr.fObs.strip(),ObsE=vr.ObsE.strip(),EHA=ha0,ra1950=ra1950,de1950=de1950,svo=r.t_start)
    for k,t in cand.items():
        T=Time(t.to_pydatetime(),scale='utc')
        c=SkyCoord(ra1950*u.deg,de1950*u.deg,frame='fk4',equinox='B1950').transform_to(FK5(equinox=T))
        lst=T.sidereal_time('mean',longitude=LON*u.deg).deg
        ha=((lst-c.ra.deg+180)%360)-180
        res['err_'+k]=((ha-ha0+180)%360)-180
    out.append(res)
D=pd.DataFrame(out); D.to_csv('./work/geo/datecheck/hacheck_all.csv',index=False)
print(len(D))
for k in [c for c in D.columns if c.startswith('err_')]:
    e=D[k]; d=np.round(e/0.98565).astype(int)
    print(k,'median err %.3f'%e.median(),'| days-of-drift histogram', d.value_counts().sort_index().to_dict())
