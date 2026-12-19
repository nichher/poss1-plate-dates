import numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body, EarthLocation
import astropy.units as u
v=pd.read_csv('./work/data/vi25.tsv',sep='\t',comment='#').iloc[2:].reset_index(drop=True)
def hms(s,deg=False):
    s=str(s).strip(); sg=-1 if s.startswith('-') else 1
    a=[abs(float(x)) for x in s.replace('+','').replace('-','').split()]
    return sg*(a[0]+a[1]/60+a[2]/3600)*(1 if deg else 15)
v['ra0']=v['_RA.icrs'].map(hms); v['de0']=v['_DE.icrs'].map(lambda s:hms(s,True))
rows=[]
for i,r in v.iterrows():
    try:
        loc=pd.Timestamp(r.Obs.strip()+' '+r.ObsE.strip()); ha=float(r.EHA.split(':')[0])+float(r.EHA.split(':')[1])/60
    except Exception: continue
    ha*= 1 if r.EHAew.strip()=='W' else -1
    rows.append(dict(i=i,xe=f'XE{int(r.MLP)-1:03d}',ra0=r.ra0,de0=r.de0,Obs=r.Obs.strip(),ObsE=r.ObsE.strip(),exp=float(r.Eexp),
        t=(loc+pd.Timedelta(days=1 if loc.hour<12 else 0)+pd.Timedelta(hours=8))))
P=pd.DataFrame(rows)
T=Time(P.t.dt.to_pydatetime(),scale='utc')
# the truth-time = night-start convention (+8h); t_mid = +exp/2
Tm=T+ (P.exp.values/2)*u.min
out=[]
for b in ['mars','jupiter','saturn']:
    # position at truth, -1d, +1d
    pos={}
    for s in (-1,0,1):
        pos[s]=get_body(b,Tm+s*u.day).icrs
    c0=SkyCoord(P.ra0.values*u.deg,P.de0.values*u.deg)
    sep=c0.separation(pos[0]).deg
    for k in np.where(sep<3.2)[0]:
        out.append(dict(planet=b,xe=P.xe[k],Obs=P.Obs[k],ObsE=P.ObsE[k],sep=sep[k],ra0=P.ra0[k],de0=P.de0[k],
            ra_t=pos[0].ra.deg[k],de_t=pos[0].dec.deg[k],
            move_deg_per_day=pos[1][k].separation(pos[-1][k]).deg/2))
O=pd.DataFrame(out); O.to_csv('planet_cands.csv',index=False)
print(len(O)); print(O.groupby('planet').move_deg_per_day.describe())
print(O.sort_values('move_deg_per_day',ascending=False).head(25).to_string())
