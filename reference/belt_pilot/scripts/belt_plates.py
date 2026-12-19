# List POSS-I red plates whose field contains the GEO belt; UT start resolved via start HA; GEO-shadow overlap.
import sys, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
from astropy.utils import iers
iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
from astropy.time import Time
import astropy.units as u
sys.path.insert(0,'./work_belt/scripts')
from geogeom import pal, belt_dec_topo, shadow_dirs, uv
D='./work'
v=pd.read_csv(f'{D}/data/vi25.tsv',sep='\t',comment='#').iloc[2:].reset_index(drop=True)
def hms(s,deg=False):
    s=str(s).strip(); sg=-1 if s.startswith('-') else 1
    a=[abs(float(x)) for x in s.replace('+','').replace('-','').split()]
    return sg*(a[0]+a[1]/60+a[2]/3600)*(1 if deg else 15)
v['ra0']=v['_RA.icrs'].map(hms); v['de0']=v['_DE.icrs'].map(lambda s:hms(s,True))
v=v[(v.de0>-9.5)&(v.de0<-2.5)].copy()
v['xe']=v.MLP.astype(int).map(lambda m:f'XE{m-1:03d}')
rows=[]
for i,r in v.iterrows():
    try:
        loc=pd.Timestamp(r.Obs.strip()+' '+r.ObsE.strip())
    except Exception: continue
    ha0=hms(r.EHA.replace(':',' ')+' 0') ; ha0= ha0 if r.EHAew.strip()=='W' else -ha0
    best=None
    for dd in (0,1,-1):
        t=Time((loc+pd.Timedelta(hours=8)+pd.Timedelta(days=dd)).to_pydatetime(),scale='utc')
        lst=t.sidereal_time('mean',longitude=pal.lon).deg
        # plate centre of date approx: B1950 RA
        ha=((lst-float(r._RAB1950)+180)%360)-180
        err=abs(((ha-ha0+180)%360)-180)
        if best is None or err<best[0]: best=(err,t)
    rows.append(dict(xe=r.xe,POSS=r.POSS,ra0=r.ra0,de0=r.de0,exp=float(r.Eexp),t0=best[1].iso,ha0=ha0,haerr=best[0],grade=r.Erate))
P=pd.DataFrame(rows)
P=P[(P.de0>-8.5)&(P.de0<-3.5)]
# shadow: sample belt points across plate at mid exposure
fr=[]
for i,r in P.iterrows():
    tm=Time(r.t0)+r.exp/2*u.min
    ras=r.ra0+np.linspace(-3,3,61)/np.cos(np.radians(r.de0))
    lst=tm.sidereal_time('apparent',longitude=pal.lon).deg
    ha=lst-ras
    dec=belt_dec_topo(ha)
    sh=shadow_dirs(uv(ras,dec),tm)   # approx (of-date vs J2000 ~0.1-0.3 deg)
    fr.append(sh.mean())
P['belt_shadow_frac_mid']=fr
P.to_csv('./work_belt/belt_plates.csv',index=False)
print(len(P)); print(P.sort_values('belt_shadow_frac_mid',ascending=False).head(15).to_string())
print(P.haerr.describe())
