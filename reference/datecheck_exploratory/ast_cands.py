import numpy as np, pandas as pd, glob, re, warnings
warnings.filterwarnings('ignore')
from scipy.interpolate import CubicSpline
E=[]
eph={}
for f in glob.glob('dl/hor/*.txt'):
    n=int(f.split('/')[-1][:-4]); L=open(f).read().split('$$SOE')
    if len(L)<2: continue
    rows=[l.split(',') for l in L[1].split('$$EOE')[0].strip().splitlines()]
    t=pd.to_datetime([r[0].strip() for r in rows],format='%Y-%b-%d %H:%M')
    jd=(t-pd.Timestamp('1949-11-01')).total_seconds()/86400
    ra=np.unwrap(np.radians([float(r[3]) for r in rows])); de=np.array([float(r[4]) for r in rows]); mag=np.array([float(r[5]) for r in rows])
    eph[n]=(CubicSpline(jd,np.degrees(ra)),CubicSpline(jd,de),CubicSpline(jd,mag))
print(len(eph),'bodies')
v=pd.read_csv('./work/data/vi25.tsv',sep='\t',comment='#').iloc[2:].reset_index(drop=True)
def hms(s,deg=False):
    s=str(s).strip(); sg=-1 if s.startswith('-') else 1
    a=[abs(float(x)) for x in s.replace('+','').replace('-','').split()]
    return sg*(a[0]+a[1]/60+a[2]/3600)*(1 if deg else 15)
v['ra0']=v['_RA.icrs'].map(hms); v['de0']=v['_DE.icrs'].map(lambda s:hms(s,True))
out=[]
for i,r in v.iterrows():
    try: loc=pd.Timestamp(r.Obs.strip()+' '+r.ObsE.strip()); ex=float(r.Eexp)
    except Exception: continue
    t=loc+pd.Timedelta(days=1 if loc.hour<12 else 0)+pd.Timedelta(hours=8)+pd.Timedelta(minutes=ex/2)
    d=(t-pd.Timestamp('1949-11-01')).total_seconds()/86400
    if d<0 or d>2650: continue
    for n,(sr,sd,sm) in eph.items():
        ra=sr(d)%360; de=float(sd(d)); mg=float(sm(d))
        dx=((ra-r.ra0+180)%360-180)*np.cos(np.radians(r.de0)); dy=de-r.de0
        if abs(dx)<2.9 and abs(dy)<2.9 and mg<13.5:
            ra1=sr(d+1)%360; ra_1=sr(d-1)%360
            mv=np.hypot(((ra1-ra_1+180)%360-180)*np.cos(np.radians(de)),float(sd(d+1)-sd(d-1)))/2
            out.append(dict(xe=f'XE{int(r.MLP)-1:03d}',ast=n,Obs=r.Obs.strip(),ObsE=r.ObsE.strip(),t_mid_truth=t,ra_t=ra,de_t=de,mag=mg,move_deg_day=mv,dx=dx,dy=dy))
O=pd.DataFrame(out).drop_duplicates(['xe','ast']); O=O[O.mag<13]
O.to_csv('ast_cands.csv',index=False); print(len(O)); 
print(O.sort_values('mag').head(40).to_string())
