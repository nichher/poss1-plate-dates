import numpy as np,pandas as pd,re,warnings; warnings.filterwarnings("ignore")
from astropy.utils import iers; iers.conf.auto_download=False
from astropy.time import Time; from astropy.coordinates import EarthLocation,get_sun; import astropy.units as u
RE=6378.137; AL=(696000-RE)/1.495978707e8
SITE={'P':EarthLocation(lat=33.3563*u.deg,lon=-116.8648*u.deg,height=1712*u.m),'U':EarthLocation(lat=-31.2722*u.deg,lon=149.0661*u.deg,height=1130*u.m)}
D=pd.read_csv('tables/second_epoch_plates.csv'); print(D.tel.value_counts(),D.emul.value_counts())
def par(s):
    m=re.match(r'(\d{4}-\d\d-\d\d)T(\d+):(\d+)',str(s)); return pd.Timestamp(m[1])+pd.Timedelta(hours=int(m[2]),minutes=min(int(m[3]),59)) if m else pd.NaT
g=np.linspace(-3,3,31); GX,GY=[a.ravel() for a in np.meshgrid(g,g)]
rows=[]
for i,r in D.iterrows():
    t0=par(r.date_obs)
    if pd.isna(t0): rows.append({}); continue
    s='U' if 'UK' in str(r.tel) else 'P'; loc=SITE[s]; t=Time(t0.to_pydatetime(),scale='utc')+float(r.exp)/2*u.min
    ha=((t.sidereal_time('mean',longitude=loc.lon).deg-r.ra0+180)%360)-180
    a0,d0=np.radians(r.ra0),np.radians(r.de0); x,e=np.radians(GX),np.radians(GY); den=np.cos(d0)-e*np.sin(d0); a=a0+np.arctan2(x,den); d=np.arctan2(np.sin(d0)+e*np.cos(d0),np.hypot(x,den)); U=np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
    o=loc.get_gcrs(t).cartesian; O=np.array([o.x.to(u.km).value,o.y.to(u.km).value,o.z.to(u.km).value]); S=get_sun(t).cartesian; S=np.array([S.x.value,S.y.value,S.z.value]).ravel(); S/=np.linalg.norm(S)
    b=U@O; dd=-b+np.sqrt(b*b-(O@O-(RE+35786)**2)); P=O+dd[:,None]*U; al=-(P@S); pe=np.linalg.norm(P+al[:,None]*S,axis=1)
    rows.append(dict(site=s,ha=ha,year=t0.year,f_geo=((al>0)&(pe<RE-al*AL)).mean(),antisun=np.degrees(np.arccos(np.clip(-(U[len(U)//2]@S),-1,1)))))
D=pd.concat([D,pd.DataFrame(rows)],axis=1); D.to_csv('tables/second_epoch_umbra.csv',index=False)
print(D.groupby(['survey','site']).agg(n=('ha','size'),ha=('ha',lambda x:x.abs().median()),y0=('year','min'),y1=('year','max'),umbra=('f_geo',lambda x:(x>0).sum()),ge50=('f_geo',lambda x:(x>=.5).sum())))
print(D[D.f_geo>.8][['survey','region','date_obs','exp','de0','ra0','ha','f_geo','site']].head(60).to_string())
