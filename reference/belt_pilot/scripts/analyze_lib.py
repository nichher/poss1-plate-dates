# GEO-belt tests on our own POSS-I E candidate lists. Usage: python3 -I analyze.py [nrot]
import sys, glob, json, os, numpy as np, pandas as pd, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0,'./work_belt/scripts')
from geogeom import belt_dec_topo, shadow_dirs, uv, pal
from astropy.time import Time
from astropy.coordinates import SkyCoord, FK5
import astropy.units as u
from scipy.spatial import cKDTree
G='./work/geo'; NROT=2000
rng=np.random.default_rng(20261219)
B=pd.read_csv(f'{G}/belt_plates.csv').set_index('xe')
S=pd.read_csv('./work/plates_matched.csv').set_index('name')
RDISC=2.9
def tanp(ra,dec,ra0,de0):
    a,d,a0,d0=map(np.radians,(ra,dec,ra0,de0))
    c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    return np.degrees(np.cos(d)*np.sin(a-a0)/c),np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c)
def untan(xi,eta,ra0,de0):
    a0,d0=np.radians(ra0),np.radians(de0); xi,eta=np.radians(xi),np.radians(eta)
    den=np.cos(d0)-eta*np.sin(d0)
    return np.degrees(a0+np.arctan2(xi,den))%360,np.degrees(np.arctan2(np.sin(d0)+eta*np.cos(d0),np.hypot(xi,den)))
def load_plate(xe):
    rows=[];foot=[];metas=[]
    for f in sorted(glob.glob(f'{G}/work/{xe}/tile_*.npz')):
        z=np.load(f,allow_pickle=True); m=json.loads(str(z['meta'])); metas.append(m)
        if int(z['skip']): continue
        d={k:z[k] for k in ['ra','dec','sg','sp','bright','edge','npix','flux','peak','fwhm','elong','noise']}
        d['nn10']=z['nn10'] if 'nn10' in z.files else np.full(len(d['ra']),-1)
        rf=f.replace('tile_','ref_'); d['sb']=np.load(rf)['sb'] if os.path.exists(rf) else np.full(len(d['ra']),np.nan)
        wf=f.replace('tile_','wise_'); d['sw']=np.load(wf)['sw'] if os.path.exists(wf) else np.full(len(d['ra']),np.nan)
        rows.append(pd.DataFrame(d)); foot.append(np.c_[z['gra'],z['gde']])
    if not rows: return None,None,metas
    X=pd.concat(rows,ignore_index=True); F=np.vstack(foot)
    # dedupe across tile overlaps: keep the copy farthest from its tile edge
    X=X.sort_values('edge',ascending=False).reset_index(drop=True)
    T=cKDTree(uv(X.ra.values,X.dec.values)); pairs=T.query_pairs(np.radians(2/3600))
    drop=set(max(p) for p in pairs); X=X.drop(index=list(drop)).reset_index(drop=True)
    return X,F,metas
def select(X,strict=True):
    if strict=='ir': return select(X,True)&(X.sw>5)
    if strict=='vasco': return select(X,'ir')&(X.peak/X.noise>=25)&(X.fwhm>=2.0)&(X.fwhm<=6)
    if strict=='vasco_blue': return select(X,'vasco')&(X.sb>5)
    un=(X.sg>5)&(X.sp>5)&(~X.bright)&(X.edge>30)
    if (X.nn10>=0).all(): nn=X.nn10.values
    else:
        T=cKDTree(uv(X.ra.values,X.dec.values)); nn=np.array([len(v)-1 for v in T.query_ball_point(uv(X.ra.values,X.dec.values),np.radians(10/3600))])
    snr=X.peak/X.noise
    base=un&(nn==0)&(X.npix>=6)&(X.elong<1.3)&(snr>=8)
    if strict: return base&(X.fwhm>=1.5)&(X.fwhm<=5)
    return un
PT=pd.read_csv(f'{G}/plate_times.csv').set_index('xe') if os.path.exists(f'{G}/plate_times.csv') else None
def plate_info(xe):
    if xe in B.index: r=B.loc[xe]; return r.ra0,r.de0,Time(r.t0)+r.exp/2*u.min,r.exp
    if PT is not None and xe in PT.index:   # controls: VI/25 times, date fixed by the logged start hour angle (asteroid-verified)
        r=PT.loc[xe]; return r.ra0,r.de0,Time(r.t0)+r.exp/2*u.min,r.exp
    r=S.loc[xe]; return r.ra0,r.de0,Time(r.t_start)+r.Eexp/2*u.min,float(r.Eexp)
def belt_offset(ra,dec,tm):
    c=SkyCoord(ra*u.deg,dec*u.deg,frame='icrs').transform_to(FK5(equinox=tm))
    lst=tm.sidereal_time('apparent',longitude=pal.lon).deg
    ha=((lst-c.ra.deg+180)%360)-180
    return c.dec.deg-belt_dec_topo(ha), ha
