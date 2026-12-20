import sys, os, numpy as np, pandas as pd, warnings, glob
warnings.filterwarnings('ignore')
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))  # dssio.py: copy kept from the retired belt pilot
import dssio
from astropy.io import fits
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
O=pd.read_csv('ast_cands.csv').sort_values('mag'); O=O[O.mag<12.6].head(16)
def eph(n):
    L=open(f'dl/hor/{n}.txt').read().split('$$SOE'); rows=[l.split(',') for l in L[1].split('$$EOE')[0].strip().splitlines()]
    t=pd.to_datetime([r[0].strip() for r in rows],format='%Y-%b-%d %H:%M'); jd=(t-pd.Timestamp('1949-11-01')).total_seconds()/86400
    return CubicSpline(jd,np.degrees(np.unwrap(np.radians([float(r[3]) for r in rows])))),CubicSpline(jd,[float(r[4]) for r in rows])
def sep(r1,d1,r2,d2):
    r1,d1,r2,d2=map(np.radians,(r1,d1,r2,d2)); return np.degrees(np.arccos(np.clip(np.sin(d1)*np.sin(d2)+np.cos(d1)*np.cos(d2)*np.cos(r1-r2),-1,1)))
res=[]
for _,r in O.iterrows():
    fn=f'dl/ast/{r.xe}_{r.ast}.fits'
    if not os.path.exists(fn):
        ok=dssio.curl(f'https://archive.stsci.edu/cgi-bin/dss_search?v=poss1_red&r={r.ra_t:.5f}&d={r.de_t:.5f}&e=J2000&h=45&w=45&f=fits&c=none',fn,maxt=200)
        if not ok: print('dl fail',r.xe); continue
    hd=fits.getheader(fn); img=fits.getdata(fn).astype(float)
    if hd.get('REGION')!=r.xe: print('REGION mismatch',r.xe,hd.get('REGION')); continue
    det=dssio.detect(img,nsig=4.0,minpix=5)
    ra,de,_,_=dssio.platepos(hd,det['x'],det['y'])
    sr,sd=eph(int(r.ast)); d0=(pd.Timestamp(r.t_mid_truth)-pd.Timestamp('1949-11-01')).total_seconds()/86400
    # brightest detections for context
    order=np.argsort(-det['flux'])
    row=dict(xe=r.xe,ast=int(r.ast),mag=round(r.mag,1),move=round(r.move_deg_day,3),obs=r.Obs,hd_date=hd['DATE-OBS'],n_det=len(ra))
    for s in (-2,-1,0,1,2):
        pr=float(sr(d0+s))%360; pd_=float(sd(d0+s))
        dd=sep(ra,de,pr,pd_); k=np.argmin(dd)
        row[f's{s:+d}_off_arcsec']=round(dd[k]*3600,1); row[f's{s:+d}_flux_rank']=int(np.where(order==k)[0][0]+1); row[f's{s:+d}_fwhm']=round(det['fwhm'][k],1); row[f's{s:+d}_peak']=round(float(det['peak'][k]),0)
        row[f's{s:+d}_ra']=round(pr,4); row[f's{s:+d}_de']=round(pd_,4)
    res.append(row); print(row,flush=True)
pd.DataFrame(res).to_csv('ast_test_results.csv',index=False)
