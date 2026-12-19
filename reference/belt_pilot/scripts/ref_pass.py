# Post-pass: nearest detection on POSS-I blue (same night) and POSS-II red (1980s-90s) DSS cutouts, for Gaia/PS1-unmatched detections.
import sys, glob, json, os, numpy as np
sys.path.insert(0,'./work_belt/scripts')
import dssio
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from geogeom import uv
G='./work/geo'
def sky_of(fn):
    f=fits.open(fn); h=f[0].header; im=f[0].data.astype(np.float32)
    b=2 if h.get('XPIXELSZ',25)<20 else 1
    if b==2:
        H,W=im.shape[0]//2*2,im.shape[1]//2*2; im=im[:H,:W].reshape(H//2,2,W//2,2).mean(axis=(1,3))
    d=dssio.detect(im,nsig=3.0,minpix=3)
    if d is None: return np.zeros((0,2)),h
    d['x']=d['x']*b+(b-1)/2.0; d['y']=d['y']*b+(b-1)/2.0
    if 'AMDX1' in h: ra,dec,_,_=dssio.platepos(h,d['x'],d['y'])
    else: ra,dec=WCS(h).all_pix2world(d['x'],d['y'],0)
    return np.c_[ra,dec],h
for xe in sys.argv[1:]:
    if not os.path.exists(f'{G}/work/{xe}/DONE'): continue
    tmp=f'{G}/dl/ref_{xe}'; os.makedirs(tmp,exist_ok=True)
    for f in sorted(glob.glob(f'{G}/work/{xe}/tile_*.npz')):
        o=f.replace('tile_','ref_')
        if os.path.exists(o): continue
        z=np.load(f,allow_pickle=True)
        if int(z['skip']): continue
        m=json.loads(str(z['meta'])); un=(z['sg']>5)&(z['sp']>5)
        res={}
        for sv in ('poss1_blue',):
            fn=f'{tmp}/{sv}.fits'
            ok=dssio.curl(f"https://archive.stsci.edu/cgi-bin/dss_search?v={sv}&r={m['tra']:.5f}&d={m['tde']:.5f}&e=J2000&h=61&w=61&f=fits&c=none",fn,maxt=240)
            try: S,h=sky_of(fn)
            except Exception as e: S=None; print('fail',sv,f,e,flush=True)
            sep=np.full(len(z['ra']),np.nan)
            if S is not None and len(S):
                sep[un]=np.degrees(cKDTree(uv(*S.T)).query(uv(z['ra'][un],z['dec'][un]))[0])*3600
            res[sv]=sep; res[sv+'_date']=str(h.get('DATE-OBS')) if S is not None else ''; res[sv+'_region']=str(h.get('REGION')) if S is not None else ''
            if os.path.exists(fn): os.remove(fn)
        if np.isnan(res['poss1_blue'][un]).all(): print('incomplete',f,flush=True); continue
        np.savez(o,sb=res['poss1_blue'],meta=json.dumps({k:v for k,v in res.items() if k.endswith(('_date','_region'))}))
        print(xe,os.path.basename(f),json.dumps({k:v for k,v in res.items() if k.endswith(('_date','_region'))}),flush=True)
    os.system(f'rm -rf {tmp}')
