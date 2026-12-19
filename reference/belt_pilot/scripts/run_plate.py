# Usage: python3 -I run_plate.py XE### ra0 dec0   -> work/XE###/tile_*.npz (resumable). Tiles of 60' on a tangent grid.
import sys, os, json, numpy as np, time
sys.path.insert(0,'./work_belt/scripts')
import dssio
from astropy.io import fits
from scipy.spatial import cKDTree
xe,ra0,de0=sys.argv[1],float(sys.argv[2]),float(sys.argv[3])
RMAX=float(sys.argv[4]) if len(sys.argv)>4 else 3.3
W='./work_belt/work/'+xe; os.makedirs(W,exist_ok=True)
DL='./work_belt/dl/tmp_'+xe; os.makedirs(DL,exist_ok=True)
def xyz(r,d): r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
def tan2sky(xi,eta):
    a0,d0=np.radians(ra0),np.radians(de0); xi,eta=np.radians(xi),np.radians(eta)
    den=np.cos(d0)-eta*np.sin(d0); ra=a0+np.arctan2(xi,den); dec=np.arctan2(np.sin(d0)+eta*np.cos(d0),np.hypot(xi,den))
    return np.degrees(ra)%360,np.degrees(dec)
step=0.95
nfail=0
for i in range(-3,4):
  for j in range(-3,4):
    if np.hypot(i,j)*step>RMAX: continue
    out=f'{W}/tile_{i:+d}_{j:+d}.npz'
    if os.path.exists(out): continue
    tra,tde=tan2sky(i*step,j*step)
    fn=f'{DL}/t.fits'
    ok=dssio.curl(f'https://archive.stsci.edu/cgi-bin/dss_search?v=poss1_red&r={tra:.5f}&d={tde:.5f}&e=J2000&h=60&w=60&f=fits&c=none',fn)
    f=None
    for k in range(3):
        if ok:
            try: f=fits.open(fn); h=f[0].header; im=f[0].data; break
            except Exception as e: f=None
        time.sleep(10); ok=dssio.curl(f'https://archive.stsci.edu/cgi-bin/dss_search?v=poss1_red&r={tra:.5f}&d={tde:.5f}&e=J2000&h=60&w=60&f=fits&c=none',fn)
    if f is None: print('dss/fits fail',i,j,flush=True); nfail+=1; continue
    meta=dict(region=h.get('REGION'),date=h.get('DATE-OBS'),exp=h.get('EXPOSURE'),plate=h.get('PLATEID'),label=h.get('PLTLABEL'),
              tra=tra,tde=tde,shape=im.shape)
    if h.get('REGION')!=xe:
        np.savez(out,meta=json.dumps(meta),skip=1); print('other plate',i,j,h.get('REGION'),flush=True); continue
    d=dssio.detect(im)
    ra,dec,c,(xmm,ymm)=dssio.platepos(h,d['x'],d['y'])
    # footprint of this tile: sky positions of a coarse pixel grid (for area/coverage bookkeeping), nonzero data only
    gy,gx=np.mgrid[16:im.shape[0]:32,16:im.shape[1]:32]; good=im[gy,gx]>0
    gra,gde,_,_=dssio.platepos(h,gx[good].astype(float),gy[good].astype(float))
    G=dssio.vizier_box('I/355/gaiadr3','RA_ICRS,DE_ICRS,Gmag',tra,tde,64,f'{DL}/g.tsv')
    P=dssio.vizier_box('II/349/ps1','RAJ2000,DEJ2000',tra,tde,64,f'{DL}/p.tsv')
    if G is None or P is None: print('cat fail',i,j,flush=True); nfail+=1; continue
    gl=[l.rstrip('\n').split('\t') for l in open(f'{DL}/g.tsv') if not l.startswith('#') and l.strip()][3:]
    gm=np.array([float(r[2]) if len(r)>2 and r[2].strip() else 99. for r in gl if len(r)>=2 and r[0].strip() and r[1].strip()])
    U=xyz(ra,dec)
    sg=np.degrees(cKDTree(xyz(*G.T)).query(U)[0])*3600 if len(G) else np.full(len(ra),999.)
    sp=np.degrees(cKDTree(xyz(*P.T)).query(U)[0])*3600 if len(P) else np.full(len(ra),999.)
    # distance to bright Gaia stars, scaled radius
    br=gm<14
    if br.sum():
        Tb=cKDTree(xyz(*G[br].T)); dd,ii=Tb.query(U,k=min(5,br.sum()))
        dd=np.atleast_2d(dd.T).T if dd.ndim==1 else dd; ii=ii if ii.ndim>1 else ii[:,None]; dd=dd if dd.ndim>1 else dd[:,None]
        rad=np.clip(20+12*(14-gm[br][ii]),20,240)  # arcsec mask radius
        bright=np.any(np.degrees(dd)*3600<rad,axis=1)
    else: bright=np.zeros(len(ra),bool)
    # isolation: number of other detections (any kind) within 10 arcsec, computed before trimming
    nn10=np.array([len(v)-1 for v in cKDTree(U).query_ball_point(U,np.radians(10/3600))])
    keep=(sg>5)&(sp>5)   # trim: keep only catalogue-unmatched rows (stars dropped to save disk)
    edge=np.minimum.reduce([d['x'],d['y'],im.shape[1]-1-d['x'],im.shape[0]-1-d['y']])
    meta['ndet']=int(len(ra))
    np.savez(out,meta=json.dumps(meta),skip=0,ra=ra[keep],dec=dec[keep],sg=sg[keep],sp=sp[keep],bright=bright[keep],
             edge=edge[keep],nn10=nn10[keep],gra=gra.astype(np.float32),gde=gde.astype(np.float32),**{k:d[k][keep] for k in d})
    print('tile',i,j,len(ra),'unmatched',int(((sg>5)&(sp>5)).sum()),time.strftime('%H:%M:%S'),flush=True)
os.system(f'rm -rf {DL}')
if nfail: print('INCOMPLETE',xe,nfail); sys.exit(1)
open(f'{W}/DONE','w').write(time.strftime('%FT%TZ'))
print('DONE',xe)
