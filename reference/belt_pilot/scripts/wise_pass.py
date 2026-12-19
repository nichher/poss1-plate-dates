# Post-pass: AllWISE (II/328) nearest separation for Gaia/PS1-unmatched detections; sidecar wise_*.npz per tile.
import sys, glob, json, os, numpy as np
sys.path.insert(0,'./work_belt/scripts')
import dssio
from scipy.spatial import cKDTree
from geogeom import uv
G='./work/geo'
for xe in sys.argv[1:]:
    if not os.path.exists(f'{G}/work/{xe}/DONE'): continue
    tmp=f'{G}/dl/wise_{xe}'; os.makedirs(tmp,exist_ok=True)
    for f in sorted(glob.glob(f'{G}/work/{xe}/tile_*.npz')):
        o=f.replace('tile_','wise_')
        if os.path.exists(o): continue
        z=np.load(f,allow_pickle=True)
        if int(z['skip']): continue
        m=json.loads(str(z['meta']))
        W=dssio.vizier_box('II/328/allwise','RAJ2000,DEJ2000',m['tra'],m['tde'],64,f'{tmp}/w.tsv')
        if W is None: print('wise fail',f,flush=True); continue
        sw=np.degrees(cKDTree(uv(*W.T)).query(uv(z['ra'],z['dec']))[0])*3600 if len(W) else np.full(len(z['ra']),999.)
        np.savez(o,sw=sw); print(xe,os.path.basename(f),len(W),flush=True)
    os.system(f'rm -rf {tmp}')
