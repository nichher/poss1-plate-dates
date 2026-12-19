# Trim old full tiles to unmatched rows (+nn10), filtering wise_/ref_ sidecars with the same mask. Idempotent.
import glob, json, numpy as np, os, sys
sys.path.insert(0,'./work_belt/scripts')
from geogeom import uv
from scipy.spatial import cKDTree
n=0
for f in sorted(glob.glob('./work_belt/work/*/tile_*.npz')):
    z=np.load(f,allow_pickle=True); D={k:z[k] for k in z.files}
    if int(D['skip']) or 'nn10' in D: continue
    U=uv(D['ra'],D['dec']); nn=np.array([len(v)-1 for v in cKDTree(U).query_ball_point(U,np.radians(10/3600))])
    keep=(D['sg']>5)&(D['sp']>5); m=json.loads(str(D['meta'])); m['ndet']=int(len(keep))
    N=len(keep); out={}
    for k,v in D.items():
        if k in ('meta','skip','gra','gde'): out[k]=v
        elif hasattr(v,'shape') and v.shape[:1]==(N,): out[k]=v[keep]
        else: out[k]=v
    out['meta']=json.dumps(m); out['nn10']=nn[keep]
    for side,key in (('wise_','sw'),('ref_','sb')):
        sf=f.replace('tile_',side)
        if os.path.exists(sf):
            s=np.load(sf,allow_pickle=True); S={k:s[k] for k in s.files}; S[key]=S[key][keep]; np.savez(sf+'.tmp.npz',**S); os.replace(sf+'.tmp.npz',sf)
    np.savez(f+'.tmp.npz',**out); os.replace(f+'.tmp.npz',f); n+=1
print('trimmed',n)
