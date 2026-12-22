"""Second code path, written separately from lib/s2/s9: astropy sky offsets; mark-detection pairs within 15" kept when >=4 pairs from OTHER marks lie within 0.4 deg and 0.8" of the same displacement; offset of a mark = median of the 12 nearest kept pairs of other marks. Null: random shift 30-60", whole procedure repeated."""
import glob,json,numpy as np,pandas as pd,os
from astropy.coordinates import SkyCoord,search_around_sky; import astropy.units as u; from scipy.spatial import cKDTree
R='/home/claude/vasco/copies/work/'
L=pd.read_csv('/home/claude/vasco/objects.csv.gz',usecols=['id','name','ra','dec','set']); L=L[L.set=='T']
def run(m,b):
    n=len(m); i,j,_,_=search_around_sky(m,b,15*u.arcsec); ox=np.zeros(n);oy=np.zeros(n)
    if len(i)>5:
        dx,dy=[v.arcsec for v in m[i].spherical_offsets_to(b[j])]; xyz=m.cartesian.xyz.value.T; s=np.radians(.4)
        F=np.c_[xyz[i]/s,dx/.8,dy/.8]; Q=cKDTree(F).query_ball_point(F,1.); keep=np.array([len(set(i[q])-{i[k]})>=4 for k,q in enumerate(Q)])
        if keep.sum()>=6:
            ik,X,Y=i[keep],dx[keep],dy[keep]; dd,nn=cKDTree(xyz[ik]).query(xyz,k=min(40,len(ik)))
            for a in range(n):
                q=nn[a][(ik[nn[a]]!=a)][:12]
                if len(q)<3: continue
                mx,my=np.median(X[q]),np.median(Y[q]); g=np.hypot(X[q]-mx,Y[q]-my)<1.5; ox[a],oy[a]=(np.median(X[q][g]),np.median(Y[q][g])) if g.sum()>=3 else (mx,my)
    c=m.spherical_offsets_by(ox*u.arcsec,oy*u.arcsec); return c.match_to_catalog_sky(b)[1].arcsec
if __name__=='__main__':
    F=R+'second2.csv'; out=[pd.read_csv(F)] if os.path.exists(F) else []; done=set(out[0].name) if out else set()
    for f in sorted(glob.glob(R+'Bnear/*.npz')):
        n=os.path.basename(f)[:-4]
        if n in done: continue
        rng=np.random.default_rng(int(n[2:])); z=np.load(f); b=SkyCoord(*z['pos'].T,unit='deg'); g=L[L.name==n]; m=SkyCoord(g.ra.values,g.dec.values,unit='deg'); r=rng.uniform(30,60,len(m)); t=rng.uniform(0,360,len(m))
        if len(b)<2: continue
        out.append(pd.DataFrame(dict(id=g.id,name=n,d=run(m,b),s=run(m.directional_offset_by(t*u.deg,r*u.arcsec),b))))
    r=pd.concat(out); r.to_csv(F,index=False,float_format='%.3f'); print('plates',r.name.nunique(),'marks',len(r),{q:(round((r.d<q).mean(),4),round((r.s<q).mean(),4)) for q in (1,1.5,2,2.5,3,5)})
