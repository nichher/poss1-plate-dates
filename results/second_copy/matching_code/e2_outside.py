"""Outside list: does the unconfirmed share change when plates are kept apart? Same-plate truth from Bext (any-quality SSS detections with FIELD), their rule from GAVO (R1 entry within 5"), plate of the R1 entry from objidr1>>32 = SSA plateID."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; from e1_gavo import D
PL=pd.read_csv(W+'ssa_plate_s5.csv').set_index('plateID').plateNum; MP=pd.read_csv('/home/claude/vasco/plates_matched.csv',skipinitialspace=True).set_index('name').POSS; o=[]
C=['R','area','cls','blend','qual','field']
for f in sorted(glob.glob(W+'gavo/*.csv')):
    n=os.path.basename(f)[:-4]
    if n not in P.index or not os.path.exists(f'{W}Bext/{n}.npz'): continue
    g=D[D.det_plate==n].copy(); 
    if not len(g): continue
    z=np.load(f'{W}Bext/{n}.npz'); E=int(z['E']); b=pd.DataFrame(z['v'],columns=C); bx=np.stack(tan(*z['pos'].T,P.ra0[n],P.de0[n]),1); p=np.stack(tan(g.ra.values,g.dec.values,P.ra0[n],P.de0[n]),1)
    own=(b.field==E).values; inf=np.full(len(p),np.inf); To=cKDTree(bx[own]) if own.any() else None; Tn=cKDTree(bx[~own]) if (~own).any() else None
    g['own']=To.query(p)[0] if To else inf; g['ownS']=To.query(p+[45,0])[0] if To else inf; g['nei']=Tn.query(p)[0] if Tn else inf; g['neiS']=Tn.query(p+[45,0])[0] if Tn else inf
    q=(b['qual']<2048).values&own; g['own_goodq']=cKDTree(bx[q]).query(p)[0] if q.any() else inf
    r=pd.read_csv(f)
    if len(r):
        r=r.merge(g[['rid','ra','dec']],on='rid',suffixes=('_s','')); r=r.rename(columns={'ra_s':'sra'}); r['sep']=np.hypot(((r.sra-r.ra+180)%360-180)*np.cos(np.radians(r.dec)),r.de-r.dec)*3600; r['r1']=r.o1.notna(); r['pl']=[PL.get(int(v)>>32,-1) if v==v else -2 for v in r.o1]
        r['same']=r.r1&(r.pl==E); a=r.groupby('rid').agg(r1=('r1','any'),r1same=('same','any')); g=g.merge(a,left_on='rid',right_index=True,how='left')
    else: g['r1']=False; g['r1same']=False
    g[['r1','r1same']]=g[['r1','r1same']].fillna(False).astype(bool); g['cov']=covered(n,g.ra.values,g.dec.values); g['rad']=np.hypot(*p.T)/3600; o.append(g)
d=pd.concat(o); d.to_pickle(W+'outside.pkl')
def line(nm,g): print(f"{nm:34s} n={len(g):6d} no R1 (their rule) {1-g.r1.mean():.3f} | no R1 from OWN plate {1-g.r1same.mean():.3f} | nothing on own plate, full detection list, 5arcsec {(g.own>=5).mean():.3f} (chance match {(g.ownS<5).mean():.3f}) 2.5 {(g.own>=2.5).mean():.3f} | own OR neighbour 5 {(np.minimum(g.own,g.nei)>=5).mean():.3f}")
print('plates',d.det_plate.nunique()); c=d[d['cov']]; line('all',c); line('primary',c[c.is_primary]); line('non-primary',c[~c.is_primary])
for a,b in ((0,1),(1,2),(2,2.75),(2.75,3.1),(3.1,5)): line(f'radius {a}-{b} deg',c[(c.rad>=a)&(c.rad<b)])
x=c[~c.r1]; print('of the rows WITHOUT R1:',len(x),'present on own plate in full detection list 2.5"',round((x.own<2.5).mean(),3),'chance',round((x.ownS<2.5).mean(),3)); y=c[c.r1]; print('of rows WITH R1:',len(y),'R1 from another plate',round(1-y.r1same.mean(),3),'; of those, nothing on own plate 2.5"',round((y[~y.r1same].own>=2.5).mean(),3))
