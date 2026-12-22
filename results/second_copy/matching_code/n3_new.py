"""own new red list (S/N>=30 clean list, plates Dec > -20): fraction with a scan-B counterpart. Control: moving Gaia stars extracted on the same plates by the same code."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; from s2_marks import SH
from s9_local import local
N=pd.read_csv(W+'new_plates.csv').set_index('plate'); X=pd.read_csv(W+'new_marks.csv.gz'); o=[]
for n,m in X.groupby('name'):
    if not os.path.exists(f'{W}Bnew/{n}.npz'): continue
    z=np.load(f'{W}Bnew/{n}.npz'); 
    if len(z['pos'])<20: print(n,'no B'); continue
    b=pd.DataFrame(z['v'],columns='R area aI bI cls n01 blend qual'.split()); bx=np.stack(tan(*z['pos'].T,N.ra0[n],N.de0[n]),1); T=cKDTree(bx); p=np.stack(tan(m.ra.values,m.dec.values,N.ra0[n],N.de0[n]),1); of,v=local(p,T,bx); d,j=T.query(p+of); m=m.copy(); m['d']=d; m['bR']=b.R.values[j]; m['off']=np.hypot(*of.T); m['ch']=np.mean([T.query(p+of+np.array(s))[0]<1.5 for s in SH],0); m['nb80']=np.array([len(q) for q in T.query_ball_point(p+of,75)]); m['side']=abs(p).max(1)/3600; o.append(m)
r=pd.concat(o); r.to_pickle(W+'new_match.pkl'); r['c']=r.d<1.5; print('rows with no scan-B detection of the plate within 75" (scan B does not cover): clean',(r[r.clean30].nb80==0).mean().round(3),'stars',(r[r.star].nb80==0).mean().round(3)); r=r[r.nb80>=3]; rng=np.random.default_rng(2)
def est(g):
    t=g.groupby('name').agg(n=('c','size'),c=('c','sum'),h=('ch','sum')).values.astype(float); f=lambda t:(t[:,1].sum()-t[:,2].sum())/(t[:,0].sum()-t[:,2].sum()); b=[f(t[rng.integers(0,len(t),len(t))]) for _ in range(1000)]; return f"n={len(g)} plates {len(t)} raw {g.c.mean():.3f} corrected {f(t):.3f} ({np.percentile(b,2.5):.3f}-{np.percentile(b,97.5):.3f}) within 5arcsec {(g.d<5).mean():.3f}"
print('clean S/N>=30, no star:',est(r[r.clean30&~r.star])); print('clean S/N>=15:',est(r[r.clean15&~r.star])); print('moving stars S/N>=30:',est(r[r.star&(r.snr>=30)])); print('moving stars S/N 15-30:',est(r[r.star&(r.snr>=15)&(r.snr<30)]))
u=r[r.clean30&~r.star]
for i,g in u.groupby(pd.qcut(u.snr,4)): print('S/N',i,est(g))
for i,g in u.groupby(pd.qcut(u.fwhm,3)): print('fwhm',i,est(g))
