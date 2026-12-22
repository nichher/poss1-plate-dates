"""Full list: catalogue match with the marks-fit offset. Appends finished plates; -> work/full.pkl"""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; from s2_marks import one
from concurrent.futures import ProcessPoolExecutor
F=W+'full.pkl'; old=pd.read_pickle(F) if os.path.exists(F) else None; done=set(old.name) if old is not None else set()
M=pd.read_pickle(W+'marks_feat.pkl')[['id','name','ra','dec','obs_date','prob' if 0 else 'ml_probability','red_fits_snr','red_fits_fwhm','red_ellipticity','red_n_connected_px','red_aperture_flux','red_dist_to_edge_px','red_near_bright_star','has_red_fits']]
G={n:g for n,g in M.groupby('name')}
def f(n):
    m=one(n,G[n]); m['cov']=covered(n,m.ra.values+m.ox.values/3600/np.cos(np.radians(m.dec.values)),m.dec.values); return m
if __name__=='__main__':
    T=[n for n in G if n not in done and os.path.exists(f'{W}Bnear/{n}.npz')]; o=[old] if old is not None else []
    with ProcessPoolExecutor(1) as ex: o+=list(ex.map(f,T))
    r=pd.concat(o); r.to_pickle(F); print('plates',r.name.nunique(),'marks',len(r),'covered',r['cov'].mean().round(4)); mv=set(pd.read_csv('/home/claude/vasco/extra_plates/deliver/results/moving_stars/moved_stars.csv').id); r['moved']=r.id.isin(mv); u=r[r['cov']]
    for nm,g in (('all',u),('moved',u[u.moved]),('not moved',u[~u.moved])):
        print(nm,len(g),{q:round((g.d<q).mean(),4) for q in (1,1.5,2,2.5,3,4,5)},'chance fitted',{q:round(np.mean([(g[f's{k}']<q).mean() for k in range(8)]),4) for q in (1.5,2.5,5)},'unfitted',{q:round(np.mean([(g[f'u{k}']<q).mean() for k in range(8)]),4) for q in (1.5,2.5,5)})
    p=u[~u.moved].groupby('name').agg(n=('d','size'),f=('d',lambda v:(v<1.5).mean()),f5=('d',lambda v:(v<5).mean()),nfit=('nfit','first'),ox=('ox','median'),oy=('oy','median')); print(p.describe().round(3)); print(p.sort_values('f5').head(8).round(2))
