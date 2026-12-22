"""Full list: confirmed fraction (scan-B catalogue within r0 after local registration), chance-corrected, bootstrap over plates; split by brightness, edge, sharpness, probability, year; confirmed vs unconfirmed properties. NO umbra flag and NO nuclear dates are read."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *
L=pd.read_pickle(W+'local.pkl'); M=pd.read_pickle(W+'marks_feat.pkl').set_index('id').drop(columns=['name','ra','dec']); r=L.join(M,on='id'); mv=set(pd.read_csv('/home/claude/vasco/extra_plates/deliver/results/moving_stars/moved_stars.csv').id); r['moved']=r.id.isin(mv); BP='/home/claude/vasco/badplates/'; mp=pd.read_csv(BP+'misplaced_rows.csv').set_index('list_row_id'); sp=pd.read_csv(BP+'suspect_rows_no_star.csv'); r['misplaced']=r.id.isin(mp.index); r['suspect']=r.id.isin(sp.list_row_id); r['true']=~(r.moved|r.misplaced|r.suspect)
o=pd.read_csv(W+'marks.csv.gz').set_index('id'); r['ra'],r['dec']=o.ra.reindex(r.id).values,o.dec.reindex(r.id).values; r['cov']=np.concatenate([covered(n,g.ra.values,g.dec.values) for n,g in r.groupby('name',sort=False)]) if r.name.is_monotonic_increasing else True
nb=[]
for n,g in r.groupby('name',sort=False):
    b,_=loadB(n,'near'); nb.append(pd.Series([len(q) for q in cKDTree(b[['x','y']].values).query_ball_point(g[['x','y']].values,75)] if len(b) else [0]*len(g),index=g.id.values))
r['nb80']=pd.concat(nb).reindex(r.id).values; print('marks where scan B has no detection within 75 arcsec (not covered):',(r.nb80==0).sum(),r[r.nb80==0].name.value_counts().head(5).to_dict()); r['cov']=r['cov']&(r.nb80>0)
r['rad']=np.hypot(r.x,r.y)/3600; r['side']=np.maximum(abs(r.x),abs(r.y))/3600; r['year']=r.name.map(P.tmid_iso.str[:4].astype(int)); r['c']=r.dl<1.5; r['ch']=np.mean([r[f'e{s}']<1.5 for s in (0,3,5,6)],0)
S=pd.read_csv('/home/claude/vasco/extra_plates/svo_pm/other/vanish-possi.csv'); X=lambda a,b:np.c_[np.cos(np.radians(b))*np.cos(np.radians(a)),np.cos(np.radians(b))*np.sin(np.radians(a)),np.sin(np.radians(b))]
r['in5399']=cKDTree(X(S['#RA'].values,S.DEC.values)).query(X(r.ra.values,r.dec.values))[0]<np.radians(3/3600); r['prob']=pd.read_csv('/home/claude/vasco/extra_plates/belt_fix/repo/downloads/svo_full/vanish-bruehl26.csv').set_index('id').prob.reindex(r.id).values; r.to_pickle(W+'props.pkl')
rng=np.random.default_rng(1)
def est(g,B=1000):
    t=g.groupby('name').agg(n=('c','size'),c=('c','sum'),h=('ch','sum')).values.astype(float); f=lambda t:(t[:,1].sum()-t[:,2].sum())/(t[:,0].sum()-t[:,2].sum())
    b=[f(t[rng.integers(0,len(t),len(t))]) for _ in range(B)]; return f(t),*np.percentile(b,[2.5,97.5])
rows=[]
def out(nm,g):
    if len(g)<30: return
    f,a,b=est(g); rows.append((nm,len(g),g.name.nunique(),g.c.mean(),g.ch.mean(),f,a,b)); print(f'{nm:42s} n={len(g):6d} plates {g.name.nunique():4d} raw {g.c.mean():.3f} chance {g.ch.mean():.3f} corrected {f:.3f} ({a:.3f}-{b:.3f})')
a=r[r['cov']]; u=a[a['true']]; out('all rows',a); out('moved stars (control)',a[a.moved]); out('misplaced stars (control)',a[a.misplaced]); out('misplaced stars outside XE524',a[a.misplaced&(a.name!='XE524')]); out('suspect rows',a[a.suspect]); out('CLEAN LIST',u); out('CLEAN LIST without the 17 bad plates',u[~u.name.isin(mp.plate.unique())]); out('CLEAN LIST pilot plates only',u[u.name.isin(PILOT+['XE555','XE472'])]); out('same, median plate weight: random 1 per plate',u.groupby('name').sample(1,random_state=1)); out('Solano 5,399 list members',u[u.in5399]); out('not in the 5,399',u[~u.in5399])
for c,q in (('red_aperture_flux',10),('red_fits_snr',5),('red_fits_fwhm',5),('red_ellipticity',5),('red_n_connected_px',5),('prob',5)):
    k=pd.qcut(u[c],q,duplicates='drop')
    for i,g in u.groupby(k,observed=True): out(f'{c} {i}',g)
for a1,b1 in ((0,1),(1,2),(2,2.5),(2.5,2.8),(2.8,3.0),(3.0,3.4)): out(f'square distance from centre {a1}-{b1} deg',u[(u.side>=a1)&(u.side<b1)])
for y,g in u.groupby('year'): out(f'year {y}',g)
for c,g in u.groupby(u.red_near_bright_star): out(f'near bright star {c}',g)
u=u.assign(dens=u.groupby('name').id.transform('size'))
for i,g in u.groupby(pd.cut(u.dens,[0,50,100,200,400,2000])): out(f'marks on the plate {i}',g)
pd.DataFrame(rows,columns='sample n plates raw chance corrected lo hi'.split()).to_csv('/home/claude/vasco/copies/tables/fractions.csv',index=False,float_format='%.4f')
p=u.groupby('name').agg(n=('c','size'),nc=('c','sum')); p['nu']=p.n-p.nc; print('per plate: spearman confirmed vs unconfirmed counts',p[['nc','nu']].corr('spearman').iloc[0,1].round(2),'median conf',p.nc.median(),'median unconf',p.nu.median(),'log-scatter',np.log(p.nc.clip(1)).std().round(2),np.log(p.nu.clip(1)).std().round(2))
print(u.groupby('c')[['red_fits_snr','red_fits_fwhm','red_ellipticity','red_n_connected_px','red_aperture_flux','red_sharpness_2nd','red_symmetry_score','prob','side']].median().T.round(3))

# misplaced stars at their corrected positions, no registration fit at all
k=a[a.misplaced]; q=mp.loc[k.id]; d=[]
for n,g in k.groupby('name'):
    b,_=loadB(n,'near'); T=cKDTree(b[['x','y']].values); w=mp.loc[g.id]; p=np.stack(tan(w.corrected_ra_deg.values,w.corrected_dec_deg.values,P.ra0[n],P.de0[n]),1); d.append(np.c_[T.query(p)[0],T.query(p+[45,0])[0],T.query(g[['x','y']].values)[0]])
d=np.concatenate(d); print('misplaced stars: B image at the CORRECTED position <1.5"',(d[:,0]<1.5).mean().round(4),'shifted 45"',(d[:,1]<1.5).mean().round(4),'| at the LISTED position <1.5"',(d[:,2]<1.5).mean().round(4),'<5"',(d[:,2]<5).mean().round(4),'n',len(d))
