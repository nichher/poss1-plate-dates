"""Did position errors >5" make the outside list fail its 5" match? Local offset (own-plate B detections, rmax 11") for every outside row; compare unconfirmed share before and after; per plate, and on the 17 bad plates."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; from s9_local import local; from e1_gavo import D
bad=pd.read_csv('/home/claude/vasco/badplates/misplaced_rows.csv').plate.unique(); d=pd.read_pickle(W+'outside.pkl'); o=[]
for n,g in d.groupby('det_plate'):
    z=np.load(f'{W}Bext/{n}.npz'); k=z['v'][:,5]==int(z['E']); 
    if k.sum()<5: continue
    bx=np.stack(tan(*z['pos'][k].T,P.ra0[n],P.de0[n]),1); T=cKDTree(bx); p=np.stack(tan(g.ra.values,g.dec.values,P.ra0[n],P.de0[n]),1); of,v=local(p,T,bx,rmax=11.); q=g.copy(); q['dl']=T.query(p+of)[0]; q['votes']=v; q['off']=np.hypot(*of.T); o.append(q)
r=pd.concat(o); r.to_pickle(W+'outside_shift.pkl'); r=r[r['cov']]
for nm,g in (('all',r),('17 bad plates',r[r.det_plate.isin(bad)]),('XE524',r[r.det_plate=='XE524']),('other plates',r[~r.det_plate.isin(bad)])):
    if len(g): print(nm,len(g),'plates',g.det_plate.nunique(),'| no R1',(~g.r1).mean().round(4),'| nothing on own plate 5"',(g.own>=5).mean().round(4),'2.5"',(g.own>=2.5).mean().round(4),'| after local shift 1.5"',(g.dl>=1.5).mean().round(4),'2.5"',(g.dl>=2.5).mean().round(4),'| rows with voted shift >3"',((g.off>3)&(g.votes>0)).sum(),'recovered by shift',((g.own>=5)&(g.dl<1.5)).sum())
p=r.groupby('det_plate').agg(n=('own','size'),un=('own',lambda v:(v>=5).mean()),un2=('dl',lambda v:(v>=2.5).mean()),off=('off','median')); print(p.sort_values('off').tail(5).round(2)); print('unconfirmed rows sit in: ',(p.n*p.un).sort_values(ascending=False).head(10).round().to_dict()); print('median plate unconfirmed',p.un.median().round(3))
