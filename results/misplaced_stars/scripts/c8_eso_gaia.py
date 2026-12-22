"""ESO header solution against Gaia: shift (star minus ESO position) in each DSS cell = STScI residual + (STScI minus ESO); compared with the shift of the misplaced rows nearest that cell"""
import sys;sys.path.insert(0,'WORKDIR/scripts')
from c6_pred import *; from scipy.spatial import cKDTree
P=pd.read_csv('DATA/vasco/plates.csv').set_index('name'); O=pd.read_pickle(W+'rows.pkl')
for p in sys.argv[1:]:
    c=pd.read_csv(W+f'dss/{p}_header.csv'); de=P.de0[p]+c.gy; ra=P.ra0[p]+c.gx/np.cos(np.radians(de)); a,d,x,y=field(p,61); t=cKDTree(np.c_[((a-P.ra0[p]+180)%360-180)*np.cos(np.radians(P.de0[p])),d]); i=t.query(np.c_[((ra-P.ra0[p]+180)%360-180)*np.cos(np.radians(P.de0[p])),de])[1]; c['ex'],c['ey']=c.sx+x[i],c.sy+y[i]
    m=O[(O.name==p)&O.mis]; t=cKDTree(np.c_[(m.RA-P.ra0[p]+180)%360-180,m.DEC]); r=t.query_ball_point(np.c_[ra-P.ra0[p],de],.25); q=[(g,e,len(k),ex,ey,m.sx.values[k].mean(),m.sy.values[k].mean()) for g,e,k,ex,ey in zip(c.gx,c.gy,r,c.ex,c.ey) if len(k)>2]
    s=np.hypot(c.ex,c.ey); print(p,'ESO solution vs Gaia: median %.1f, max %.1f; STScI: median %.1f max %.1f'%(s.median(),s.max(),c.s.median(),c.s.max())); print(pd.DataFrame(q,columns=['gx','gy','rows','eso_x','eso_y','list_x','list_y']).round(1).to_string(index=False))
