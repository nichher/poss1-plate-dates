"""Shift predicted from the two header solutions against star minus list, row by row (XE524 and others)"""
import sys;sys.path.insert(0,'WORKDIR/scripts')
from c6_pred import *; from scipy.interpolate import LinearNDInterpolator
P=pd.read_csv('DATA/vasco/plates.csv').set_index('name'); T=rows(); q=pairs(T)
for nm in sys.argv[1:]:
    ra,de,sx,sy=field(nm,41); u,v=tan(ra,de,P.ra0[nm],P.de0[nm]); I=LinearNDInterpolator(np.c_[u,v],np.c_[sx,sy]); d=T[(T.name==nm)&~T.moved]; x,y=tan(d.RA.values,d.DEC.values,P.ra0[nm],P.de0[nm]); pr=I(x,y)
    k=q[q.r.isin(d.index)]; l=pd.Series(np.arange(len(d)),index=d.index).reindex(k.r).values; r=np.hypot(k.x-pr[l,0],k.y-pr[l,1]).values; best=pd.Series(r).groupby(l).min().reindex(range(len(d))); s=np.hypot(*pr.T)
    ctl=[]
    for a in (90,180,270): c,t=np.cos(np.radians(a)),np.sin(np.radians(a)); rr=np.hypot(k.x-(pr[l,0]*c-pr[l,1]*t),k.y-(pr[l,0]*t+pr[l,1]*c)).values; ctl.append((pd.Series(rr).groupby(l).min()<1.5).sum())
    print(nm,'rows',len(d),'rows with predicted error >5":',(s>5).sum(),'>3":',(s>3).sum(),'| rows with a star within 1.5" of the predicted place: all',(best<1.5).sum(),', where predicted >4.5":',((best.values<1.5)&(s>4.5)).sum(),'| turned prediction',ctl,'| median residual of matches',round(best[best<1.5].median(),2))
