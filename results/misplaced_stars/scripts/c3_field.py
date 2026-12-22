"""Shape of the position error on XE524: matched stars, star minus list as a function of plate position; compared with header-solution variants."""
import sys;sys.path.insert(0,'/tmp');sys.path.insert(0,'WORKDIR/scripts')
from look import *
nm=sys.argv[1]; c=cells(nm,14); c=c[(c.k>=6)&(c.k>.3*c.n)&(np.hypot(c.sx,c.sy)<20)]; d=T[(T.name==nm)&~T.moved]; x,y=tan(d.RA.values,d.DEC.values,P.ra0[nm],P.de0[nm]); q=p[p.r.isin(d.index)]; loc=pd.Series(np.arange(len(d)),index=d.index).reindex(q.r).values
X,Y=x[loc],y[loc]; A=lambda x,y:np.c_[np.ones_like(x),x,y,x*(x*x+y*y),y*(x*x+y*y),x*x,x*y,y*y]
B2=[np.linalg.lstsq(A(c.gx.values,c.gy.values)*np.sqrt(c.k.values)[:,None],v*np.sqrt(c.k.values),rcond=None)[0] for v in (c.sx.values,c.sy.values)]
for it in range(15):
    px,py=A(X,Y)@B2[0],A(X,Y)@B2[1]; r=np.hypot(q.x-px,q.y-py).values; m=r<max(1.2,4-.3*it); B2=[np.linalg.lstsq(A(X[m],Y[m]),v[m],rcond=None)[0] for v in (q.x.values,q.y.values)]
print(nm,'rows',len(d),'pairs matched',m.sum(),'rows matched',len(set(q.r.values[m])),'rms',np.sqrt((r[m]**2).mean()/2).round(3)); print('terms 1,x,y,x r2,y r2,xx,xy,yy (arcsec, deg)'); print('dx',B2[0].round(3)); print('dy',B2[1].round(3))
print('full tan-minus-Schmidt cubic would be 1/3 rad^2 = %.3f arcsec/deg^3'%(np.radians(1)**3/3*206265))
s=np.hypot(q.x,q.y).values[m]; print('smallest star-list distances of matched rows',np.quantile(s,[0,.001,.01,.1,.5,.9,1]).round(2))
# is the listed position a constant-per-cutout error? residual structure
