"""Positive control analysis: moving-star removal, aligned trains by orientation, trails by position angle, counts by umbra role."""
import glob,json,os,sys,io,time,numpy as np,pandas as pd,requests
from scipy.spatial import cKDTree
W='/home/claude/vasco/extra_plates/'; uv=lambda r,d:np.c_[np.cos(np.radians(d))*np.cos(np.radians(r)),np.cos(np.radians(d))*np.sin(np.radians(r)),np.sin(np.radians(d))]
def tanp(ra,dec,ra0,de0):
    a,d,a0,d0=map(np.radians,(ra,dec,ra0,de0)); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0); return np.degrees(np.cos(d)*np.sin(a-a0)/c),np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c)
f=W+'control/pm100.csv'
if not os.path.exists(f):
    q="SELECT ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE pm>100 AND phot_g_mean_mag<21 AND dec>-25 AND dec<20"
    j=requests.post("https://gea.esac.esa.int/tap-server/tap/async",data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",PHASE="RUN",MAXREC="3000000",QUERY=q),timeout=100).url
    while requests.get(j+"/phase").text not in("COMPLETED","ERROR"): time.sleep(5)
    open(f,'wb').write(requests.get(j+"/results/result",timeout=600).content)
G=pd.read_csv(f).values; C=pd.read_csv(W+'tables/control_plates.csv').set_index('region'); out=[]; trains=[]
def lines(x,y,lo,hi,tol=3.):
    """best line count for lines whose angle from E-W is in [lo,hi): x,y arcsec. Points closer than 60 arcsec to each other along the line count once."""
    n=len(x); best=0; b=None
    for i in range(n):
        dx,dy=x-x[i],y-y[i]; r=np.hypot(dx,dy); a=np.degrees(np.arctan2(dy,dx))%180; ok=(r>120)&(((a-lo)%180)<(hi-lo))
        for k in np.flatnonzero(ok&(np.arange(n)>i)):
            ux,uy=dx[k]/r[k],dy[k]/r[k]; m=np.abs(dx*uy-dy*ux)<tol; t=np.sort((dx*ux+dy*uy)[m]); c=1+(np.diff(t)>60).sum()
            if c>best: best=c; b=(i,k,a[k],m)
    return best,b
for p in C.index:
    fn=f'{W}control/c/{p}.csv.gz'
    if not os.path.exists(fn): continue
    J=json.load(open(fn.replace('.csv.gz','.json'))); X=pd.read_csv(fn); r=C.loc[p]; yr=float(r.date_obs[:4])+.5; dt=yr-2016; c=np.cos(np.radians(G[:,1]))
    X=X[np.degrees(cKDTree(uv(G[:,0]+G[:,2]*dt/3.6e6/c,G[:,1]+G[:,3]*dt/3.6e6)).query(uv(X.ra.values,X.dec.values))[0])*3600>5]
    x,y=tanp(X.ra.values,X.dec.values,r.ra0,r.de0); X['x'],X['y']=x*3600,y*3600; good=X[(X.level>=2)&(X.snr>=15)]
    pt=good[good.elong<1.3]; tr=good[(good.elong>2.5)&(good.npix>=10)]
    # celestial E-W of date on the plate is within ~0.3 deg of x-axis; orientation families of 20 deg
    L={a:lines(pt.x.values,pt.y.values,a-10,a+10) for a in range(0,180,20)} if len(pt)<900 else {}
    pa=np.degrees(np.arctan2(1,0)) if False else tr.theta.values%180
    out.append(dict(plate=p,role=r.role,year=int(yr),exp=r.exp,dec=round(r.de0,1),cov=round(J['coverage'],2),tiles_failed=len(J['fails']),points=len(pt),trails=len(tr),trails_EW=int((np.minimum(pa,180-pa)<10).sum()),trails_NS=int((np.abs(pa-90)<10).sum()),trails_other_per_20deg=round((np.minimum(pa,180-pa)>=10).sum()/8,1),EW_line=L[0][0] if L else -1,other_lines_max=max(v[0] for k,v in L.items() if k) if L else -1,other_lines_mean=round(np.mean([v[0] for k,v in L.items() if k]),1) if L else -1))
    if L and L[0][0]>=5: m=L[0][1][3]; trains.append(pt[m].assign(plate=p))
O=pd.DataFrame(out); print(O.to_string()); O.to_csv(W+'tables/control_result.csv',index=False)
if len(O): print(O.groupby('role')[['points','trails','trails_EW']].agg(['median','mean'])); print('trails E-W total',O.trails_EW.sum(),'N-S total',O.trails_NS.sum(),'expected from other angles',O.trails_other_per_20deg.sum(),'| E-W best line minus mean of others',(O.EW_line-O.other_lines_mean).round(1).tolist())
if trains: T=pd.concat(trains); print(T.to_string()[:3000]); T.to_csv(W+'tables/control_trains.csv',index=False)
