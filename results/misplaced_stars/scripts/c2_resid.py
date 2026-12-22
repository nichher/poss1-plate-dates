"""Step 3: residuals (Gaia at epoch minus position) of DSS detections, with three versions of the header solution. c2_resid.py PLATE"""
import sys;sys.path.insert(0,'WORKDIR/scripts');sys.path.insert(1,'REPO/scripts')
from lib import *; import requests,io; from astropy.io import fits; from common import platepos,C2R
p=sys.argv[1]; D=pd.read_pickle(W+f'dss/{p}_det.pkl').reset_index(drop=True); h=fits.Header.fromstring(open(W+f'dss/{p}.hdr').read(),sep='\n'); P=pd.read_csv('DATA/vasco/plates.csv').set_index('name').loc[p]; yr=float(P.tmid_iso[:4])+.86
def gaia():
    f=W+f'dss/{p}_gaia.pkl'
    if not os.path.exists(f):
        o=[]
        for i in range(0,len(D),1500):
            d=D.iloc[i:i+1500]; v='<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t"><FIELD name="id" datatype="long"/><FIELD name="ra" datatype="double"/><FIELD name="de" datatype="double"/><DATA><TABLEDATA>'+''.join(f'<TR><TD>{a}</TD><TD>{b}</TD><TD>{c}</TD></TR>' for a,b,c in zip(d.index,d.ra,d.de))+'</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
            q="SELECT u.id AS id,g.ra AS ra,g.dec AS de,g.pmra AS pmra,g.pmdec AS pmde,g.phot_g_mean_mag AS g FROM tap_upload.t AS u JOIN gaia.dr3lite AS g ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',u.ra,u.de,30/3600.))"
            r=requests.post('https://dc.g-vo.org/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC='2000000',UPLOAD='t,param:t',QUERY=q),files=dict(t=('t.vot',v,'application/x-votable+xml')),timeout=300); r.raise_for_status(); o.append(pd.read_csv(io.StringIO(r.text)))
        pd.concat(o).to_pickle(f)
    return pd.read_pickle(f)
G=gaia(); G=G[G.g<19].fillna(0); dt=yr-2016
def off(ra,de):
    d0=de[G.id.values]; y=(G.de.values-d0)*3600+G.pmde.values*dt/1e3; x=((G.ra.values-ra[G.id.values]+180)%360-180)*3600*np.cos(np.radians(d0))+G.pmra.values*dt/1e3; return x,y
def sol(mode):
    H=dict(h); H={k:v for k,v in h.items()}; H['CNPIX1']=H['CNPIX2']=0
    if mode=='AMDRE':
        for i in range(1,14):
            for c in 'XY': H[f'AMD{c}{i}']=h[f'AMDRE{c}{i}']
    if mode=='nocubic':
        for i in range(8,14):
            for c in 'XY': H[f'AMD{c}{i}']=0.
    return platepos(H,D.px.values,D.py.values)
print(p,'AMDX',[f"{h[f'AMDX{i}']:.4g}" for i in range(1,12)],'AMDY',[f"{h[f'AMDY{i}']:.4g}" for i in range(1,12)])
x0,y0=tan(D.ra.values,D.de.values,P.ra0,P.de0)
for m in ('header','AMDRE','nocubic'):
    ra,de=sol(m); x,y=off(ra,de); cell=D.gx.round(2).astype(str)+'_'+D.gy.round(2).astype(str); c=cell.values[G.id.values]; o=[]
    for k in np.unique(c):
        q=c==k; X,Y=x[q],y[q]; w=np.hypot(X,Y)<28; X,Y=X[w],Y[w]
        if len(X)<8: continue
        d=np.hypot(X[:,None]-X,Y[:,None]-Y)<1.; j=d.sum(1).argmax(); s=d[j]; o.append((*map(float,k.split('_')),np.median(X[s]),np.median(Y[s]),s.sum(),(cell==k).sum()))
    o=pd.DataFrame(o,columns=['gx','gy','sx','sy','k','n']); o['s']=np.hypot(o.sx,o.sy); o.to_csv(W+f'dss/{p}_{m}.csv',index=False)
    print(m,'median shift %.2f, 90%% %.2f, max %.2f'%tuple(o.s.quantile([.5,.9,1])))
    if m=='header': print(o.pivot(index='gy',columns='gx',values='s').iloc[::-1].round(1).to_string())
    if m=='header': print(o.pivot(index='gy',columns='gx',values='sx').iloc[::-1].round(1).to_string()); print(o.pivot(index='gy',columns='gx',values='sy').iloc[::-1].round(1).to_string())
