"""Step 3: DSS1-red cutouts on a grid over a plate; detections with the DSS header plate solution. c1_dss.py PLATE n"""
import sys;sys.path.insert(0,'WORKDIR/scripts');sys.path.insert(1,'REPO/scripts')
import numpy as np,requests,io,os,time,pandas as pd
from astropy.io import fits
from common import platepos,detect
W='WORKDIR/work/dss/'; os.makedirs(W,exist_ok=True)
def get(ra,de,size,v='poss1_red',tries=4):
    f=f'{W}{v}_{ra:.5f}_{de:+.5f}_{size}.fits'
    if not os.path.exists(f):
        for k in range(tries):
            try:
                r=requests.get('https://archive.stsci.edu/cgi-bin/dss_search',params=dict(v=v,r=f'{ra:.6f}',d=f'{de:.6f}',e='J2000',h=size,w=size,f='fits',c='none',fov='NONE',v3=''),timeout=120,headers={'User-Agent':'poss1-plate-dates/1.0 (research reproduction script)'}); r.raise_for_status(); fits.open(io.BytesIO(r.content))[0].header; open(f,'wb').write(r.content); break
            except Exception as e: err=e; time.sleep(5*(k+1))
        else: raise RuntimeError(repr(err))
    h=fits.open(f)[0]; return h.data.astype(float),h.header
if __name__=='__main__':
    p=sys.argv[1]; n=int(sys.argv[2]); P=pd.read_csv('DATA/vasco/plates.csv').set_index('name').loc[p]; g=np.linspace(-2.9,2.9,n); out=[]
    for a in g:
        for b in g:
            de=P.de0+b; ra=(P.ra0+a/np.cos(np.radians(de)))%360
            try: im,h=get(ra,de,12); [os.remove(q) for q in __import__('glob').glob(W+'poss1_red_*_12.fits')]
            except Exception as e: print(ra,de,repr(e)[:100],flush=True); continue
            if h.get('REGION','').strip()!=p: print(round(a,2),round(b,2),'plate',h.get('REGION'),flush=True); continue
            d=detect(im,5.,8); ok=(d['npix']<150)&(d['x']>8)&(d['y']>8)&(d['x']<im.shape[1]-8)&(d['y']<im.shape[0]-8); r,e=platepos(h,d['x'][ok],d['y'][ok]); out.append(pd.DataFrame(dict(gx=a,gy=b,ra=r,de=e,flux=d['flux'][ok],npix=d['npix'][ok],px=d['x'][ok]+h['CNPIX1'],py=d['y'][ok]+h['CNPIX2'])))
            if len(out)==1: open(W+p+'.hdr','w').write(h.tostring(sep='\n'))
    pd.concat(out).to_pickle(W+f'{p}_det.pkl'); print(p,len(out),'cutouts',sum(map(len,out)),'detections')
