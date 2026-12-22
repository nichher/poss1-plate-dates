"""ESO and STScI DSS1-red header of every plate at its centre (1 arcmin cutout). Cached; 2 at a time. c5_eso.py [plates]"""
import sys;sys.path.insert(0,'WORKDIR/scripts')
from lib import *; import requests,io,time; from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
P=pd.read_csv('DATA/vasco/plates.csv').set_index('name'); H=W+'hdr/'; os.makedirs(H,exist_ok=True); UA={'User-Agent':'poss1-plate-dates/1.0 (research reproduction script)'}
def sx(v,ra): 
    s='-' if v<0 else '+'; v=abs(v)/(15 if ra else 1); n=round(v*360000); return ('' if ra else s)+'%02d %02d %05.2f'%(n//360000,n//6000%60,n%6000/100)
def go(a):
    p,srv=a; f=f'{H}{srv}_{p}.hdr'
    if os.path.exists(f): return
    for da,dd in ((0,0),(1.2,0),(-1.2,0),(0,1.2),(0,-1.2),(1.5,1.5),(-1.5,-1.5),(1.5,-1.5),(-1.5,1.5)):
        de=P.de0[p]+dd; ra=(P.ra0[p]+da/np.cos(np.radians(de)))%360
        for k in range(3):
            try:
                if srv=='eso': r=requests.get('https://archive.eso.org/dss/dss/image',params={'ra':sx(ra,1),'dec':sx(de,0),'equinox':'J2000','name':'','x':1.5,'y':1.5,'Sky-Survey':'DSS1','mime-type':'download-fits','statsmode':'WEBFORM'},timeout=60,headers=UA)
                else: r=requests.get('https://archive.stsci.edu/cgi-bin/dss_search',params=dict(v='poss1_red',r=f'{ra:.6f}',d=f'{de:.6f}',e='J2000',h=1.5,w=1.5,f='fits',c='none'),timeout=60,headers=UA)
                r.raise_for_status(); h=fits.open(io.BytesIO(r.content))[0].header; break
            except Exception as e: h=None; time.sleep(3*(k+1))
        if h is not None and str(h.get('REGION')).strip()==p: open(f,'w').write(h.tostring(sep='\n')); return
    print('no header',p,srv,None if h is None else h.get('REGION'),flush=True)
if __name__=='__main__':
    L=sys.argv[1:] or list(P.index); t=time.time()
    def ln(s):
        for p in L: go((p,s))
    with ThreadPoolExecutor(2) as ex: list(ex.map(ln,('eso','stsci')))
    print('done',len(L),round(time.time()-t),'s')
