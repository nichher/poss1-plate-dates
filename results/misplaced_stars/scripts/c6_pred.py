import sys;sys.path.insert(0,'WORKDIR/scripts');sys.path.insert(1,'REPO/scripts')
from lib import *; from astropy.io import fits; from common import platepos
def hd(srv,p): h=fits.Header.fromstring(open(W+f'hdr/{srv}_{p}.hdr').read(),sep='\n'); return {k:h[k] for k in h if k!='COMMENT' and k!='HISTORY'}
def field(p,n=15):
    """STScI-solution minus ESO-solution position (arcsec) of the same pixel over the plate; what a list made with the ESO solution would show as star minus list, if the STScI one is right"""
    e,s=hd('eso',p),hd('stsci',p); d=s['XPIXELS']; g=np.linspace(400,d-400,n); X,Y=np.meshgrid(g,g); q=[]
    for h in (e,s): h=dict(h); h['CNPIX1']=h['CNPIX2']=0; q.append(platepos(h,X.ravel(),Y.ravel()))
    (ra1,de1),(ra2,de2)=q; return ra1,de1,((ra2-ra1+180)%360-180)*3600*np.cos(np.radians(de1)),(de2-de1)*3600
if __name__=='__main__':
    for p in sys.argv[1:]:
        ra,de,x,y=field(p); s=np.hypot(x,y); print(p,'ESO vs STScI: median %.2f 95%% %.2f max %.2f | share of plate > 5": %.2f'%(np.median(s),np.quantile(s,.95),s.max(),(s>5).mean()),hd('eso',p)['DATE-OBS'],hd('stsci',p)['DATE-OBS'])
