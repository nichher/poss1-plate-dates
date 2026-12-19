# DSS plate-solution (AMD polynomial) pixel->sky, simple source detection, catalog queries.
import numpy as np, io, time, subprocess, os
from scipy import ndimage as ndi
C2R=206264.8062470964
def platepos(h, x, y):
    """x,y: 0-based numpy pixel coords -> (ra,dec) deg, following WCSTools platepos.c (1-based pixels there)."""
    a=[h.get(f'AMDX{i}',0.0) for i in range(1,14)]; b=[h.get(f'AMDY{i}',0.0) for i in range(1,14)]
    ra0=15*(h['PLTRAH']+h['PLTRAM']/60+h['PLTRAS']/3600)
    d0=h['PLTDECD']+h['PLTDECM']/60+h['PLTDECS']/3600; d0=-d0 if h['PLTDECSN'].strip()=='-' else d0
    xp=x+1+h['CNPIX1']-1.0+0.5; yp=y+1+h['CNPIX2']-1.0+0.5
    xmm=(h['PPO3']-xp*h['XPIXELSZ'])/1000.0; ymm=(yp*h['YPIXELSZ']-h['PPO6'])/1000.0
    x2,y2=xmm*xmm,ymm*ymm; r2=x2+y2
    xi=(a[0]*xmm+a[1]*ymm+a[2]+a[3]*x2+a[4]*xmm*ymm+a[5]*y2+a[6]*r2+a[7]*xmm*x2+a[8]*x2*ymm+a[9]*xmm*y2+a[10]*ymm*y2+a[11]*xmm*r2+a[12]*xmm*r2*r2)
    eta=(b[0]*ymm+b[1]*xmm+b[2]+b[3]*y2+b[4]*xmm*ymm+b[5]*x2+b[6]*r2+b[7]*ymm*y2+b[8]*xmm*y2+b[9]*x2*ymm+b[10]*xmm*x2+b[11]*ymm*r2+b[12]*ymm*r2*r2)
    xir,etar=xi/C2R,eta/C2R; dec0=np.radians(d0); ct=np.tan(dec0); cc=np.cos(dec0)
    raoff=np.arctan2(xir/cc,1.0-etar*ct)
    ra=(np.degrees(raoff)+ra0)%360
    dec=np.degrees(np.arctan(np.cos(raoff)*((etar+ct)/(1.0-etar*ct))))
    return ra,dec,(ra0,d0),(xmm,ymm)
def detect(img, nsig=4.0, minpix=5):
    """Return dict arrays of detections. img: DSS (photographic density units; brighter=higher)."""
    im=img.astype(np.float32)
    # background: median on 16x-binned image, upsampled
    f=16; H,W=im.shape; hh,ww=H//f*f,W//f*f
    sm=np.median(im[:hh,:ww].reshape(hh//f,f,ww//f,f).transpose(0,2,1,3).reshape(hh//f,ww//f,f*f),axis=2)
    sm=ndi.median_filter(sm,size=5)
    bg=ndi.zoom(sm,(H/sm.shape[0],W/sm.shape[1]),order=1)[:H,:W]
    r=im-bg
    mad=np.median(np.abs(r-np.median(r)))*1.4826
    sm_r=ndi.gaussian_filter(r,1.0)
    smad=np.median(np.abs(sm_r))*1.4826
    m=sm_r>nsig*smad
    lab,n=ndi.label(m)
    if n==0: return None
    idx=np.arange(1,n+1)
    npix=ndi.sum(m,lab,idx)
    w=np.clip(r,0,None)
    s=ndi.sum(w,lab,idx); s[s<=0]=1e-9
    yy,xx=np.indices(r.shape)
    cx=ndi.sum(w*xx,lab,idx)/s; cy=ndi.sum(w*yy,lab,idx)/s
    xx2=ndi.sum(w*xx*xx,lab,idx)/s-cx**2; yy2=ndi.sum(w*yy*yy,lab,idx)/s-cy**2; xy=ndi.sum(w*xx*yy,lab,idx)/s-cx*cy
    tr=xx2+yy2; det=np.sqrt(np.clip(((xx2-yy2)/2)**2+xy**2,0,None))
    l1=np.clip(tr/2+det,1e-6,None); l2=np.clip(tr/2-det,1e-6,None)
    peak=ndi.maximum(r,lab,idx)
    ok=npix>=minpix
    return dict(x=cx[ok],y=cy[ok],npix=npix[ok],flux=s[ok],peak=peak[ok],fwhm=(2.3548*np.sqrt((l1+l2)/2))[ok],
                elong=np.sqrt(l1/l2)[ok],theta=(0.5*np.degrees(np.arctan2(2*xy,xx2-yy2)))[ok],noise=np.full(ok.sum(),smad))
def curl(url,out,tries=4,maxt=150):
    for k in range(tries):
        r=subprocess.run(['curl','-sL','--max-time',str(maxt),url,'-o',out])
        if r.returncode==0 and os.path.exists(out) and os.path.getsize(out)>2000: return True
        time.sleep(5*(k+1))
    return False
def vizier_box(src,cols,ra,dec,bm,out):
    url=(f'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={src}&-c.ra={ra:.6f}&-c.dec={dec:.6f}&-c.bm={bm:.2f}'
         f'&-out={cols}&-out.max=unlimited')
    ok=curl(url,out,maxt=170)
    if not ok: return None
    rows=[l.split('\t') for l in open(out) if not l.startswith('#') and l.strip()]
    rows=rows[3:]
    a=np.array([[float(r[0]),float(r[1])] for r in rows if len(r)>=2 and r[0].strip() and r[1].strip()])
    return a.reshape(-1,2)
