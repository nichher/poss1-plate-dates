import sys,re;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
import sss,forced,io,gzip,numpy as np
from astropy.io import fits
L=[l.split() for l in open('/tmp/hb/v.txt') if re.match(r'\s+\d\*?\s+212\.9',l)]; print(len(L))
h,b=sss.cat(212.95,26.83,14,True); t=fits.open(io.BytesIO(gzip.decompress(b)))[1].data; k=t['FIELD']==70; print(dict(zip(*[q.tolist() for q in np.unique(t['FIELD'],return_counts=True)]))); t=t[k]; rng=np.random.default_rng(0); off=[]
for l in L:
    ra,de=float(l[1].strip('*')),float(l[2].strip('*')); dx=(t['RA']-ra)*3600*np.cos(np.radians(de)); dy=(t['DEC']-de)*3600; i=np.hypot(dx,dy).argmin(); e,im,w,_=forced.cut(ra,de,2,True); x,y=map(float,w.wcs_world2pix(ra,de,0)); m=forced.measure(im,x,y,rng); print(l[0],ra,de,'cat dist',round(float(np.hypot(dx,dy)[i]),2),round(float(dx[i]),2),round(float(dy[i]),2),'R',t['R_1'][i],'| plate',e,'pixel S/N',round(float(m['sn']),1))
