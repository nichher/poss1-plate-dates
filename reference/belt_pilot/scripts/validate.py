# Compare our extraction with the SVO/VASCO transient list on SVO plates (XE615, XE622).
import sys, numpy as np, pandas as pd
sys.path.insert(0,'./work_belt/scripts')
import analyze_lib as A
from scipy.spatial import cKDTree
from geogeom import uv
T=pd.read_csv('./work/data/transients.txt').rename(columns={'#RA':'ra','DEC':'dec'})
for xe in sys.argv[1:]:
    X,F,metas=A.load_plate(xe)
    t=T[T.name==xe]
    # restrict SVO list to area covered by our tiles (footprint within 0.06 deg)
    cov=cKDTree(uv(F[:,0],F[:,1])).query(uv(t.ra.values,t.dec.values))[0]<np.radians(0.06)
    t=t[cov]
    d,i=cKDTree(uv(X.ra.values,X.dec.values)).query(uv(t.ra.values,t.dec.values)); d=np.degrees(d)*3600
    rec=d<3
    sel=A.select(X,True).values; lo=A.select(X,False).values
    print(xe,'SVO transients in our footprint:',len(t),'| any detection within 3":',rec.sum(),
          '| pass our loose cut:',(rec&lo[i]).sum(),'| pass strict:',(rec&sel[i]).sum())
    # density comparison in dec>-3.15 region
    m=X.dec.values>-3.15
    print('   our strict candidates (dec>-3.15):',int((sel&m).sum()),' loose:',int((lo&m).sum()),' SVO:',len(t[t.dec>-3.15]))
    j=i[rec]; Y=X.iloc[j]
    print('   recovered SVO objects: sg>5',(Y.sg>5).mean().round(2),'sp>5',(Y.sp>5).mean().round(2),'bright',Y.bright.mean().round(2),
          'fwhm med',Y.fwhm.median().round(2),'elong med',Y.elong.median().round(2),'snr med',(Y.peak/Y.noise).median().round(1))
