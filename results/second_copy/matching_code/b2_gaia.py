"""Gaia DR3 G<19.5 stars around each plate from VizieR (one cone per plate), ra dec pmra pmdec G ruwe."""
import requests,time,os,sys,pandas as pd,numpy as np
W='/home/claude/vasco/copies/work/'; P=pd.read_csv('/home/claude/vasco/plates.csv').set_index('name')
from concurrent.futures import ThreadPoolExecutor
def go(p):
    f=f'{W}gaia/{p}.npz'
    if os.path.exists(f): return
    for k in range(3):
        t=time.time()
        try:
            r=requests.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",params={"-source":"I/355/gaiadr3","-c.ra":f"{P.ra0[p]:.5f}","-c.dec":f"{P.de0[p]:.5f}","-c.rd":"4.4","-out":"RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,RUWE","-out.max":"unlimited","Gmag":"<19.5"},timeout=500)
            L=[l.split('\t') for l in r.text.splitlines() if l and l[0]!='#'][3:]; a=np.array([[float(v) if v.strip() else 0. for v in l] for l in L if len(l)==6]); assert len(a)>5000
            np.savez_compressed(f,a=a[:,:2],b=a[:,2:].astype('f4')); print(p,len(a),round(time.time()-t),flush=True); return
        except Exception as e: print(p,repr(e)[:100],round(time.time()-t),flush=True)
with ThreadPoolExecutor(2) as ex: list(ex.map(go,sys.argv[1:]))
