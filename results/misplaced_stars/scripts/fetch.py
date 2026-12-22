"""Gaia DR3 stars (G<20.5) within R arcsec of every list row, by TAP upload join in chunks of 1500 rows sorted by plate. Resumable."""
import sys,time,io,os,csv,gzip,requests,pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor
D='WORKDIR/work/'; R=45.; n=1500
S={'gavo':('https://dc.g-vo.org/tap/sync','gaia.dr3lite'),'esa':('https://gea.esac.esa.int/tap-server/tap/sync','gaiadr3.gaia_source')}
T=pd.read_csv('REPO/downloads/svo_full/vanish-bruehl26.csv'); T.columns=[c.lstrip('#') for c in T.columns]; T=T.sort_values(['name','DEC'],kind='stable')
def one(site,k):
    f=f'{D}g/{k:03d}.npz'
    if os.path.exists(f): return
    url,tab=S[site]; d=T.iloc[k*n:(k+1)*n]
    v='<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="t"><FIELD name="id" datatype="long"/><FIELD name="ra" datatype="double"/><FIELD name="de" datatype="double"/><DATA><TABLEDATA>'+''.join(f'<TR><TD>{a}</TD><TD>{b}</TD><TD>{c}</TD></TR>' for a,b,c in zip(d.id,d.RA,d.DEC))+'</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
    q=f"SELECT u.id AS id,g.source_id AS sid,g.ra AS ra,g.dec AS de,g.pmra AS pmra,g.pmdec AS pmde,g.phot_g_mean_mag AS g FROM tap_upload.t AS u JOIN {tab} AS g ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',u.ra,u.de,{R}/3600.))"
    for a in range(4):
        t=time.time()
        try:
            r=requests.post(url,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC='2000000',UPLOAD='t,param:t',QUERY=q),files=dict(t=('t.vot',v,'application/x-votable+xml')),timeout=400); r.raise_for_status()
            x=pd.read_csv(io.StringIO(r.text)); assert list(x.columns)==['id','sid','ra','de','pmra','pmde','g'],r.text[:200]
            x=x[x.g<20.5]; np.savez_compressed(f,id=x.id.values.astype('i4'),sid=x.sid.values.astype('i8'),pos=x[['ra','de']].values,pm=x[['pmra','pmde','g']].values.astype('f4')); print(site,k,len(x),x.id.nunique(),round(time.time()-t),flush=True); return
        except Exception as e: print(site,k,repr(e)[:160],round(time.time()-t),flush=True); time.sleep(10*(a+1))
if __name__=='__main__':
    os.makedirs(D+'g',exist_ok=True); site=sys.argv[1]; K=range(*map(int,sys.argv[2:5]))
    with ThreadPoolExecutor(2) as ex: list(ex.map(lambda k:one(site,k),K))
