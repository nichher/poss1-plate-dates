"""Do other DSS servers hand out a different solution for XE524? Same spot near the west edge."""
import requests,io,numpy as np
from astropy.io import fits; from astropy.wcs import WCS
ra,de=358.9,6.9; U={'stsci':('https://archive.stsci.edu/cgi-bin/dss_search',dict(v='poss1_red',r=ra,d=de,e='J2000',h=12,w=12,f='fits',c='none')),
'eso':('https://archive.eso.org/dss/dss/image',{'ra':'23 55 36.00','dec':'+06 54 00.0','equinox':'J2000','name':'','x':12,'y':12,'Sky-Survey':'DSS1','mime-type':'download-fits','statsmode':'WEBFORM'}),
'skyview':('https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl',dict(Position=f'{ra},{de}',Survey='DSS1 Red',Coordinates='J2000',Return='FITS',Pixels=420,Size=.2)),
'cadc':('https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/cadcbin/dssImage',dict(ra=ra,dec=de,mime='application/fits',size=12)),}
for k,(u,p) in U.items():
    try:
        r=requests.get(u,params=p,timeout=60); h=fits.open(io.BytesIO(r.content))[0]; H=h.header; open(f'WORKDIR/work/dss/srv_{k}.fits','wb').write(r.content)
        print(k,H.get('REGION'),H.get('SURVEY'),h.data.shape,{q:H.get(q) for q in ('AMDX1','AMDX8','AMDX10','AMDY1','CRVAL1','CRVAL2','CD1_1','CD2_2','CDELT1','CNPIX1','ORIGIN')})
    except Exception as e: print(k,repr(e)[:200])
