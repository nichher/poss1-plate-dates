# For (asteroid, plate) pairs: scan Horizons positions every 10 min over [A-3d, A+1d] and find epochs where one of our
# unmatched detections lies within 4 arcsec of the predicted position. A = time used in the belt analysis (controls: SVO+1d).
import sys, subprocess, urllib.parse, numpy as np
sys.path.insert(0,'./work_belt/scripts')
from analyze_lib import load_plate, plate_info, uv, B
from scipy.spatial import cKDTree
from astropy.time import Time
import astropy.units as u
for pair in sys.argv[1:]:
    a,xe=pair.split(':')
    X,F,m=load_plate(xe); ra0,de0,tm,exp=plate_info(xe)
    if xe not in B.index: tm=tm+1*u.day
    T=cKDTree(uv(X.ra.values,X.dec.values))
    t0=(tm-3*u.day).iso[:16]; t1=(tm+1*u.day).iso[:16]
    q={'format':'text','COMMAND':f"'{a};'",'EPHEM_TYPE':'OBSERVER','CENTER':"'261@399'",'START_TIME':f"'{t0}'",'STOP_TIME':f"'{t1}'",
       'STEP_SIZE':"'10 m'",'QUANTITIES':"'1,9'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','OBJ_DATA':'NO'}
    txt=subprocess.run(['curl','-s','--max-time','120','https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q,quote_via=urllib.parse.quote)],capture_output=True,text=True).stdout
    L=[l.split(',') for l in txt.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n')]
    ts=Time([l[0].strip().replace('Jan','01').replace('Feb','02').replace('Mar','03').replace('Apr','04').replace('May','05').replace('Jun','06').replace('Jul','07').replace('Aug','08').replace('Sep','09').replace('Oct','10').replace('Nov','11').replace('Dec','12') for l in L])
    ra=np.array([float(l[3]) for l in L]); de=np.array([float(l[4]) for l in L])
    d,i=T.query(uv(ra,de)); d=np.degrees(d)*3600
    k=np.where(d<4)[0]
    best=np.argmin(d)
    print(f'ast {a} on {xe}: A(mid used)={tm.iso[:16]}  best match {d[best]:.1f}" at {ts[best].iso[:16]} (offset {(ts[best]-tm).to(u.hour).value:+.2f} h);',
          'all <4":',[f'{(ts[j]-tm).to(u.hour).value:+.1f}h/{d[j]:.1f}"' for j in k][:8],flush=True)
