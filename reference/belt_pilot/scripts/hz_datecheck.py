# Independent plate-date check with asteroids: JPL Horizons positions (Palomar 261) of numbered asteroids 1..N at
# mid-exposure for the HA-consistent date (A) and one day earlier (B, the SVO/DSS convention). For asteroids predicted inside
# a processed plate's covered area, look for one of our Gaia/PS1-unmatched POSS-I E detections near the prediction.
import sys, os, json, subprocess, urllib.parse, numpy as np, pandas as pd
sys.path.insert(0,'./work_belt/scripts')
from analyze_lib import load_plate, plate_info, uv, G
from scipy.spatial import cKDTree
from astropy.time import Time
import astropy.units as u
N=int(sys.argv[1]); OUT=f'{G}/hz_datecheck.csv'
plates=[l.split()[0] for l in open(f'{G}/queue_all.txt') if os.path.exists(f"{G}/work/{l.split()[0]}/DONE")]
P={}
for xe in plates:
    X,F,m=load_plate(xe); ra0,de0,tm,exp=plate_info(xe)
    if xe not in __import__('analyze_lib').B.index:   # controls: plate_info gives SVO time; HA-consistent = +1 day
        tm=tm+1*u.day
    P[xe]=dict(T=cKDTree(uv(X.ra.values,X.dec.values)),F=cKDTree(uv(F[:,0],F[:,1])),tA=tm,tB=tm-1*u.day)
times=[];keys=[]
for xe,p in P.items():
    for lab in 'AB': times.append(p['t'+lab].jd); keys.append((xe,lab))
o=np.argsort(times); times=[times[i] for i in o]; keys=[keys[i] for i in o]   # Horizons returns TLIST epochs in time order
done=set(pd.read_csv(OUT).ast) if os.path.exists(OUT) else set()
for a in range(1,N+1):
    if a in done: continue
    q={'format':'text','COMMAND':f"'{a};'",'EPHEM_TYPE':'OBSERVER','CENTER':"'261@399'",'TLIST':"'"+' '.join(f'{t:.6f}' for t in times)+"'",
       'QUANTITIES':"'1,9'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','OBJ_DATA':'NO'}
    url='https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q,quote_via=urllib.parse.quote)
    txt=subprocess.run(['curl','-s','--max-time','90',url],capture_output=True,text=True).stdout
    if '$$SOE' not in txt: print('fail',a,txt[:150].replace('\n',' '),flush=True); continue
    lines=[l for l in txt.split('$$SOE')[1].split('$$EOE')[0].strip().split('\n') if l.strip()]
    rows=[]
    for (xe,lab),l in zip(keys,lines):
        f=[s.strip() for s in l.split(',')]
        ra,de=float(f[3]),float(f[4]); V=float(f[5]) if f[5] not in ('n.a.','') else np.nan
        p=P[xe]; on=np.degrees(p['F'].query(uv(np.array([ra]),np.array([de])))[0][0])<0.05
        sep=np.degrees(p['T'].query(uv(np.array([ra]),np.array([de])))[0][0])*3600 if on else np.nan
        rows.append(dict(ast=a,plate=xe,date=lab,ra=ra,dec=de,V=V,on=bool(on),sep=sep))
    R=pd.DataFrame(rows); R.to_csv(OUT,mode='a',header=not os.path.exists(OUT),index=False)
    hit=R[R.on]
    if len(hit): print(a,hit[['plate','date','V','sep']].round(1).values.tolist(),flush=True)
print('DONE')
