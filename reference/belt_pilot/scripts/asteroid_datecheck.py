# Independent date check: known asteroids (JPL SB-ident, Palomar 261) predicted at mid-exposure for two candidate dates;
# count how many have one of our catalogue-unmatched POSS-I E detections within R arcsec.
import sys, json, subprocess, numpy as np, pandas as pd
sys.path.insert(0,'./work_belt/scripts')
from analyze_lib import load_plate, uv
from scipy.spatial import cKDTree
R=float(sys.argv[1]); args=sys.argv[2:]
def sbid(t,ra,de):
    h=int(ra/15); m=int((ra/15-h)*60); s=((ra/15-h)*60-m)*60
    sg='M' if de<0 else ''; a=abs(de); dd=int(a); dm=int((a-dd)*60); ds=((a-dd)*60-dm)*60
    url=(f"https://ssd-api.jpl.nasa.gov/sb_ident.api?sb-kind=a&mpc-code=261&obs-time={t}&fov-ra-center={h:02d}-{m:02d}-{s:05.2f}"
         f"&fov-dec-center={sg}{dd:02d}-{dm:02d}-{ds:04.1f}&fov-ra-hwidth=2.8&fov-dec-hwidth=2.8&vmag-lim=17&two-pass=true&suppress-second-pass=false")
    out=subprocess.run(['curl','-s','--max-time','180',url],capture_output=True,text=True).stdout
    J=json.loads(out); rows=J.get('data_second_pass') or J.get('data_first_pass') or []
    res=[]
    for r in rows:
        hh,mm,ss=[float(x) for x in r[1].split(':')]; rr=15*(hh+mm/60+ss/3600)
        dpart=r[2].replace('"','').replace("'",' ').split(); sgn=-1 if dpart[0].startswith('-') else 1
        d=sgn*(abs(float(dpart[0]))+float(dpart[1])/60+float(dpart[2])/3600)
        try: v=float(r[6])
        except: v=np.nan
        res.append((r[0],rr,d,v))
    return pd.DataFrame(res,columns=['name','ra','dec','V'])
for i in range(0,len(args),4):
    xe,ra,de=args[i],float(args[i+1]),float(args[i+2]); times=args[i+3].split(',')
    X,F,m=load_plate(xe); T=cKDTree(uv(X.ra.values,X.dec.values))
    Ft=cKDTree(uv(F[:,0],F[:,1]))
    for t in times:
        A=sbid(t,ra,de)
        if not len(A): print(xe,t,'no asteroids'); continue
        A=A[(Ft.query(uv(A.ra.values,A.dec.values))[0]<np.radians(0.05))]   # on our covered area
        d=np.degrees(T.query(uv(A.ra.values,A.dec.values))[0])*3600
        A['sep']=d
        print(xe,t,'asteroids V<17 on plate:',len(A),' with detection <%g arcsec: %d'%(R,(d<R).sum()),
              ' median sep %.0f arcsec'%np.median(d), ' bright V<15:',int((A.V<15).sum()),'matched',int(((A.V<15)&(d<R)).sum()),flush=True)
        A.to_csv(f'./work_belt/dl/sbid/{xe}_{t.replace(":","")}.csv',index=False)
