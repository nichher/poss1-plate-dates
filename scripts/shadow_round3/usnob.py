# REPO_DIR = a clone of this repository, BASE_DIR = a working directory: replace both before running.
import csv,random,sys,time,urllib.parse,urllib.request,math
from concurrent.futures import ThreadPoolExecutor
rows=list(csv.DictReader(open('REPO_DIR/downloads/derived/plates_full.csv')))
W=['XE369','XE415','XE422','XE472','XE532']; by={r['plate']:r for r in rows}
rnd=random.Random(20261221); sel=set(W); blo=[abs(float(by[w]['vi_GLAT'])) for w in W]
for w,b in zip(W,blo):
    c=[r['plate'] for r in rows if r['plate'] not in sel and abs(abs(float(r['vi_GLAT']))-b)<4 and float(r['cdec'])>-10]
    sel|=set(rnd.sample(c,8))
def q(p):
    r=by[p]; ra,de=float(r['cra']),float(r['cdec'])
    h=0.6/math.cos(math.radians(de)); ra=min(max(ra,h),360-h)
    box=f"raj2000 between {ra-h:.5f} and {ra+h:.5f} and dej2000 between {de-0.6:.5f} and {de+0.6:.5f}"
    s="select count(*) as n, count(r1_mag) as n1, min(r1_f) as fmin, max(r1_f) as fmax, avg(r1_f) as favg from usno.b1 where "+box+" and r2_mag >= LO and r2_mag < HI"
    out=''
    for lo,hi in ((16,17),(17,18),(18,18.5),(18.5,19),(19,19.5),(19.5,20)):
        out+=f"{lo},{hi},"+run(s.replace('LO',str(lo)).replace('HI',str(hi))).strip().split('\n')[-1]+'\n'
    return p,out
def run(s):
    for k in range(3):
        try:
            u='https://datalab.noirlab.edu/tap/sync?'+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=s))
            t=urllib.request.urlopen(u,timeout=120).read().decode(); return t
        except Exception as e: t='ERR '+str(e)+' '+(e.read().decode()[:300] if hasattr(e,'read') else ''); time.sleep(3)
    return t
if len(sys.argv)>1: print(q('XE472')); sys.exit()
with ThreadPoolExecutor(3) as ex, open('BASE_DIR/dl/usnob/usnob.txt','w') as f:
    for p,t in ex.map(q,sorted(sel)): f.write(f'#{p}\n{t}\n'); f.flush()
