"""Pilot-1 cells (hour angle, geostationary pairs, tracks, dates, sky-fixed), verbatim, on one variant. r5_pilot.py a|b|c|d"""
import sys,os,re,subprocess,time;sys.path.insert(0,'WORKDIR/scripts')
import pandas as pd,numpy as np
v=sys.argv[1]; V='DATA/vasco/'; D=f'{V}badplates/work/runs/{v}/pilot/'; os.makedirs(D+'work/scripts',exist_ok=True); w=D+'work/'
L=pd.read_csv(f'{V}badplates/work/runs/{v}/repo/downloads/svo_full/vanish-bruehl26.csv'); X=pd.read_csv(V+'objects.csv.gz',dtype=str); ids=set(L.id.astype(str)); nm=set(L.name); k=((X.set=='T')&X.id.isin(ids))|((X.set=='C')&X.name.isin(nm)); X[k].to_csv(w+'objects.csv.gz',index=False)
P=pd.read_csv(V+'plates.csv',index_col=0,dtype=str); P=P[P.index.isin(nm)]; P['n_tr']=L.groupby('name').size().reindex(P.index).values; P.to_csv(w+'plates.csv')
g=pd.read_csv(V+'plates_matched.csv',index_col=0,dtype=str); g[g.index.isin(nm)].to_csv(w+'plates_matched.csv'); os.system(f'cp {V}nuclear_test_dates.csv {w}')
if not os.path.exists(w+'scripts/geom.py'): os.system(f'cp {V}scripts/geom.py {w}scripts/geom.py; sed -i "s#DATA/vasco/#./work/#g; s#DATA/vasco#./work#g" {w}scripts/geom.py')
s=open('REPO/reference/pilot1_orbital_signatures/analysis_cells.py').read(); C=re.split(r'# ======== notebook cell (\d+) ========\n',s); C=dict(zip(map(int,C[1::2]),C[2::2]))
for c in ([int(x) for x in sys.argv[2:]] or (27,31,34,37,40,43,46,49,52,55,61)):
    b=C[c]; 
    if v=='b' and c==55: b=b[:b.index('# same excluding')]+'\n'+b[b.index("pd.DataFrame({'ha_lo'"):]
    f=D+f'c{c}.py'; open(f,'w').write(b); t=time.time(); r=subprocess.run(['nice',sys.executable,f],cwd=D,capture_output=True,text=True); open(D+f'c{c}.log','w').write(r.stdout+r.stderr); print(v,c,'exit',r.returncode,round(time.time()-t),r.stderr.strip()[-200:] if r.returncode else '',flush=True)
