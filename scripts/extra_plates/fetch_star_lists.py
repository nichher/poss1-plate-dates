"""Gaia DR3 stars with proper motion > 20 mas/yr, G < 20.5 within 4.3 deg of each tested plate, from the ESA archive (same rows as prereg e2_hpm.py).
Usage: python -I scripts/extra_plates/fetch_star_lists.py    -> downloads/extra_plates/stars/"""
import requests,time,os,numpy as np,pandas as pd,io
R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'))+'/'; Q=R+'prereg/extra_plates/prereg/'; OUT=R+'downloads/extra_plates/stars/'; U="https://gea.esac.esa.int/tap-server/tap/async"; os.makedirs(OUT,exist_ok=True)
L=pd.read_csv(Q+'plate_list.csv').set_index('plate'); B=L[L.index.str.startswith('XE')&L.de0.between(-8.5,-3.5)&~L.in_list.astype(bool)&(L.glat.abs()>10)]; S=[p for f in('new_E_sample','O_sample') for p in pd.read_csv(Q+f+'.csv',index_col=0).index]+list(B.index)
todo=[p for p in S if not os.path.exists(f'{OUT}{p}_hpm.tsv')]; print(len(todo),flush=True); act={}
def sub(ps):
    c=" OR ".join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{L.ra0[p]:.5f},{L.de0[p]:.5f},4.3))" for p in ps)
    q=f"SELECT ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE pm>20 AND phot_g_mean_mag<20.5 AND ({c})"
    r=requests.post(U,data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",PHASE="RUN",MAXREC="3000000",QUERY=q),timeout=100); return r.url
while todo or act:
    while todo and len(act)<4: p=todo.pop(0); act[p]=(sub([p]),time.time())
    for p,(j,t) in list(act.items()):
        s=requests.get(j+"/phase",timeout=60).text
        if s=="COMPLETED":
            d=pd.read_csv(io.BytesIO(requests.get(j+"/results/result",timeout=600).content)); d.to_csv(f'{OUT}{p}_hpm.tsv',sep='\t',index=False,float_format='%.8f'); print(p,len(d),round(time.time()-t),flush=True); del act[p]
        elif s in("ERROR","ABORTED"): print(p,s,flush=True); del act[p]; todo.append(p)
    time.sleep(4)
