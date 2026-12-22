"""outside rows vs GAVO supercosmos.sources (their own rule: R1 entry within 5"), keeping objidr1, position, for det_plate in finished Bext plates. resumable. usage: e1_gavo.py [nmax plates]"""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
import tap,pandas as pd,numpy as np,glob,os,time
W='/home/claude/vasco/copies/work/'; tap.URL="http://dc.g-vo.org/tap/sync"; os.makedirs(W+'gavo',exist_ok=True)
D=pd.read_csv(W+'ext/stage_S0.csv.gz',usecols=['src_id','ra','dec']).merge(pd.read_csv(W+'ext/primary_plate_flags.csv.gz'),on='src_id'); D['rid']=np.arange(len(D))
Q="SELECT u.rid AS rid, s.raj2000 AS ra, s.dej2000 AS de, s.objidr1 AS o1, s.objidb AS ob FROM TAP_UPLOAD.t AS u JOIN supercosmos.sources AS s ON DISTANCE(u.ra,u.de,s.raj2000,s.dej2000) < 5./3600."
if __name__=='__main__':
    k=0
    for f in sorted(set(D.det_plate)):
        n=f; o=W+f'gavo/{n}.csv'
        if os.path.exists(o): continue
        g=D[D.det_plate==n][['rid','ra','dec']].rename(columns={'dec':'de'}).reset_index(drop=True); t=time.time(); L=[]
        try:
            for a in range(0,len(g),1000): L.append(tap.up(Q,g.iloc[a:a+1000],tries=2,timeout=240)); time.sleep(1)
        except Exception as e: print(n,len(g),round(time.time()-t),repr(e)[:300],flush=True); k+=1; 
        else: r=pd.concat(L) if L else pd.DataFrame(columns=['rid']); r.to_csv(o,index=False); print(n,len(g),len(r),r.rid[r.o1.notna()].nunique(),round(time.time()-t),'s',flush=True); k=0
        if k>=3: break
