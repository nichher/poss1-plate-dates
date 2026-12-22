"""Edge of scan B, per mark, without looking at the match result. For every side on which a mark is >2.85 deg out:
 step 1: an own-plate scan-B detection 5-75" further out (local catalogue) proves the scan goes past the mark.
 step 2: marks without that proof get their own 8' catalogue query; covered if any own-plate detection lies >5" further out on that side. Otherwise 'not covered'. Resumable (work/edgeq.csv)."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; import sss,io,gzip,time; from astropy.io import fits; from concurrent.futures import ThreadPoolExecutor
MP=pd.read_csv('/home/claude/vasco/plates_matched.csv',skipinitialspace=True).set_index('name').POSS
r=pd.read_pickle(W+'props.pkl').reset_index(drop=True); r['cov']=r['cov0'] if 'cov0' in r else r['cov']; r['cov0']=r['cov']; r=r.drop(columns=[c for c in('gap','nring','edge') if c in r]); LIM=2.85*3600; todo=[]
DIR=np.array([(1,0),(-1,0),(0,1),(0,-1)])
def beyond(X,c,k): u=(X-c)@DIR[k]; d=np.hypot(*(X-c).T); return u,d
for n,q in r[r['cov']&(r.side>2.85)].groupby('name'):
    b,_=loadB(n,'near'); X=b[['x','y']].values; T=cKDTree(X); p=q[['x','y']].values+q[['lx','ly']].values
    for i,l,c in zip(q.index,T.query_ball_point(p,75),p):
        bad=[k for k in range(4) if c@DIR[k]>LIM and not (((X[l]-c)@DIR[k])>5).any()]
        if bad: todo.append((i,r.id[i],n,c[0],c[1],''.join(map(str,bad))))
print('covered marks >2.85 deg out',(r['cov']&(r.side>2.85)).sum(),'proved by local catalogue',(r['cov']&(r.side>2.85)).sum()-len(todo),'need a query',len(todo),flush=True)
F=W+'edgeq.csv'; done=pd.read_csv(F).set_index('id') if os.path.exists(F) else pd.DataFrame(columns=['covered','nown','out']); f=open(F,'a'); 
if os.path.getsize(F)==0: f.write('id,covered,nown,out\n'); f.flush()
def go(t):
    _,i,n,x,y,bad=t
    ra,de=untan_(x/3600,y/3600,P.ra0[n],P.de0[n])
    try: _,h=sss.cat(float(ra),float(de),8,P.de0[n]>2.6,timeout=100,tries=2); q=fits.open(io.BytesIO(gzip.decompress(h)))[1].data; q=q[q['FIELD']==int(MP[n])]; X=np.stack(tan(np.asarray(q['RA'],float),np.asarray(q['DEC'],float),P.ra0[n],P.de0[n]),1)-[x,y]
    except RuntimeError as e:
        if 'No objects' in str(e): X=np.zeros((0,2))
        else: print(i,str(e)[:80],flush=True); return
    except Exception as e: print(i,repr(e)[:80],flush=True); return
    o=min([(X@DIR[int(k)]).max() if len(X) else -999 for k in bad]); f.write(f'{i},{int(o>5)},{len(X)},{o:.1f}\n'); f.flush(); time.sleep(.3)
with ThreadPoolExecutor(2) as ex: list(ex.map(go,[t for t in todo if t[1] not in done.index]))
f.close(); d=pd.read_csv(F).drop_duplicates('id').set_index('id'); k=[t[1] for t in todo]; print('queried',len(d),'missing',len(set(k)-set(d.index)),'not covered',(d.covered==0).sum()); print(d.out.describe().round(0).to_dict())
r['edge']=r.id.isin(d.index[d.covered==0]); r['cov']=r['cov0']&~r.edge; r.to_pickle(W+'props.pkl'); t=r[r['true']&r.cov0]; print('clean rows moved to not covered',t.edge.sum(),': from one-copy',(t.edge&~t.c).sum(),'from both-copy',(t.edge&t.c).sum())
