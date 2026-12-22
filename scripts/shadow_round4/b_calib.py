from common import *
import sys,time
T0=time.time(); samp=sys.argv[1]; MODE='in'
NS=int(sys.argv[2]); NPW=int(sys.argv[3]); NR=1999
K0=Kget(MODE); l,g,st=pts(np.ones(len(MOV),bool)); idx=np.arange(NP) if samp=='full' else np.flatnonzero(cut); pos={j:k for k,j in enumerate(idx)}
K=np.zeros((NP+80,len(idx),NA),np.uint16); K[:NP]=K0[:,idx]; del K0
f1=f180(); far=(f1[:,6]==0)&(np.arange(NP)>=0); far&=(K_own:=np.array([K[i,pos[i],6] if i in pos else 0 for i in range(NP)]))==0
insamp=np.zeros(NP,bool); insamp[idx]=True; dR=np.abs((ra[:,None]-ra[None]+180)%360-180)
don=[np.flatnonzero(far&insamp&(dR[i]<=10)) for i in idx]; print(samp,'donors min/median',min(map(len,don)),np.median([len(d) for d in don]))
b1=bins(20,7); hb=bins(30) if samp=='full' else bins(25,100); none=bins(0); rng=np.random.default_rng(77); J=np.arange(len(idx))
def draw(kind):
    if kind=='N1':
        s=idx.copy()
        for u in np.unique(b1[idx]): q=np.flatnonzero(b1[idx]==u); s[q]=s[rng.permutation(q)]
        return s
    if kind=='N0': return rng.permutation(idx)
    return np.array([d[rng.integers(len(d))] for d in don])
def thin(src,h,d):
    s=src.copy(); q=[k for k in J if K[src[k],k,h]>0]; assert len(q)<=80
    P=[];st2=[0]
    for k in q:
        i=src[k]; pt=l[st[i]:st[i+1]]; fl=flags(pt,np.full(len(pt),idx[k]))[:,h]>0; pt=pt[~(fl&(rng.random(len(pt))<d))]; P.append(pt); st2.append(st2[-1]+len(pt))
    P=np.ascontiguousarray(np.concatenate(P)) if P else np.zeros((1,3)); K[NP:NP+len(q)]=kmat(P,np.array(st2,np.int32),idx,len(q)) if q else 0
    for m,k in enumerate(q): s[k]=NP+m
    return s
def one(s,seed):
    obs=K[s,J].astype(int).sum(0); r=[]
    for b in (none,hb):
        X=swaps(K,J,s,b[idx],NR,seed); p1,zo,pz,pm,_=tests(obs,X); r+=[pz,pm,min(1,18*p1.min()),p1[7]]
    return r
cols=[f'{t}|{b}' for b in ('no strata','RA bins') for t in ('maxz','minp','bonferroni','p15000')]
rows=[]
def summ(lab,A,**kw):
    A=np.array(A)
    for c,x in zip(cols,A.T): t,b=c.split('|'); rows.append(dict(sample=samp,survey=lab,**kw,test=t,swaps=b,sims=len(A),P_p05=(x<=.05).mean(),P_p01=(x<=.01).mean(),se05=np.sqrt(max((x<=.05).mean()*(1-(x<=.05).mean()),1e-9)/len(A))))
    pd.DataFrame(rows).to_csv(W+f'calibration_power_{samp}{SUF}.csv',index=False,float_format='%.4g')
CELLS=[(7,.4),(7,.6),(8,.4),(8,.6),(11,.4),(11,.6)] if len(sys.argv)<5 else eval(sys.argv[4]); SUF='' if len(sys.argv)<5 else '_part2'
for kind in (('N0','N1','N2') if len(sys.argv)<5 else ()):
    A=[one(draw(kind),10**6+t) for t in range(NS)]; summ(kind,A,shadow_km=0,deficit=0.); np.save(W+f'null_{samp}_{kind}.npy',np.array(A)); print(kind,round(time.time()-T0),flush=True)
if 1:
    for h,d in CELLS:
        A=[one(thin(draw('N2'),h,d),2*10**6+t) for t in range(NPW)]; summ('N2+deficit',A,shadow_km=ALT[h],deficit=d); print(ALT[h],d,round(time.time()-T0),flush=True)
D=pd.DataFrame(rows); pd.set_option('display.width',220); print(D.pivot_table(index=['survey','shadow_km','deficit'],columns=['swaps','test'],values='P_p05').round(3).to_string())
