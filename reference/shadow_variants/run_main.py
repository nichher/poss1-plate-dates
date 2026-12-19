import sys; sys.path.insert(0,'.')
from sh2 import *
import time
VAR=sys.argv[1]; REPS=int(sys.argv[2]); 
variants={'r42164':lambda U,O,S:shadow_r(U,O,S,42164.),'r20000':lambda U,O,S:shadow_r(U,O,S,20000.),'r30000':lambda U,O,S:shadow_r(U,O,S,30000.),'r60000':lambda U,O,S:shadow_r(U,O,S,60000.),
 'r8000':lambda U,O,S:shadow_r(U,O,S,8000.),
 'any_ge2000':lambda U,O,S:shadow_any(U,O,S,2000.),'any_ge20000':lambda U,O,S:shadow_any(U,O,S,20000.),'any_ge35786':lambda U,O,S:shadow_any(U,O,S,35786.)}
f=variants[VAR]
names=list(R0.name)
cen=np.array([uv(M.loc[n,'cra'],M.loc[n,'cdec'])[0] for n in names])
Tg={n:uv(g.ra.values,g.DEC.values) for n,g in T.groupby('name')}; Cg={n:uv(g.ra.values,g.DEC.values) for n,g in C.groupby('name')}
exps=np.array([M.loc[n,'Eexp'] for n in names],float)
def OSall(col,dday=0):
    t=Time([pd.Timestamp(x).to_pydatetime() for x in R0[col]],scale='utc')+(exps/2)*u.min+dday*u.day
    o=pal.get_gcrs(t); O=np.vstack([o.cartesian.x.to(u.km).value,o.cartesian.y.to(u.km).value,o.cartesian.z.to(u.km).value]).T
    s=get_sun(t).cartesian; S=np.vstack([s.x.value,s.y.value,s.z.value]).T; S/=np.linalg.norm(S,axis=1)[:,None]; return O,S
rng=np.random.default_rng(12345)
res={}
for hyp,col in (('svo','svo'),('fix','fix')):
    t0=time.time()
    O,S=OSall(col)
    obs=np.zeros(len(names),int); ctrl=np.zeros(len(names)); nT=np.zeros(len(names),int)
    for i,n in enumerate(names):
        nT[i]=len(Tg[n]); obs[i]=f(Tg[n],O[i],S[i]).sum(); ctrl[i]=f(Cg[n],O[i],S[i]).mean() if n in Cg else 0
    # probe angles for candidates
    probe=np.linspace(0,2*np.pi,360,endpoint=False)
    cand=[]
    for i,n in enumerate(names):
        if obs[i]>0 or ctrl[i]>0: cand.append(i); continue
        P=rot(Tg[n],cen[i],probe); 
        if f(P,O[i],S[i]).any(): cand.append(i)
    nullc=np.zeros((len(cand),REPS),int)
    for j,i in enumerate(cand):
        th=rng.uniform(0,2*np.pi,REPS); n=names[i]
        for a in range(0,REPS,250):
            P=rot(Tg[n],cen[i],th[a:a+250]); nullc[j,a:a+250]=f(P,O[i],S[i]).sum(1)
    # day-shift null (integer days, mid-exposure geometry shifted, transients fixed)
    ks=[k for k in list(range(-40,-1))+list(range(2,41))]
    shiftc=np.zeros((len(names),len(ks)),int)
    for q,k in enumerate(ks):
        Ok,Sk=OSall(col,k)
        for i,n in enumerate(names):
            # quick reject: skip if far -- just compute
            shiftc[i,q]=f(Tg[n],Ok[i],Sk[i]).sum()
    res[hyp]=dict(obs=obs,ctrl=ctrl,nT=nT,cand=cand,nullc=nullc,shiftc=shiftc,ks=ks)
    print(VAR,hyp,'obs',obs.sum(),'cand plates',len(cand),'ctrl-exp',(ctrl*nT).sum(),'nullmean',nullc.sum(0).mean(),'sd',nullc.sum(0).std(),'t',time.time()-t0,flush=True)
pickle.dump(dict(names=names,res=res),open(f'res_{VAR}.pkl','wb'))
