# Pool per-plate results from analysis_raw.pkl over belt plates; p-values from per-plate independent null draws.
import numpy as np, pandas as pd
G='./work/geo'
R=pd.read_pickle(f'{G}/analysis_raw.pkl')
belt=set(pd.read_csv(f'{G}/belt_plates.csv').xe)
rows=[]; lines=[]
LEV={'ir':'strict_ir',True:'strict',False:'loose','vasco':'vasco_like','vasco_blue':'vasco_like_noblue'}
for key,lev in LEV.items():
    rr=[r for r in R if r['strict']==key and r['plate'] in belt]
    if not rr: continue
    for w in (0.05,0.15,0.5):
        obs=sum(r[f'band{w}_obs'] for r in rr); nul=np.sum([r[f'band{w}_rot'] for r in rr],axis=0)
        mir=sum(r[f'band{w}_mirror'] for r in rr)
        pobs=sum(r[f'pair{w}_obs'] for r in rr); pn=np.sum([r[f'pair{w}_rot'] for r in rr],axis=0)
        rows.append(dict(level=lev,halfwidth_deg=w,plates=len(rr),cands=sum(r['n'] for r in rr),band_obs=obs,band_null_mean=round(nul.mean(),1),
            band_null_sd=round(nul.std(),1),ratio=round(obs/nul.mean(),3),p_excess=round((np.sum(nul>=obs)+1)/(len(nul)+1),4),
            p_deficit=round((np.sum(nul<=obs)+1)/(len(nul)+1),4),null95_excess=round(np.percentile(nul,95)-nul.mean(),1),mirror=mir,
            aligned_pairs_obs=pobs,aligned_pairs_null_mean=round(pn.mean(),1),p_pairs=round((np.sum(pn>=pobs)+1)/(len(pn)+1),4)))
T=pd.DataFrame(rows); T.to_csv(f'{G}/results_band.csv',index=False); print(T.to_string())
# per plate
P=[]
for r in R:
    lev=LEV[r['strict']]
    P.append(dict(plate=r['plate'],level=lev,n=r['n'],cov=r['coverage'],tmid=r['tmid'],dss_date=r['dss_date'],shadow_frac=round(r['shadow_frac_cand'],3),
      **{f'b{w}':f"{r[f'band{w}_obs']}/{r[f'band{w}_rot_mean']:.1f}" for w in (0.05,0.15,0.5)},
      all_inshadow=f"{r['all_inshadow']}/{np.mean(r['all_inshadow_rotshadow']):.1f}",
      b015_inshadow=f"{r['band0.15_inshadow']}/{np.mean(r['band0.15_inshadow_rotshadow']):.1f}"))
P=pd.DataFrame(P); P.to_csv(f'{G}/results_perplate.csv',index=False); print(P.to_string())
# shadow tests (plates with any shadow)
S=[]
for r in R:
    if r['shadow_frac_cand']>0 and r['shadow_frac_cand']<1:
        for k in ['all']+[f'band{w}' for w in (0.05,0.15,0.5)]:
            o=r[f'{k}_inshadow']; n=np.asarray(r[f'{k}_inshadow_rotshadow'])
            S.append(dict(plate=r['plate'],level=LEV[r['strict']],set=k,obs=o,null_mean=round(n.mean(),1),null_sd=round(n.std(),1),
                          p_deficit=round((np.sum(n<=o)+1)/(len(n)+1),3)))
S=pd.DataFrame(S); S.to_csv(f'{G}/results_shadow_belt.csv',index=False); print(S.to_string())
