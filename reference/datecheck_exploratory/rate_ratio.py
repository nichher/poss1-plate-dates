import numpy as np, pandas as pd
R=pd.read_csv('impact_per_plate.csv',parse_dates=['svo','fix'])
nuc=pd.read_csv('./work/nuclear_test_dates.csv',parse_dates=['date'])
td=np.array(sorted(set(nuc.date.dt.normalize().map(lambda d:(d-pd.Timestamp('1940-01-01')).days))))
def rr(dates,w,k=0):
    d=np.array([(x.normalize()-pd.Timestamp('1940-01-01')).days for x in dates])
    tdk=td+k
    inw=np.zeros(len(d),bool)
    for j in range(-w,w+1): inw|=np.isin(d,tdk+j)
    n=R.n_T.values; e=R.exp.values
    if inw.sum()==0 or (~inw).sum()==0: return np.nan,inw.sum()
    return (n[inw].sum()/e[inw].sum())/(n[~inw].sum()/e[~inw].sum()),inw.sum()
ks=[k for k in range(-730,731) if abs(k)>=10]
print('window | times | plates in window | rate ratio | p(circular calendar shift, one-sided >=) | null 5-95%')
for w in (0,1):
    for lab,dates in (('SVO',R.svo),('corrected',R.fix)):
        obs,np_=rr(dates,w); nl=np.array([rr(dates,w,k)[0] for k in ks]); nl=nl[~np.isnan(nl)]
        print(f'±{w}d | {lab:9s} | {np_:3d} | {obs:.3f} | {(nl>=obs).mean():.3f} | {np.percentile(nl,5):.2f}-{np.percentile(nl,95):.2f}')
