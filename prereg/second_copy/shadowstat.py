"""The primary statistic (used for power on old plates and, after the freeze, once on the new plates)."""
import numpy as np
def design(strata, cov):
    s=np.asarray(strata); u=np.unique(s); D=(s[:,None]==u[None,:]).astype(float)
    C=np.asarray(cov,float); C=(C-C.mean(0))/np.maximum(C.std(0),1e-9)
    return np.c_[D,C]
def perms(strata,n,seed):
    rng=np.random.default_rng(seed); s=np.asarray(strata); P=np.tile(np.arange(len(s)),(n,1))
    for u in np.unique(s):
        i=np.flatnonzero(s==u); P[:,i]=i[np.argsort(rng.random((n,len(i))),axis=1)]
    return P
def stat(counts,f,strata,cov,P):
    """counts per plate (coverage-corrected), f = umbra fraction. log(1+n) and f are both residualised on stratum dummies and
    covariates; statistic = slope of log count on f; p (one-sided, deficit) from swapping plates' count residuals within strata."""
    X=design(strata,cov); H=X@np.linalg.pinv(X); y=np.log1p(np.asarray(counts,float)); ry=y-H@y; f=np.asarray(f,float); rf=f-H@f
    g=(rf@ry)/(rf@rf); nul=(ry[P]@rf)/(rf@rf); p=((nul<=g).sum()+1)/(len(P)+1)
    return g,p,np.exp(g),nul
