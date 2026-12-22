"""attempts to break it: B quality flags, deblended children, crowding, brightness agreement A-B, saturated neighbours, plate swap"""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; from s9_local import local
r=pd.read_pickle(W+'props.pkl'); u=r[r['cov']&r['true']].copy(); S=pd.read_pickle(W+'stars.pkl'); S=S[S.inB&(S.d<1.5)]
c=u[u.c]; print('matched B images: quality>=2048 (serious flags): marks',(c.bqual>=2048).mean().round(4),'stars',(S.qual>=2048).mean().round(4),'| quality>=128: marks',(c.bqual>=128).mean().round(3),'stars',(S.qual>=128).mean().round(3)); print('blend parents(<0)/children(>0): marks',(c.bblend<0).mean().round(3),(c.bblend>0).mean().round(3),'stars',(S.blend<0).mean().round(3),(S.blend>0).mean().round(3)); print('B class mix (1 gal,2 star,3 unclass,4 noise): marks',c.bcls.value_counts(normalize=True).round(3).to_dict(),'stars',S.cls.value_counts(normalize=True).round(3).to_dict()); print('B sharpness N01 median: marks',c.bn01.median(),'stars',S.n01.median())
for nm,q in (('all',c.bqual<9e9),('quality<2048',c.bqual<2048),('quality<128',c.bqual<128),('no noise class',c.bcls!=4)): print('confirmed if B restricted to',nm,round(q.sum()/len(u),4))
o=c[c.red_aperture_flux>0]; print('A flux vs B magnitude, spearman',np.round(o[['red_aperture_flux','bR']].corr('spearman').iloc[0,1],3)); e=o.groupby('name')[['red_aperture_flux','bR']].corr('spearman').iloc[0::2,1]; print('  median within-plate',e.median().round(3))
# plate swap: marks of one plate against B detections of another at the same plate position
ns=[n for n in PILOT+RAND if os.path.exists(f'{W}Bfull/{n}.npz') and n in set(u.name)]; g=[]
for a,b in zip(ns,ns[1:]+ns[:1]):
    m=u[u.name==a]; bb,_=loadB(b,'full'); p=m[['x','y']].values; of,_=local(p,cKDTree(bb[['x','y']].values),bb[['x','y']].values); g.append((len(m),(cKDTree(bb[['x','y']].values).query(p+of)[0]<1.5).sum()))
g=np.array(g); print('plate swapped (B image of a different plate, same x,y): match',(g[:,1].sum()/g[:,0].sum()).round(4),'(full B catalogues of the pilot plates)')
v=pd.read_csv('/home/claude/vasco/extra_plates/belt_fix/repo/downloads/svo_full/vanish-bruehl26.csv').set_index('id').prob; u['prob']=v.reindex(u.id).values
for i,k in u.groupby(pd.cut(u.prob,[-.1,.1,.2,.4,.6,.8,1])): print('SVO probability',i,len(k),'plates',k.name.nunique(),'confirmed',k.c.mean().round(3))
