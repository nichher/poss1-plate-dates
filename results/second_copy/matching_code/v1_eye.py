"""40 random confirmed + 40 random not-confirmed pilot marks, A (DSS) beside B (SuperCOSMOS), shuffled, unlabelled. key kept in work/eye_key.csv"""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts');sys.path.insert(0,'/home/claude/poss1-plate-dates/scripts/belt')
from lib import *; from beltlib import dss_cutout; from astropy.io import fits; import pickle,time
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
F=pd.DataFrame([r for f in sorted(glob.glob(W+'forced/*.pkl')) for r in pickle.load(open(f,'rb'))]); F=F[F.kind.isin(['mark_un','mark_m'])&F.own&F.st.notna()]; m=pd.read_pickle(W+'pilot_verdict.pkl').set_index('id')
F['v']=m.verdict.reindex(F.id).values; F['moved']=m.moved.reindex(F.id).values; F=F[~F.moved.astype(bool)]
Q=pd.concat([F[F.v.str.startswith('conf')].sample(40,random_state=5),F[F.v=='not confirmed'].sample(40,random_state=5)]).sample(frac=1,random_state=9).reset_index(drop=True); Q[['plate','id','v']].to_csv(W+'eye_key.csv')
S=[]
for r in Q.itertuples():
    t=W+f'eye_{r.id}.fits'; a=None
    for k in range(3):
        try: dss_cutout('poss1_red',m.ra[r.id],m.dec[r.id],1.0,t); a=fits.getdata(t).astype(float); hd=fits.getheader(t).get('REGION'); break
        except Exception as e: time.sleep(3)
    if os.path.exists(t): os.remove(t)
    S.append((a if a is not None and hd==r.plate else None,r.st)); time.sleep(.5)
pickle.dump(S,open(W+'eye.pkl','wb')); print('A missing',sum(s[0] is None for s in S))
for pg in range(2):
    fig,ax=plt.subplots(5,16,figsize=(19,6.6))
    for k in range(40):
        a,b=S[pg*40+k]; r,c=divmod(k,8)
        for q,(im,h) in enumerate(((a,12),(b,30))):
            x=ax[r,2*c+q]; x.set_xticks([]);x.set_yticks([])
            if im is None: continue
            cy,cx=im.shape[0]//2,im.shape[1]//2; im=im[max(0,cy-h):cy+h+1,max(0,cx-h):cx+h+1]; me=np.median(im); s=1.4826*np.median(abs(im-me)); x.imshow(im,cmap='gray_r',vmin=me-3*s,vmax=me+12*s,origin='lower'); x.set_title(f"{pg*40+k}{'AB'[q]}",fontsize=7,pad=1)
    plt.tight_layout(pad=.2); plt.savefig(f'/home/claude/vasco/copies/figures/eye_blind_{pg}.png',dpi=75); plt.close()
