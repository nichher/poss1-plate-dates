"""Full list: forced B measurement of a random sample. 600 catalogue-unmatched (d>=1.5) + 500 matched not-moved marks, drawn over all plates finished in full.pkl at the time of the draw (seed). resumable -> work/fsample/BATCH.pkl"""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; import forced,pickle,time
b=int(sys.argv[1]); o=f'{W}fsample/{b}.pkl'; os.makedirs(W+'fsample',exist_ok=True); r=pd.read_pickle(W+'props.pkl'); r=r[r['cov']&r['true']]; r['d']=r.dl; r['ox']=r.lx; r['oy']=r.ly
r=r[~r.name.isin(PILOT)]; MP=pd.read_csv('/home/claude/vasco/plates_matched.csv',skipinitialspace=True).set_index('name').POSS
L=f'{W}fsample/{b}.csv'
if not os.path.exists(L): pd.concat([r[r.d>=1.5].sample(int(sys.argv[2]),random_state=100+b).assign(kind='un'),r[r.d<1.5].sample(int(sys.argv[3]),random_state=200+b).assign(kind='ma')]).sample(frac=1,random_state=b).to_csv(L,index=False)
q=pd.read_csv(L); rng=np.random.default_rng(b); out=pickle.load(open(o,'rb')) if os.path.exists(o) else []
for k,s in enumerate(q.itertuples()):
    if k<len(out): continue
    ra=s.ra+s.ox/3600/np.cos(np.radians(s.dec)); de=s.dec+s.oy/3600; e=dict(id=s.id,name=s.name,kind=s.kind,own=False)
    try:
        E,im,w,_=forced.cut(ra,de,2,P.de0[s.name]>2.6); e['own']=E==int(MP[s.name])
        if e['own'] and im.shape[0]>100: x,y=map(float,w.wcs_world2pix(ra,de,0)); e.update(forced.measure(im,x,y,rng)); X,Y=int(round(x)),int(round(y)); e['st']=(im[max(0,Y-30):Y+31,max(0,X-30):X+31]-np.median(im)).astype('f4')
    except Exception as ex: e['err']=repr(ex)[:80]
    out.append(e); time.sleep(.3)
    if k%25==24: pickle.dump(out,open(o+'.t','wb')); os.replace(o+'.t',o)
pickle.dump(out,open(o+'.t','wb')); os.replace(o+'.t',o); print('done',len(out))
