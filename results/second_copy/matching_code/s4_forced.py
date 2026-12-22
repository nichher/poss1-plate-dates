"""Forced aperture on scan B for pilot targets. resumable per plate -> work/forced/PLATE.pkl. Cutouts not kept, only 45x45 stamps. usage: s4_forced.py PLATE..."""
import sys;sys.path.insert(0,'/home/claude/vasco/copies/scripts')
from lib import *; import forced,time,pickle
K=json.load(open('/home/claude/vasco/copies/params.json')); r0=K['r0']; os.makedirs(W+'forced',exist_ok=True)
def inv(x,y,ra0,de0):
    x,y=np.radians(np.asarray(x)/3600),np.radians(np.asarray(y)/3600); d0=np.radians(de0); den=np.cos(d0)-y*np.sin(d0); return (ra0+np.degrees(np.arctan2(x,den)))%360,np.degrees(np.arctan2(np.sin(d0)+y*np.cos(d0),np.hypot(x,den)))
regs=pickle.load(open(W+'regs.pkl','rb')); S=pd.read_pickle(W+'stars.pkl'); M=pd.read_pickle(W+'pilot_marks.pkl')
MP=pd.read_csv('/home/claude/vasco/plates_matched.csv',skipinitialspace=True).set_index('name').POSS
def holes(n):
    d=f'{PW}shapes/{n}' if n in PILOT else f'{W}Ashapes/{n}'; o=[]
    for f in glob.glob(d+'/t_*.npz'):
        z=np.load(f)
        if int(z['skip']) or 'n_ra' not in z.files: continue
        o.append(np.c_[z['n_ra'],z['n_dec'],z['n_snr']])
    a=np.concatenate(o); x,y=tan(a[:,0],a[:,1],P.ra0[n],P.de0[n]); return np.c_[x,y,a[:,2]]
def go(n):
    f=f'{W}forced/{n}.pkl'
    if os.path.exists(f): return
    rng=np.random.default_rng(int(n[2:])+20261222); m=M[(M.name==n)&M.inB]; s=S[(S.plate==n)&S.inB].reset_index(drop=True); b,_=loadB(n); TB=cKDTree(b[['x','y']].values); g=regs[n]; T=[]
    sp=s[['x','y']].values; sp=sp+g(sp[:,0],sp[:,1]); TS=cKDTree(sp)
    un=m[m.d>=r0]; ma=m[m.d<r0]; 
    for kind,q in (('mark_un',un),('mark_m',ma.sample(min(25,len(ma)),random_state=1))): T+=[(kind,r.id,r.tx,r.ty,r.A_snr) for r in q.itertuples()]
    lo,hi=np.nanpercentile(m.A_snr,[5,95]) if m.A_snr.notna().sum()>5 else (8,60); q=s[(s.snr>lo)&(s.snr<hi)].sample(30,random_state=2); q2=sp[q.index]; T+=[('star',int(i),x,y,v) for i,(x,y),v in zip(q.index,q2,q.snr)]
    bl=m[['tx','ty']].values+rng.choice([-45,45],(len(m),2)); k=TB.query(bl)[0]>5; bl=bl[k][:15]; T+=[('blank',i,x,y,np.nan) for i,(x,y) in enumerate(bl)]
    h=holes(n); h=h[rng.permutation(len(h))[:15]]; hp=h[:,:2]+g(h[:,0],h[:,1]); T+=[('hole',i,x,y,-v) for i,((x,y),v) in enumerate(zip(hp,h[:,2]))]
    out=[]
    for kind,i,x,y,snr in T:
        ra,de=inv(x,y,P.ra0[n],P.de0[n]); r=dict(plate=n,kind=kind,id=i,x=x,y=y,A_snr=snr,own=False,dB=TB.query([x,y])[0])
        try: e,im,w,_=forced.cut(float(ra),float(de),2,P.de0[n]>2.6)
        except Exception as ex: r['err']=repr(ex)[:80]; out.append(r); continue
        r['own']=e==int(MP[n]); r['E']=e; px,py=map(float,w.wcs_world2pix(ra,de,0))
        if r['own'] and im.shape[0]>100:
            r.update(forced.measure(im,px,py,rng)); ix,iy=int(round(px)),int(round(py)); c=im[max(0,iy-30):iy+31,max(0,ix-30):ix+31]; r['st']=(c-np.median(im)).astype('f2') if abs(c).max()<6e4 else c.astype('f4')
            nb=[]; 
            for j in TS.query_ball_point([x,y],70):
                if np.hypot(*(sp[j]-[x,y]))<10: continue
                a,d=inv(*sp[j],P.ra0[n],P.de0[n]); u,v=map(float,w.wcs_world2pix(a,d,0)); f_=forced.ap(im,forced.ndi.uniform_filter(im,3),u,v)[0]
                if np.isfinite(f_): nb.append((s.snr[j],f_,s.fwhm[j]))
            r['nbs']=nb
        out.append(r); time.sleep(.3)
    pickle.dump(out,open(f+'.t','wb')); os.replace(f+'.t',f); print(n,len(out),pd.Series([r['kind'] for r in out if r['own']]).value_counts().to_dict(),flush=True)
for n in sys.argv[1:]: go(n)
