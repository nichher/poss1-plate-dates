import numpy as np,pandas as pd,json,glob,os
from scipy.spatial import cKDTree
W='/home/claude/vasco/copies/work/'; PW='/home/claude/vasco/purity/work/'
P=pd.read_csv('/home/claude/vasco/plates.csv').set_index('name')
PILOT=open(PW+'pilot.txt').read().split(); RAND=open(W+'random12.txt').read().split()
def tan(ra,de,ra0,de0):
    r,d,r0,d0=map(np.radians,(ra,de,ra0,de0)); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(r-r0)
    return np.degrees(np.cos(d)*np.sin(r-r0)/c)*3600,np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(r-r0))/c)*3600
def loadA(n):
    """our DSS detections on plate n, isolated, S/N>=8; None if tiles missing"""
    d=f'{PW}shapes/{n}' if n in PILOT else f'{W}Ashapes/{n}'; F=sorted(glob.glob(d+'/t_*.npz')); o=[]
    for f in F:
        z=np.load(f)
        if int(z['skip']) or 'p_ra' not in z.files: continue
        o.append(np.c_[z['p_ra'],z['p_dec'],z['p_snr'],z['p_peak'],z['p_npix'],z['p_fwhm'],z['p_elong'],z['p_X'],z['p_Y']])
    if not o: return None,0
    a=pd.DataFrame(np.concatenate(o),columns='ra dec snr peak npix fwhm elong X Y'.split()); a['x'],a['y']=tan(a.ra.values,a.dec.values,P.ra0[n],P.de0[n])
    T=cKDTree(a[['x','y']].values); pr=T.query_pairs(2.,output_type='ndarray'); drop=np.unique(pr[:,1]) if len(pr) else []; return a.drop(index=drop).reset_index(drop=True),len(F)
def loadB(n,mode='full'):
    z=np.load(f'{W}B{mode}/{n}.npz')
    if 'pos' not in z.files:
        b=pd.DataFrame({c:z[c].astype(float) for c in ('R','area','cls','n01','blend','qual')}); b.R/=100; b.n01/=10; b['ra']=z['ra']/3.6e5; b['dec']=np.cumsum(z['dec'])/3.6e5; b['x'],b['y']=tan(b.ra.values,b.dec.values,P.ra0[n],P.de0[n]); b['aI']=b['bI']=0.; return b,json.loads(str(z['info']))
    b=pd.DataFrame(z['v'],columns='R area aI bI cls n01 blend qual'.split()); b['ra'],b['dec']=z['pos'].T; b['x'],b['y']=tan(b.ra.values,b.dec.values,P.ra0[n],P.de0[n]); return b,json.loads(str(z['info']))
def untan_(x,y,ra0,de0):
    x,y=np.radians(x),np.radians(y);d0=np.radians(de0);den=np.cos(d0)-y*np.sin(d0)
    return (ra0+np.degrees(np.arctan2(x,den)))%360,np.degrees(np.arctan2(np.sin(d0)+y*np.cos(d0),np.hypot(x,den)))
def covered(n,ra,de,margin=60):
    """position inside one of the nine fetched 132' boxes (they leave small gaps at the junctions at high Dec)"""
    ra,de=np.asarray(ra),np.asarray(de); k=np.zeros(len(ra),bool)
    for i in (-1,0,1):
        for j in (-1,0,1):
            r,d=untan_(i*2.15,j*2.15,P.ra0[n],P.de0[n]); x,y=tan(ra,de,float(r),float(d)); k|=(abs(x)<66*60-margin)&(abs(y)<66*60-margin)
    return k
def gaia(n):
    z=np.load(f'{W}gaia/{n}.npz'); a,b=z['a'],z['b']; dt=float(P.tmid_iso[n][:4])+.5-2016; de=a[:,1]+b[:,1]*dt/3.6e6; ra=a[:,0]+b[:,0]*dt/3.6e6/np.cos(np.radians(a[:,1])); x,y=tan(ra,de,P.ra0[n],P.de0[n])
    g=pd.DataFrame(dict(x=x,y=y,G=b[:,2])); T=cKDTree(g[['x','y']].values); g['iso']=T.query(g[['x','y']].values,k=2)[0][:,1]>12; return g
def D(x,y): 
    u,v=x/11700,y/11700; return np.stack([u**i*v**j for i in range(4) for j in range(4-i)],1)
class Reg:
    """offset (dx,dy) as cubic polynomial + 0.6-deg cell medians of the residual, robust"""
    def __init__(s,x,y,dx,dy):
        k=np.ones(len(x),bool); d=np.c_[dx,dy]; 
        for _ in range(6): s.c=np.linalg.lstsq(D(x[k],y[k]),d[k],rcond=None)[0]; r=d-D(x,y)@s.c; q=np.hypot(*r.T); k=q<max(1.,3*np.median(q[k]))
        cx=np.arange(-6,7)*2160.; T=cKDTree(np.c_[x[k],y[k]]); s.cell={}
        g=np.array([(a,b) for a in cx for b in cx]); s.g=g; s.v=np.array([np.median(r[k][i],0) if len(i:=T.query_ball_point(p,1600))>=15 else (0,0) for p in g]).reshape(13,13,2); s.rms=np.median(q[k])
        from scipy.interpolate import RegularGridInterpolator as RI; s.f=RI((cx,cx),s.v,bounds_error=False,fill_value=0)
    def __call__(s,x,y): return D(x,y)@s.c+s.f(np.c_[x,y])
