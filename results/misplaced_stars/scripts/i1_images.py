"""20 random misplaced XE524 rows on the images: ESO DSS1 (header as served), STScI DSS1, STScI DSS2-red. S/N of the brightest pixel (0.8-px smoothed) within 2.5" of list and corrected position."""
import sys;sys.path.insert(0,'WORKDIR/scripts')
from c1_dss import *; from c5_eso import sx; from common import C2R; from astropy.wcs import WCS; from scipy import ndimage as ndi, optimize
import warnings;warnings.filterwarnings('ignore'); import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
M=pd.read_csv('WORKDIR/misplaced_rows.csv'); M=M[M.plate=='XE524'].sample(20,random_state=20261222).reset_index(drop=True); S=2.5
def eso(ra,de):
    f=f'{W}eso_{ra:.5f}_{de:+.5f}.fits'
    if not os.path.exists(f):
        for k in range(4):
            try: r=requests.get('https://archive.eso.org/dss/dss/image',params={'ra':sx(ra,1),'dec':sx(de,0),'equinox':'J2000','name':'','x':S,'y':S,'Sky-Survey':'DSS1','mime-type':'download-fits','statsmode':'WEBFORM'},timeout=60); r.raise_for_status(); fits.open(io.BytesIO(r.content))[0].header; open(f,'wb').write(r.content); break
            except Exception as e: time.sleep(4)
    h=fits.open(f)[0]; return h.data.astype(float),h.header
def pix(h,ra,de,amd):
    if not amd: return WCS(h,naxis=2).all_world2pix([[ra,de]],0)[0]
    def g(v): a,d=platepos(h,v[0],v[1]); return [((a-ra+180)%360-180)*3600*np.cos(np.radians(de)),(d-de)*3600]
    return optimize.fsolve(g,[h['NAXIS1']/2,h['NAXIS2']/2])
def sn(im,x,y,r):
    s=ndi.gaussian_filter(im,.8); b=np.median(s); sd=1.4826*np.median(abs(s-b)); Y,X=np.indices(im.shape); m=np.hypot(X-x,Y-y)<=r; return (s[m].max()-b)/sd if m.any() else np.nan
rows=[]; fig,ax=plt.subplots(6,20,figsize=(30,10)); ax=ax.reshape(6,20)
for i,r in M.iterrows():
    a,d,ca,cd=r.list_ra_deg,r.list_dec_deg,r.corrected_ra_deg,r.corrected_dec_deg; o=dict(list_row_id=r.list_row_id,shift=r.separation_arcsec,G=r.gaia_g_mag)
    for j,(nm,(im,h)) in enumerate((('eso1',eso(a,d)),('stsci1',get(a,d,S)),('dss2',get(a,d,S,'poss2ukstu_red')))):
        px=1.01 if nm=='dss2' else 1.7; pl=pix(h,a,d,True); pc=pix(h,ca,cd,True); o[nm+'_region']=str(h.get('REGION')).strip(); o[nm+'_list']=round(sn(im,*pl,2.5/px),1); o[nm+'_corr']=round(sn(im,*pc,2.5/px),1)
        for q,(x,y) in enumerate((pl,pc)):
            k=int(round(20/px)); z=np.pad(im,k+2,mode='edge'); xi,yi=int(round(x))+k+2,int(round(y))+k+2; t=z[yi-k:yi+k+1,xi-k:xi+k+1]; A=ax[2*j+q,i]; A.imshow(t,cmap='gray_r',origin='lower',vmin=np.percentile(im,5),vmax=np.percentile(im,99.7)); A.set_xticks([]);A.set_yticks([]); A.add_patch(plt.Circle((k+x-round(x),k+y-round(y)),3/px,fill=False,ec='r',lw=.8))
            if i==0: A.set_ylabel(f"{nm}\n{['list','corrected'][q]}",fontsize=9)
    ax[0,i].set_title(f"{r.list_row_id}\n{r.separation_arcsec}\"",fontsize=8); rows.append(o)
O=pd.DataFrame(rows); O.to_csv('WORKDIR/image_check.csv',index=False); fig.tight_layout(); fig.savefig('WORKDIR/image_check.png',dpi=65); print(O.to_string())
