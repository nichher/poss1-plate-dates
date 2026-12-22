"""Plain version of image_check for the email: first 8 of the same random 20 (no hand-picking)."""
src=open('WORKDIR/scripts/i1_images.py').read().split('rows=[]; fig,ax')[0]; exec(src)
N=8; fig,ax=plt.subplots(3,N,figsize=(12,5.6)); dates=[]
lab=["1955 photo,\nlisted position","1991 photo,\nsame listed position","1991 photo,\ncorrected position"]
for i,r in M.head(N).iterrows():
    a,d,ca,cd=r.list_ra_deg,r.list_dec_deg,r.corrected_ra_deg,r.corrected_dec_deg
    e,he=eso(a,d); g,hg=get(a,d,S,'poss2ukstu_red'); dates.append((str(he.get('DATE-OBS'))[:10],str(hg.get('DATE-OBS'))[:10]))
    for q,(im,h,x,y,px) in enumerate(((e,he,*pix(he,a,d,True),1.7),(g,hg,*pix(hg,a,d,True),1.01),(g,hg,*pix(hg,ca,cd,True),1.01))):
        k=int(round(20/px)); z=np.pad(im,k+2,mode='edge'); xi,yi=int(round(x))+k+2,int(round(y))+k+2; t=z[yi-k:yi+k+1,xi-k:xi+k+1]; A=ax[q,i]
        A.imshow(t,cmap='gray_r',origin='lower',vmin=np.percentile(im,5),vmax=np.percentile(im,99.7),interpolation='nearest'); A.set_xticks([]);A.set_yticks([])
        A.add_patch(plt.Circle((k+x-round(x),k+y-round(y)),3/px,fill=False,ec='#d62728',lw=1.6))
        if i==0: A.set_ylabel(lab[q],fontsize=12,rotation=0,ha='right',va='center',labelpad=8)
    ax[0,i].set_title(f'off by {r.separation_arcsec:.0f}"',fontsize=12)
fig.suptitle('Eight "vanished" marks from plate XE524: the stars are still there, a few arcseconds away',fontsize=15,x=.01,ha='left')
fig.text(.01,.015,'Each box is about 40 arcseconds wide. Red circle: the position being tested. The first 8 of 20 entries picked at random. Images: Digitized Sky Survey.',fontsize=11)
fig.subplots_adjust(left=.165,right=.995,top=.86,bottom=.07,wspace=.05,hspace=.05); fig.savefig('WORKDIR/vanished_stars_still_there.png',dpi=130); print(dates)
