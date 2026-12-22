"""SuperCOSMOS Sky Survey web extraction (catalogue + pixels), polite: caller controls concurrency; 4 tries"""
import urllib.request,urllib.parse,re,time,io,gzip
B="http://www-wfau.roe.ac.uk/sss/cgi-bin/"
UA={"User-Agent":"plate-copy-comparison/1.0 (low rate, cached)"}
def _get(u,data=None,timeout=300): return urllib.request.urlopen(urllib.request.Request(u,data=data,headers=UA),timeout=timeout).read()
def hms(ra,de):
    s=round(ra/15*3600*1000)%(86400*1000); h,s=divmod(s,3600000);m,s=divmod(s,60000)
    d=round(abs(de)*3600*100); dd,d=divmod(d,360000); dm,d=divmod(d,6000)
    return "%02d %02d %06.3f %s%02d %02d %05.2f"%(h,m,s/1000,'-' if de<0 else '+',dd,dm,d/100)
def _run(cgi,p,pat,tries=4,timeout=300):
    err=''
    for k in range(tries):
        try:
            t=_get(B+cgi,urllib.parse.urlencode(p).encode(),timeout).decode('latin1')
            m=re.search(pat,t)
            if m: return t,_get(m.group(1),timeout=timeout)
            err=re.sub(r'<[^>]+>',' ',t)[:300]
        except Exception as e: err=repr(e)
        time.sleep(3*(k+1))
    raise RuntimeError(err)
def cat(ra,de,size,north,subset=1,purge=0,blend=2,bright=0.0,faint=25.0,**k):
    return _run('obj.cgi',dict(coords=hms(ra,de),equinox=2,waveband=15 if north else 5,xsize=size,ysize=size,bright=bright,faint=faint,outequinox=2,outepoch='0.0',form=3,purge=purge,subset=subset,blend=blend,quality=99999999,ipair=3,ifcor=0),r"href='(http://www-wfau\.roe\.ac\.uk/sss/tmp/object/tempfiles/\d+\.fits\.gz)'",**k)
def pix(ra,de,size,north,**k):
    t,b=_run('pixel.cgi',dict(coords=hms(ra,de),equinox=2,size=size,waveband='A' if north else 'P',gif=0),r"href=(http://www-wfau\.roe\.ac\.uk/sss/tmp/pixel/tempfiles/\d+\.fits\.gz)",**k)
    m=re.search(r'POSS-I red plate E\s*(\d+)',t); return (int(m.group(1)) if m else -1),b
