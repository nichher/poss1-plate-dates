"""tiny SSA TAP client: tap.q(adql)->DataFrame, tap.up(adql, df)-> with inline VOTable upload"""
import urllib.request,urllib.parse,io,time,csv,uuid
import pandas as pd
URL="http://tap.roe.ac.uk/ssa/sync"
def _post(data,ct,tries=4,timeout=600):
    err=None
    for k in range(tries):
        try:
            r=urllib.request.Request(URL,data=data,headers={"Content-Type":ct,"User-Agent":"plate-copy-comparison/1.0"})
            t=urllib.request.urlopen(r,timeout=timeout).read().decode("utf-8","replace")
            if t.lstrip().startswith("<") : raise RuntimeError(t[:1500])
            return pd.read_csv(io.StringIO(t))
        except Exception as e:
            err=e; time.sleep(5*(k+1))
            if hasattr(e,'read'):
                err=RuntimeError(e.read()[:800])
    raise err
def q(adql,**k):
    return _post(urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=adql)).encode(),"application/x-www-form-urlencoded",**k)
def up(adql,df,name="t",**k):
    b=uuid.uuid4().hex
    f="".join('<FIELD name="%s" datatype="%s"/>'%(c,"long" if df[c].dtype.kind=="i" else "double") for c in df.columns)
    rows="".join("<TR>"+"".join("<TD>%s</TD>"%repr(v.item()) for v in r)+"</TR>" for r in df.to_records(index=False))
    vot='<?xml version="1.0"?><VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE name="%s">%s<DATA><TABLEDATA>%s</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'%(name,f,rows)
    parts=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=adql,UPLOAD=name+",param:"+name)
    body="".join('--%s\r\nContent-Disposition: form-data; name="%s"\r\n\r\n%s\r\n'%(b,a,v) for a,v in parts.items())
    body+='--%s\r\nContent-Disposition: form-data; name="%s"; filename="t.vot"\r\nContent-Type: application/x-votable+xml\r\n\r\n%s\r\n--%s--\r\n'%(b,name,vot,b)
    return _post(body.encode(),"multipart/form-data; boundary="+b,**k)
