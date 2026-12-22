"""Harvard (DASCH DR7) exposures that cover each POSS-I field centre within +-2 h of the red plate. Metadata only, 1 query per plate, 1.2 s apart."""
import json,time,urllib.request,urllib.error,pandas as pd,os,sys
L=pd.read_csv('/home/claude/vasco/extra_plates/tables/plate_list.csv'); L=L[(L.band=='E')&L.t_start_ut.notna()]; F='/home/claude/vasco/extra_plates/simult/dasch_rows.jsonl'
done=set(json.loads(l)['plate'] for l in open(F)) if os.path.exists(F) else set(); bad=0
with open(F,'a') as f:
    for r in L.itertuples():
        if r.plate in done: continue
        t=pd.Timestamp(r.t_start_ut); a=(t-pd.Timedelta(hours=2)).strftime('%Y-%m-%dT%H:%M:%SZ'); b=(t+pd.Timedelta(hours=3)).strftime('%Y-%m-%dT%H:%M:%SZ')
        q=urllib.request.Request("https://api.starglass.cfa.harvard.edu/public/dasch/dr7/queryexps",data=json.dumps(dict(ra_deg=r.ra0,dec_deg=r.de0,midpoint_min=a,midpoint_max=b)).encode(),headers={"Content-Type":"application/json","Accept":"application/json","User-Agent":"poss1-plate-dates/1.0"})
        try: d=json.loads(urllib.request.urlopen(q,timeout=60).read()); assert isinstance(d,list); f.write(json.dumps(dict(plate=r.plate,rows=d))+'\n'); f.flush(); bad=0
        except urllib.error.HTTPError as e:
            print(r.plate,e.code,flush=True); bad+=1
            if e.code in(403,429): sys.exit('refused')
        except Exception as e: print(r.plate,e,flush=True); bad+=1
        if bad>8: sys.exit('stopping')
        time.sleep(1.2)
print('done')
