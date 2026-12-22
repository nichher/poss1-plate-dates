import pandas as pd, subprocess
L = pd.read_csv("tables/stage1_leftovers.csv").head(3)
args = ["curl","-sS","-m","200","https://vizier.cfa.harvard.edu/viz-bin/asu-tsv","--data-urlencode","-source=I/355/gaiadr3","--data-urlencode","-c=<<===="]
for a, b in zip(L.ra, L.dec): args += ["--data-urlencode", f"-c={a:.6f} {b:+.6f}"]
args += ["--data-urlencode","-c=====","--data-urlencode","-c.rs=60","--data-urlencode","-out.max=20","--data-urlencode","-out=_q,RA_ICRS,DE_ICRS,Gmag"]
p = subprocess.run(args, capture_output=True, text=True)
print(len(p.stdout), p.stderr); print("\n".join(l for l in p.stdout.split("\n") if not l.startswith("#"))[:1200]); print(L[["ra","dec"]])
