"""VizieR (CfA mirror) cone queries, one at a time, cached gzip TSV."""
import gzip, io, os, time, urllib.request, urllib.parse, numpy as np, pandas as pd
def cone(source, ra, dec, rad_deg, cols, cons, path, mx=200000):
    if not os.path.exists(path):
        q = [("-source", source), ("-c", f"{ra:.6f} {dec:+.6f}"), ("-c.rd", f"{rad_deg:.4f}"), ("-out.max", str(mx)), ("-out", ",".join(cols))] + list(cons.items())
        url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(q, safe=",")
        for i in range(5):
            try:
                b = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "vasco-plate-test/0.1"}), timeout=280).read(); break
            except Exception as e:
                print("ERR", e); time.sleep(20)
        else: raise SystemExit("vizier failed")
        with gzip.open(path, "wb") as f: f.write(b)
        time.sleep(2)
    lines = [l for l in gzip.open(path, "rt", errors="replace").read().split("\n") if l and not l.startswith("#")]
    if len(lines) < 4: return pd.DataFrame(columns=cols)
    head = lines[0].split("\t"); body = lines[3:]
    d = pd.read_csv(io.StringIO("\n".join(body)), sep="\t", names=head, dtype=str)
    assert len(d) < mx, "truncated"
    return d
