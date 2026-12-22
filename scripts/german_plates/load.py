import gzip, numpy as np, pandas as pd, xml.etree.ElementTree as ET
def votable(path):
    fields, cols = [], None
    with gzip.open(path, "rb") as fh:
        for ev, el in ET.iterparse(fh, events=("end",)):
            tag = el.tag.rsplit("}", 1)[-1]
            if tag == "FIELD": fields.append(el.get("name"))
            elif tag == "INFO" and el.get("value") == "OVERFLOW": raise RuntimeError("overflow " + path)
            elif tag == "TR":
                if cols is None: cols = [[] for _ in fields]
                for c, td in zip(cols, el): c.append(td.text)
                el.clear()
    d = pd.DataFrame(dict(zip(fields, cols or [[] for _ in fields])))
    for c in d.columns:
        if c not in ("source_id", "gaiaedr3_id"): d[c] = pd.to_numeric(d[c], errors="coerce")
    return d
def plate(pid, root="dl/src"):
    c = votable(f"{root}/{pid}_calib.csv.gz"); r = votable(f"{root}/{pid}_raw.csv.gz")
    return r.drop(columns=["model_prediction"]).merge(c, on="source_id", how="left"), len(r), len(c)
