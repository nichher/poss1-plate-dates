import xml.etree.ElementTree as ET, pandas as pd
def read(path):
    fields, cols = [], None
    for ev, el in ET.iterparse(path, events=("end",)):
        tag = el.tag.rsplit("}", 1)[-1]
        if tag == "FIELD": fields.append(el.get("name"))
        elif tag == "TR":
            if cols is None: cols = [[] for _ in fields]
            for c, td in zip(cols, el): c.append(td.text)
            el.clear()
        elif tag == "TABLEDATA": el.clear()
    return pd.DataFrame(dict(zip(fields, cols)))
