"""Download the three public files that the scripts in this folder need (about 19 MB) into <repo>/downloads."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "scripts"))
from common import DL, DOHERTY_RAW, VIZIER_VI25, get

for name, url in (("vi25.tsv", VIZIER_VI25),
                  ("merged_validation_data_2.csv", DOHERTY_RAW + "merged_validation_data_2.csv"),
                  ("Kp_ap_since_1932.txt", "https://kp.gfz.de/app/files/Kp_ap_since_1932.txt")):
    out = os.path.join(DL, name)
    if not os.path.exists(out):
        print("downloading", name); get(url, out=out)
    print(name, os.path.getsize(out), "bytes")
