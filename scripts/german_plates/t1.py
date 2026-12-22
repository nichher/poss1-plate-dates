import sys, time; sys.path.insert(0, sys.argv[1]); from tap import query; import pandas as pd
pid = open(sys.argv[2]+"/testplate").read().split()[0]
t=time.time(); query(f"select top 40 * from applause_dr4.source_calib where plate_id = {pid}", sys.argv[2]+"/test.out"); print(time.time()-t)
print(open(sys.argv[2]+"/test.out").read()[:5000])
