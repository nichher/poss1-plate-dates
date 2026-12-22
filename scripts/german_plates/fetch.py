"""Fetch source tables for allowlisted plates only (dev sample). One query at a time."""
import sys, time, os; sys.path.insert(0, sys.argv[1]); from tap import query; import pandas as pd
npairs = int(sys.argv[2])
allow = set(pd.read_csv("tables/allow.csv").plate_id)
P = pd.read_csv("tables/pairs.csv").head(npairs); os.makedirs("dl/src", exist_ok=True)
for a, b in P.values:
    for pid in (int(a), int(b)):
        assert pid in allow, "plate not on the unshadowed allowlist"
        for name, q in [("calib", "select source_id,solution_num,annular_bin,dist_edge,sextractor_flags,model_prediction,ra_icrs,dec_icrs,natmag,natmag_error,phot_calib_flags,gaiaedr3_id,gaiaedr3_dist,match_radius,nn_dist from applause_dr4.source_calib where plate_id = %d"),
                        ("raw", "select source_id,x_source,y_source,a_source,b_source,theta_source,flux_radius,isoarea,flux_max,flag_rim,flag_clean,model_prediction,scan_id,process_id from applause_dr4.source where plate_id = %d")]:
            fn = f"dl/src/{pid}_{name}.csv"
            if os.path.exists(fn) or os.path.exists(fn + ".gz"): continue
            t = time.time(); query(q % pid, fn, tries=200)
            with open(fn) as f: n = sum(1 for _ in f) - 1
            os.system(f"gzip -f {fn}")
            print(time.strftime("%T"), pid, name, n, round(time.time() - t, 1), flush=True); time.sleep(3)
