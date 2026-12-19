import subprocess, os, time, urllib.parse
ids=[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,27,29,30,32,39,40,43,44,51,52,433,532,511,324,704,65,87,88,89,451,48,41,45,28,24,26,31,37]
for n in ids:
    fn=f'dl/hor/{n}.txt'
    if os.path.exists(fn) and os.path.getsize(fn)>5000: continue
    q=dict(format='text',COMMAND=f"'{n};'",OBJ_DATA="'NO'",MAKE_EPHEM="'YES'",EPHEM_TYPE="'OBSERVER'",CENTER="'675'",
      START_TIME="'1949-11-01'",STOP_TIME="'1957-02-01'",STEP_SIZE="'1 d'",QUANTITIES="'1,9'",ANG_FORMAT="'DEG'",CSV_FORMAT="'YES'")
    url='https://ssd.jpl.nasa.gov/api/horizons.api?'+urllib.parse.urlencode(q)
    subprocess.run(['curl','-s','-m','90','-o',fn,url]); time.sleep(0.5)
    print(n,os.path.getsize(fn),flush=True)
