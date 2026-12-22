"""One polite anonymous TAP query at a time against APPLAUSE, with backoff. Returns CSV text path."""
import sys, time, urllib.request, urllib.parse, os
URL = "https://www.plate-archive.org/tap/sync"
def query(adql, path, tries=20, maxrec=200000):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "RESPONSEFORMAT": "csv", "FORMAT": "csv", "MAXREC": maxrec, "QUERY": adql}).encode()
    for i in range(tries):
        try:
            body = urllib.request.urlopen(urllib.request.Request(URL, data, {"User-Agent": "vasco-plate-test/0.1"}), timeout=420).read()
        except urllib.error.HTTPError as e:
            body = e.read()
            if e.code in (403, 429): raise SystemExit(f"refused {e.code}")
        except Exception as e:
            print("ERR", e, flush=True); time.sleep(30); continue
        if b'value="ERROR"' in body[:4000] or not body:
            msg = body[-300:].decode(errors="replace")
            print("retry", i, msg.replace("\n", " ")[-200:], flush=True)
            if "connection slots" not in msg and i >= 2: raise SystemExit("query error")
            time.sleep(60); continue
        open(path + ".part", "wb").write(body); os.replace(path + ".part", path); return path
    raise SystemExit("gave up")
