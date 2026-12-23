"""Second check of the main numbers, written separately. Uses only the Python standard library and imports nothing from the
other scripts. Different choices on purpose: own Moon cut, ranks and geometric means, whole nights shuffled within a year."""
import csv, math, os, random
from collections import defaultdict
from datetime import date, datetime, timedelta

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..")
DL, DATA = os.path.join(ROOT, "downloads"), os.path.join(ROOT, "data")
DAY = timedelta(days=1); random.seed(5)

kp = {}
for line in open(os.path.join(DL, "Kp_ap_since_1932.txt")):
    f = line.split()
    if line[0] != "#" and "1949" <= f[0] <= "1957":
        kp[datetime(int(f[0]), int(f[1]), int(f[2]), int(float(f[3])))] = float(f[7])
top = defaultdict(float)
for t, v in kp.items():
    top[t.date()] = max(top[t.date()], v)

rows = list(csv.DictReader(open(os.path.join(DL, "merged_validation_data_2.csv"))))
count = {date.fromisoformat(r["Date"]): int(r["Total_Transients"]) for r in rows}
window = {date.fromisoformat(r["Date"]) for r in rows if int(float(r["Nuclear_Testing_YN_Window_Plus_Minus_1_Day"]))}

lines = [l.rstrip("\n").split("\t") for l in open(os.path.join(DL, "vi25.tsv")) if l.strip() and l[0] != "#"]
col = {n: i for i, n in enumerate(lines[0])}
fix = {129: date(1953, 2, 13), 99: date(1955, 5, 16)}               # nights misprinted in the log
evening = [fix.get(int(r[col["MLP"]])) or date.fromisoformat(r[col["Obs"]].strip()) for r in lines[3:]
           if r[col["MLP"]].strip() and int(r[col["MLP"]]) <= 937 and float(r[col["_DEB1950"]]) >= -3.3]
log_ev, log_ut = set(evening), {d + DAY for d in evening}
plates = [(datetime.fromisoformat(r["corrected_time_utc"]), float(r["vi25_exposure_min"]), int(r["n_transients"]))
          for r in csv.DictReader(open(os.path.join(DATA, "plate_times_corrected.csv")))]
corrected = {t.date() for t, _, _ in plates}; published = {d for d, n in count.items() if n}
print(f"survey plates {len(evening)}, evenings {len(log_ev)}, listed plates {len(plates)}")
print(f"evenings with a survey plate that are published transient days (as evening or next day): {sum(e in published or e + DAY in published for e in log_ev)} of {len(log_ev)}")

def far_from_full_moon(d):                                          # drops a quarter of the lunation, centred on full Moon
    x = ((datetime(d.year, d.month, d.day) - datetime(1950, 4, 2, 20, 49)).total_seconds() / 86400 + 14.765) % 29.530589 - 14.765
    return abs(x) > 3.69

def group(d):
    k = max(top[d - i * DAY] for i in range(3)); return 0 if k < 5 else min(int(k), 8) - 4

used = [d for d in count if far_from_full_moon(d)]; print("days kept:", len(used))
for name, on in (("published transient days", published), ("plate log, evening date", log_ev), ("corrected transient days", corrected), ("plate log, UT date", log_ut)):
    n, x = [0] * 5, [0] * 5
    for d in used:
        g = group(d); n[g] += 1; x[g] += d in on
    p = sum(x) / sum(n); s = (0, 5, 6, 7, 8.5)
    z = sum(a * (b - c * p) for a, b, c in zip(s, x, n)) / math.sqrt(p * (1 - p) * (sum(c * a * a for a, c in zip(s, n)) - sum(c * a for a, c in zip(s, n)) ** 2 / sum(n)))
    a, c = sum(d in on for d in window), sum(d in on for d in count if d not in window)
    print(f"{name:26s} days {n} positive {x} trend z {z:.2f} | nuclear window relative risk {a / len(window) / (c / (len(count) - len(window))):.2f}")

def kp72(t, e):
    q = t + timedelta(minutes=e); q = datetime(q.year, q.month, q.day, q.hour // 3 * 3); return max(kp[q - timedelta(hours=3 * i)] for i in range(24))

rec = [((t - timedelta(hours=20)).date(), t.year, kp72(t, e), math.log(n), t.date() in window if t.date() in count else None) for t, e, n in plates]
by_night = defaultdict(list)
for r in rec: by_night[r[0]].append(r)

def ratio(rs, flag):
    rs = [r for r in rs if flag(r) is not None]
    a = [r[3] for r in rs if flag(r)]; b = [r[3] for r in rs if not flag(r)]; return math.exp(sum(a) / len(a) - sum(b) / len(b))

for name, flag in (("plates after Kp >= 5 / other plates", lambda r: r[2] >= 5), ("plates in nuclear window / other plates", lambda r: r[4])):
    bs = sorted(ratio([r for n in random.choices(list(by_night), k=len(by_night)) for r in by_night[n]], flag) for _ in range(2000))
    print(f"geometric mean entries, {name}: {ratio(rec, flag):.2f} (95% by redrawing nights {bs[50]:.2f} to {bs[1949]:.2f})")

def ranks(v):
    pos = defaultdict(list)
    for i, x in enumerate(sorted(v)): pos[x].append(i)
    return [sum(pos[x]) / len(pos[x]) for x in v]

def within_year(v):
    m = defaultdict(list)
    for x, r in zip(v, rec): m[r[1]].append(x)
    return [x - sum(m[r[1]]) / len(m[r[1]]) for x, r in zip(v, rec)]

def corr(a, b):
    return sum(x * y for x, y in zip(a, b)) / math.sqrt(sum(x * x for x in a) * sum(y * y for y in b))

y = within_year(ranks([r[3] for r in rec])); r0 = corr(y, within_year(ranks([r[2] for r in rec])))
night_kp = {n: max(r[2] for r in v) for n, v in by_night.items()}; years = defaultdict(set)
for r in rec: years[r[1]].add(r[0])
hits = 0
for _ in range(1000):
    new = {}
    for yy, ns in years.items():
        ns = sorted(ns); q = random.sample(ns, len(ns)); new.update({(yy, a): night_kp[b] for a, b in zip(ns, q)})
    hits += abs(corr(y, within_year(ranks([new[r[1], r[0]] for r in rec])))) >= abs(r0)
print(f"rank correlation of entries and Kp (72 h) within years: {r0:.3f}, p {(hits + 1) / 1001:.2f} (nights shuffled within years)")
