"""Relokasi double-difference HypoDD (Waldhauser & Ellsworth, 2000) untuk event kualitas A/B, data selisih waktu katalog (ph2dt)."""
import os, sys, json, subprocess, numpy as np
from obspy import UTCDateTime as U
OUT = os.environ.get('OUT', '/home/claude/ws3/out'); DD = os.environ.get('DDBIN', '/home/claude/tools/HypoDD/src')
W = os.environ.get('DDWORK', '/home/claude/ws3/hypodd'); os.makedirs(W, exist_ok=True)
EV = [r for r in json.load(open(f'{OUT}/nll_events.json')) if r['quality'] in 'AB']
VM = json.load(open(f'{OUT}/velmodel.json')); sta = json.load(open(f'{OUT}/stations.json'))
wt = lambda p: 1.0 if p >= 0.8 else (0.5 if p >= 0.5 else 0.25)
with open(f'{W}/station.dat', 'w') as f:
    for s, (la, lo, el) in sta.items(): f.write(f'{s:<6} {la:10.5f} {lo:11.5f}\n')
with open(f'{W}/phase.dat', 'w') as f:
    for i, r in enumerate(EV, 1):
        r['dd_id'] = i; t = U(r['ot'])
        f.write(f"# {t.year} {t.month:2d} {t.day:2d} {t.hour:2d} {t.minute:2d} {t.second + t.microsecond / 1e6:6.2f} {r['lat']:9.4f} {r['lon']:10.4f} {max(r['depth'], 0.5):7.2f} {r.get('ML') or 0:4.1f} {r['sh']:5.2f} {r['sz']:5.2f} {r['rms']:5.2f} {i:9d}\n")
        for k, tp in r['picks'].items():
            s, ph = k.split('.')
            f.write(f'{s:<6} {U(tp) - t:8.3f} {wt(r["prob"].get(k, 0.5)):6.3f}   {ph}\n')
open(f'{W}/ph2dt.inp', 'w').write("""* ph2dt.inp
station.dat
phase.dat
*MINWGHT MAXDIST MAXSEP MAXNGH MINLNK MINOBS MAXOBS
   0      250     10     10     8      8      40
""")
r = subprocess.run(f'{DD}/ph2dt/ph2dt ph2dt.inp', cwd=W, shell=True, capture_output=True, text=True, errors='replace'); print(r.stdout[-600:])
lay = VM['best']['layers']
tops = ' '.join(f'{z:.2f}' for z, v in lay) + ' -9'; vels = ' '.join(f'{v:.2f}' for z, v in lay) + ' -9'; rat = ' '.join(f"{VM['vpvs']:.3f}" for _ in lay) + ' -9'
open(f'{W}/hypoDD.inp', 'w').write(f"""hypoDD_2
*--- input

dt.ct
event.sel
station.dat
*--- output
hypoDD.loc
hypoDD.reloc
hypoDD.sta
hypoDD.res
hypoDD.src
*--- IDAT IPHA DIST
    2     3     250
*--- OBSCC OBSCT MINDIST MAXDIST MAXGAP
     0     8     -999    -999    -999
*--- ISTART ISOLV IAQ NSET
    2      2     1     3
*--- NITER WTCCP WTCCS WRCC WDCC WTCTP WTCTS WRCT WDCT DAMP
  5   -9  -9  -9  -9   1.0  0.5  -9   -9   60
  5   -9  -9  -9  -9   1.0  0.5   8   10   60
  5   -9  -9  -9  -9   1.0  0.5   6    8   60
*--- IMOD
1
{tops}
{vels}
{rat}
*--- CID
    0
*--- ID
""")
if not os.path.exists(f'{W}/event.sel'): os.symlink(f'{W}/event.dat', f'{W}/event.sel')
r = subprocess.run(f'{DD}/hypoDD/hypoDD hypoDD.inp', cwd=W, shell=True, capture_output=True, text=True, errors='replace'); print(r.stdout[-1500:])
rel = {}
for l in open(f'{W}/hypoDD.reloc'):
    f = l.split()
    rel[int(f[0])] = dict(lat=float(f[1]), lon=float(f[2]), depth=float(f[3]), ex=float(f[7]) / 1000, ey=float(f[8]) / 1000, ez=float(f[9]) / 1000,
                          ot=str(U(int(f[10]), int(f[11]), int(f[12]), int(f[13]), int(f[14])) + float(f[15])), nct=int(f[19]) + int(f[20]), rct=round(float(f[22]) * 1000, 1), cid=int(f[23]))
allev = json.load(open(f'{OUT}/nll_events.json')); idmap = {r['ot']: r['dd_id'] for r in EV}
for r in allev:
    i = idmap.get(r['ot'])
    if i in rel: r['dd'] = rel[i]
json.dump(allev, open(f'{OUT}/nll_events.json', 'w'))
print('event A/B', len(EV), 'terelokasi HypoDD', len(rel))
