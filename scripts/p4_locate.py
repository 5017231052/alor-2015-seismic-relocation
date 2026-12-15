"""Lokasi absolut NonLinLoc dengan model 1D minimum + koreksi stasiun (LOCDELAY, 2 iterasi), QC kualitas, magnitudo lokal."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nll
from p3_velmodel import nll_picks
OUT = os.environ.get('OUT', '/home/claude/ws3/out'); WORK = os.environ.get('WORK', '/home/claude/ws3/nllwork')
EV = json.load(open(f'{OUT}/events_assoc.json')); VM = json.load(open(f'{OUT}/velmodel.json')); sta = json.load(open(f'{OUT}/stations.json'))
w = f'{WORK}/final'; os.makedirs(w, exist_ok=True)
nll.build_times(w, VM['best']['layers'], VM['vpvs'], sta)
delays = {}
for it in range(3):                                   # iterasi 0 tanpa koreksi, 1-2 dengan koreksi stasiun
    loc, newd = nll.locate(w, [nll_picks(e) for e in EV], name='alor', delays=delays, vpvs=VM['vpvs'])
    rms = np.mean([r['rms'] for r in loc if r.get('status')]); print('iterasi', it, 'RMS rata-rata', round(rms, 3), flush=True)
    delays = newd
json.dump({f'{k}.{ph}': v for (k, ph), v in delays.items()}, open(f'{OUT}/station_delays.json', 'w'), indent=1)

def quality(r):
    nP = sum(k.endswith('.P') for k in r['picks']); nS = sum(k.endswith('.S') for k in r['picks'])
    r['nP'], r['nS'] = nP, nS
    if r['gap'] <= 180 and r['sh'] <= 5 and r['sz'] <= 10 and r['rms'] <= 0.5 and nP >= 6: return 'A'
    if r['gap'] <= 270 and r['sh'] <= 15 and r['sz'] <= 30 and r['rms'] <= 1.0 and nP >= 4: return 'B'
    return 'C'
out = []
for e, r in zip(EV, loc):
    if not r.get('status'): continue
    r['quality'] = quality(r); r['pyocto_idx'] = e['idx']; r['prob'] = {f'{s}.{ph}': p for s, ph, t, p in e['picks']}
    out.append(r)
json.dump(out, open(f'{OUT}/nll_events.json', 'w'))
q = [r['quality'] for r in out]
print('terlokasi', len(out), 'A', q.count('A'), 'B', q.count('B'), 'C', q.count('C'))
