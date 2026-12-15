"""Diagram Wadati (Vp/Vs) dan model kecepatan 1D minimum: model berlapis yang memberi RMS total terkecil
untuk event terbaik (konsep VELEST, dicari dengan grid search dan NonLinLoc)."""
import os, sys, json, itertools, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nll
from obspy import UTCDateTime as U
OUT = os.environ.get('OUT', '/home/claude/ws3/out'); WORK = os.environ.get('WORK', '/home/claude/ws3/nllwork')

def load_events():
    """event PyOcto + pick terasosiasi -> list dict(time, picks=[(sta, phase, time, prob)])"""
    ev = pd.read_csv(f'{OUT}/pyocto_events.csv'); a = pd.read_csv(f'{OUT}/pyocto_assign.csv')
    pk = pd.read_csv(f'{OUT}/picks_phasenet.csv'); pk['pick_idx'] = np.arange(len(pk))
    a = a[['event_idx', 'pick_idx']].merge(pk, on='pick_idx')
    out = []
    for idx, g in a.groupby('event_idx'):
        e = ev[ev['idx'] == idx].iloc[0]
        g = g.sort_values('prob', ascending=False).drop_duplicates(['station', 'phase'])
        out.append(dict(idx=int(idx), t0=e['time_utc'], lat0=float(e['latitude']), lon0=float(e['longitude']), z0=float(e['depth']),
                        picks=[(r.station, r.phase, r.time, float(r.prob)) for r in g.itertuples()]))
    return sorted(out, key=lambda e: e['t0'])

def err(prob): return 0.05 if prob >= 0.8 else (0.1 if prob >= 0.5 else 0.2)
def nll_picks(e): return [(s, ph, t, err(p)) for s, ph, t, p in e['picks']]

if __name__ == '__main__':
    EV = load_events(); json.dump(EV, open(f'{OUT}/events_assoc.json', 'w'))
    sta = json.load(open(f'{OUT}/stations.json'))
    # ---------- Wadati: (tS - tP) terhadap (tP - t0) dari stasiun yang punya P dan S
    pts = []
    for e in EV:
        P = {s: U(t) for s, ph, t, p in e['picks'] if ph == 'P' and p >= 0.5}; S = {s: U(t) for s, ph, t, p in e['picks'] if ph == 'S' and p >= 0.5}
        both = [s for s in P if s in S]
        if len(both) >= 4:
            tp = np.array([P[s] - U(e['t0']) for s in both]); sp = np.array([S[s] - P[s] for s in both])
            k = np.polyfit(tp, sp, 1)[0]                        # kemiringan per event (bebas origin time)
            if 0.4 < k < 1.2: pts.append((float(k), [(float(a), float(b)) for a, b in zip(tp, sp)]))
    ks = np.array([p[0] for p in pts]); vpvs = float(1 + np.median(ks))
    json.dump(dict(vpvs=vpvs, n_event=len(pts), k_iqr=[float(np.percentile(ks, 25)), float(np.percentile(ks, 75))],
                   points=[q for p in pts[:400] for q in p[1]], n=len(pts), slopes=[float(1 + k) for k in ks],
                   examples=[dict(tp=[a for a, b in p[1]], ts_tp=[b for a, b in p[1]]) for p in pts[::max(1, len(pts) // 60)][:60]]), open(f'{OUT}/wadati.json', 'w'))
    print('Vp/Vs Wadati', round(vpvs, 3), 'dari', len(pts), 'event')
    # ---------- subset event terbaik untuk pencarian model
    good = [e for e in EV if sum(ph == 'P' for _, ph, _, p in e['picks'] if p >= 0.5) >= 6 and sum(ph == 'S' for _, ph, _, p in e['picks'] if p >= 0.5) >= 2]
    good = sorted(good, key=lambda e: -len(e['picks']))[:300]; good = sorted(good, key=lambda e: e['t0'])
    print('subset', len(good))
    models = [('iasp91 (awal)', [(0, 5.8), (20, 6.5), (35, 8.04)])]
    for v1, v2, zm in itertools.product((5.2, 5.4, 5.6, 5.8), (6.1, 6.3, 6.5), (30, 35, 40)):
        models.append((f'Vp1={v1}, Vp2={v2}, Moho={zm} km', [(0, v1), (12, v2), (zm, 8.0)]))
    res = []
    for k, (name, lay) in enumerate(models):
        w = f'{WORK}/m{k:02d}'; os.makedirs(w, exist_ok=True)
        nll.build_times(w, lay, vpvs, sta)
        loc, _ = nll.locate(w, [nll_picks(e) for e in good], name='sub', vpvs=vpvs)
        ok = [r for r in loc if r.get('status')]
        rms = float(np.mean([r['rms'] for r in ok])); z0 = float(np.mean([r['depth'] <= 0.5 for r in ok]))
        res.append(dict(name=name, layers=lay, rms=rms, n=len(ok), frac_surface=z0, zmed=float(np.median([r['depth'] for r in ok]))))
        print(name, round(rms, 3), len(ok), 'z0', round(z0, 2), flush=True)
    best = min(res[1:], key=lambda r: r['rms'])
    json.dump(dict(vpvs=vpvs, models=res, best=best, iasp91=res[0], n_subset=len(good), n_events=len(good)), open(f'{OUT}/velmodel.json', 'w'), indent=1)
    print('TERBAIK', best)
