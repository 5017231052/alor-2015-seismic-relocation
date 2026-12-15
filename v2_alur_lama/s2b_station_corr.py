"""Koreksi stasiun (station correction), relokasi, lalu magnitudo lokal ML.
Residual P/S yang selalu bergeser ke satu arah di sebuah stasiun (struktur lokal di bawah stasiun
atau selisih waktu jam digitizer) dihitung sebagai median residual event kualitas A/B,
lalu waktu tiba dikoreksi dan semua event dilokasikan ulang. Diulang 2 iterasi."""
import sys, json, shutil, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')
from lib import *
W = '/home/claude/ws2/out'

def quality(loc, nP, nS):
    return 'A' if (loc['rms'] <= 1.0 and nP + nS >= 7 and loc['erh_km'] <= 20) else ('B' if (loc['rms'] <= 2.0 and nP + nS >= 5) else 'C')

def reloc(args):
    r, corr = args
    picks = [(k.split('.')[0], k.split('.')[1], U(t) - corr.get(k, 0.0), 1.0) for k, t in r['picks'].items()]
    if sum(p[1] == 'P' for p in picks) < 4: return r
    loc = locate(picks); picks, loc = clean_picks(picks, loc)
    nP = sum(p[1] == 'P' for p in picks); nS = sum(p[1] == 'S' for p in picks)
    keep = {f'{p[0]}.{p[1]}' for p in picks}
    r = dict(r, ot=str(loc['ot']), lat=round(loc['lat'], 3), lon=round(loc['lon'], 3), depth=loc['depth'], rms=round(loc['rms'], 2),
             erh_km=loc['erh_km'], erz_km=loc['erz_km'], gap=loc['gap'], nP=nP, nS=nS, quality=quality(loc, nP, nS),
             picks={k: v for k, v in r['picks'].items() if k in keep}, res=loc['res'])
    return r

def add_ml(r):
    """ML dihitung setelah lokasi final (jarak hiposenter R dari lokasi terkoreksi)"""
    if r.get('status') != 'ok': return r
    mls = []
    for k, t in r['picks'].items():
        s, ph = k.split('.')
        if ph != 'S': continue
        R = np.hypot(gc_deg(r['lat'], r['lon'], *COORD[s]) * 111.2, r['depth'])
        try: mls.append(ml_station(s, t, R))
        except Exception: pass
    return dict(r, ML=round(float(np.median(mls)), 2) if mls else None, ML_n=len(mls))

if __name__ == '__main__':
    from multiprocessing import Pool
    ev = json.load(open(f'{W}/events_located.json'))
    shutil.copy(f'{W}/events_located.json', f'{W}/events_located_sebelum_koreksi.json')
    corr = {}
    for it in range(2):
        acc = {}
        for r in ev:
            if r.get('status') != 'ok' or r['quality'] not in 'AB' or r['nP'] < 6: continue
            for k, v in r['res'].items(): acc.setdefault(k, []).append(v + corr.get(k, 0.0))
        new = {k: float(np.median(v)) for k, v in acc.items() if len(v) >= 10}
        for ph in 'PS':                                   # hanya selisih relatif: rata-rata koreksi = 0
            ks = [k for k in new if k.endswith('.' + ph)]; m = np.mean([new[k] for k in ks])
            for k in ks: new[k] = round(new[k] - m, 2)
        corr = new
        print('iterasi', it + 1, {k: v for k, v in sorted(corr.items())}, flush=True)
        ok = [r for r in ev if r.get('status') == 'ok']
        with Pool(2) as pool: res = pool.map(reloc, [(r, corr) for r in ok], chunksize=8)
        it_ = iter(res); ev = [next(it_) if r.get('status') == 'ok' else r for r in ev]
        q = [r['quality'] for r in ev if r.get('status') == 'ok']
        print('  A', q.count('A'), 'B', q.count('B'), 'C', q.count('C'), flush=True)
    with Pool(2) as pool: ev = pool.map(add_ml, ev, chunksize=8)
    print('ML selesai', sum(1 for r in ev if r.get('ML') is not None), flush=True)
    json.dump(corr, open(f'{W}/station_corr.json', 'w'), indent=1)
    json.dump(ev, open(f'{W}/events_located.json', 'w'), indent=1)
