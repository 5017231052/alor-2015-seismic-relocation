"""Magnitudo lokal ML per event (median antar-stasiun; jendela dari pick S atau waktu S prediksi) setelah lokasi final."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from seis import ml_station
from obspy import UTCDateTime as U
VS = 3.6   # kecepatan S rata-rata kerak (km/s) untuk waktu S prediksi
OUT = os.environ.get('OUT', '/home/claude/ws3/out')

def add_ml(r):
    mls = []
    for s, d in r.get('dist', {}).items():
        R = float(np.hypot(d, max(r['depth'], 0)))
        tS = r['picks'].get(f'{s}.S') or str(U(r['ot']) + R / VS)      # tanpa pick S: jendela dari waktu S prediksi
        try: mls.append(ml_station(s, tS, R))
        except Exception: pass
    return dict(r, ML=round(float(np.median(mls)), 2) if mls else None, ML_n=len(mls))

if __name__ == '__main__':
    ev = json.load(open(f'{OUT}/nll_events.json'))
    try:
        from multiprocessing import Pool
        with Pool(2) as pool: ev = pool.map(add_ml, ev, chunksize=8)
    except Exception:
        ev = [add_ml(r) for r in ev]
    json.dump(ev, open(f'{OUT}/nll_events.json', 'w'))
    print('ML', sum(r['ML'] is not None for r in ev), 'dari', len(ev))
