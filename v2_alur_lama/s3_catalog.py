"""Deduplikasi, kategori, pencocokan katalog referensi (ISC, USGS, GEOFON, GA), statistik."""
import sys, json, csv, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')
from lib import *
from obspy.geodetics import gps2dist_azimuth
km = lambda a, b, c, d: gps2dist_azimuth(a, b, c, d)[0] / 1e3
W = '/home/claude/ws2'
loc = [r for r in json.load(open(f'{W}/out/events_located.json')) if r['status'] == 'ok']
loc.sort(key=lambda r: r['ot'])
# --- dedup: OT within 4 s and <40 km -> keep best (quality, nP+nS, rms)
# solusi di batas grid (kedalaman 300 km / tepi area) tidak terkendali -> kualitas C
for r in loc:
    if r['depth'] >= 295 or not (GRID['lat'][0] + 0.1 < r['lat'] < GRID['lat'][1] - 0.1) or not (GRID['lon'][0] + 0.1 < r['lon'] < GRID['lon'][1] - 0.1):
        r['quality'] = 'C'; r['note'] = 'solusi di batas grid'
rank = lambda r: ('ABC'.index(r['quality']), -(r['nP'] + r['nS']), r['rms'])
ded = []
for r in loc:
    dup = [k for k, q in enumerate(ded) if abs(U(q['ot']) - U(r['ot'])) < 4 and km(q['lat'], q['lon'], r['lat'], r['lon']) < 80]
    if dup:
        k = dup[0]
        if rank(r) < rank(ded[k]): ded[k] = r
    else: ded.append(r)
# --- reference catalogs
ref = []
for l in open(f'{W}/cat/isc.txt'):
    if l.startswith('#'): continue
    f = l.strip().split('|'); ref.append(dict(src='ISC', id=f[0], ot=f[1], lat=float(f[2]), lon=float(f[3]), dep=float(f[4] or 0), mt=f[9], mag=float(f[10]), author=f[11], name=f[12]))
for l in open(f'{W}/cat/geofon.txt'):
    if l.startswith('#'): continue
    f = l.strip().split('|'); ref.append(dict(src='GEOFON', id=f[0], ot=f[1], lat=float(f[2]), lon=float(f[3]), dep=float(f[4]), mt=f[9], mag=float(f[10]), author='GFZ', name=f[12]))
for x in csv.DictReader(open(f'{W}/cat/usgs.csv')):
    ref.append(dict(src='USGS', id=x['id'], ot=x['time'], lat=float(x['latitude']), lon=float(x['longitude']), dep=float(x['depth']), mt=x['magType'], mag=float(x['mag']), author='us', name=x['place']))
for l in open(f'{W}/cat/ga.txt'):
    if l.startswith('#'): continue
    f = l.strip().split('|'); ref.append(dict(src='GA', id=f[0].split('/')[-1], ot=f[1], lat=float(f[2]), lon=float(f[3]), dep=float(f[4]), mt=f[9], mag=float(f[10]), author='GA', name=f[12]))
ref = [x for x in ref if T0 <= U(x['ot']) < T1]
for x in ref: x['dist_net'] = round(min(km(x['lat'], x['lon'], *COORD[s]) for s in STAS))   # jarak ke stasiun terdekat
def match(r):
    best = None
    for x in ref:
        dt = U(r['ot']) - U(x['ot']); dd = km(r['lat'], r['lon'], x['lat'], x['lon'])
        if abs(dt) <= 10 and dd <= 120:
            sc = (['ISC', 'GEOFON', 'USGS', 'GA'].index(x['src']), abs(dt))
            if best is None or sc < best[0]: best = (sc, x, dt, dd)
    return best
for r in ded:
    m = match(r)
    if m:
        x = m[1]; r['ref'] = dict(src=x['src'], id=x['id'], author=x['author'], mt=x['mt'], mag=x['mag'], lat=x['lat'], lon=x['lon'], dep=x['dep'], ot=x['ot'], dt=round(m[2], 2), dd_km=round(m[3], 1))
        r['ref_all'] = sorted({y['src'] for y in ref if abs(U(r['ot']) - U(y['ot'])) <= 10 and km(r['lat'], r['lon'], y['lat'], y['lon']) <= 120})
# --- categories (pakai lokasi mainshock hasil studi ini)
ms = min((r for r in ded if r['ML'] and U(r['ot']) > MAIN_T - 30 and U(r['ot']) < MAIN_T + 30), key=lambda r: abs(U(r['ot']) - MAIN_T))
for r in ded:
    t = U(r['ot']); dms = km(r['lat'], r['lon'], ms['lat'], ms['lon'])
    r['d_mainshock_km'] = round(dms, 1)
    r['periode'] = 'mainshock' if r is ms else ('sebelum' if t < MAIN_T else 'sesudah')
    r['zona'] = 'Alor (≤60 km dari mainshock)' if dms <= 60 else 'regional'
# --- ML calibration offset vs local-magnitude reference (ISC/DJA MLv) and vs all
pairs = [(r['ML'], r['ref']['mag'], r['ref']['mt']) for r in ded if r.get('ref') and r['ML'] and r['quality'] in 'AB' and r is not ms]
off_ml = [b - a for a, b, t in pairs if t.lower().startswith('ml')]
off_all = [b - a for a, b, t in pairs]
cal = float(np.median(off_ml)) if len(off_ml) >= 3 else float(np.median(off_all))
for r in ded: r['ML_cal'] = round(r['ML'] + cal, 2) if r['ML'] is not None else None
eid = 0
for r in ded:
    eid += 1; r['event_id'] = f'AL2015-{eid:04d}'
json.dump(dict(events=ded, ref=ref, mainshock=ms['event_id'], ml_offset=cal, ml_pairs=pairs), open(f'{W}/out/catalog_full.json', 'w'), indent=1, default=str)
AB = [r for r in ded if r['quality'] in 'AB']
print('dedup', len(loc), '->', len(ded), '| A', sum(r['quality'] == 'A' for r in ded), 'B', sum(r['quality'] == 'B' for r in ded), 'C', sum(r['quality'] == 'C' for r in ded))
print('mainshock', ms['event_id'], ms['ot'], ms['lat'], ms['lon'], ms['depth'], 'ML', ms['ML'], ms.get('ref'))
print('ML offset (ref-ours) median ML-type', np.median(off_ml) if off_ml else None, 'n', len(off_ml), '| all', np.median(off_all), len(off_all))
print('AB matched to ref:', sum(1 for r in AB if r.get('ref')), 'of', len(AB))
import collections
print(collections.Counter((r['zona'], r['periode']) for r in AB))
