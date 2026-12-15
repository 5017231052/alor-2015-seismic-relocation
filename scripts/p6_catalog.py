"""Katalog final: lokasi HypoDD (bila ada) atau NonLinLoc, kategori zona/periode, pencocokan katalog referensi,
offset ML, Mc dan b-value, laju sebelum/sesudah, foreshock, Omori di atas Mc."""
import os, sys, json, csv, numpy as np
from obspy import UTCDateTime as U
from obspy.geodetics import gps2dist_azimuth
OUT = os.environ.get('OUT', '/home/claude/ws3/out'); CAT = os.environ.get('CAT', '/home/claude/ws2/cat')
km = lambda a, b, c, d: gps2dist_azimuth(a, b, c, d)[0] / 1e3
T0, T1 = U('2015-10-28'), U('2015-11-11'); MAIN_T = U('2015-11-04T03:44:15'); FORE_T = U('2015-11-03T21:25:00')
sta = json.load(open(f'{OUT}/stations.json'))
EV = json.load(open(f'{OUT}/nll_events.json'))
for r in EV:                                             # posisi final: HypoDD bila terelokasi
    d = r.get('dd')
    r['lat_f'], r['lon_f'], r['dep_f'], r['ot_f'] = (d['lat'], d['lon'], d['depth'], d['ot']) if d else (r['lat'], r['lon'], r['depth'], r['ot'])
    r['metode'] = 'HypoDD' if d else 'NonLinLoc'
EV.sort(key=lambda r: r['ot_f'])
for i, r in enumerate(EV, 1): r['event_id'] = f'AL2015-{i:04d}'
# ---------- mainshock & foreshock: event dengan ML terbesar di sekitar waktu katalog
near = lambda t0: [r for r in EV if abs(U(r['ot_f']) - t0) < 20]   # mainshock boleh kualitas apa pun (dipakai sebagai acuan)
MS = max(near(MAIN_T), key=lambda r: (r['nP'], r.get('ML') or 0)); FS = max(near(FORE_T), key=lambda r: (r['nP'], r.get('ML') or 0))
MS['periode'] = 'mainshock'
for r in EV:
    t = U(r['ot_f']); r['d_ms'] = round(km(r['lat_f'], r['lon_f'], MS['lat_f'], MS['lon_f']), 1)
    if r is not MS: r['periode'] = 'sebelum' if t < U(MS['ot_f']) else 'sesudah'
    r['periode_rinci'] = 'mainshock' if r is MS else ('sesudah mainshock' if t > U(MS['ot_f']) else ('foreshock s.d. mainshock' if t >= U(FS['ot_f']) - 1 else 'sebelum foreshock'))
    r['zona'] = 'Alor (≤60 km dari mainshock)' if r['d_ms'] <= 60 else 'regional'
# ---------- katalog referensi
ref = []
for fn, src in (('isc.txt', 'ISC'), ('geofon.txt', 'GEOFON'), ('ga.txt', 'GA')):
    for l in open(f'{CAT}/{fn}'):
        f = l.strip().split('|')
        if l.startswith('#') or len(f) < 11: continue
        ref.append(dict(src=src, id=f[0].split('/')[-1], ot=f[1], lat=float(f[2]), lon=float(f[3]), dep=float(f[4] or 0), mt=f[9], mag=float(f[10]),
                        author=f[11] if src == 'ISC' else {'GEOFON': 'GFZ', 'GA': 'GA'}[src]))
for x in csv.DictReader(open(f'{CAT}/usgs.csv')):
    ref.append(dict(src='USGS', id=x['id'], ot=x['time'], lat=float(x['latitude']), lon=float(x['longitude']), dep=float(x['depth']), mt=x['magType'], mag=float(x['mag']), author='us'))
ref = [x for x in ref if T0 <= U(x['ot']) < T1]
for x in ref: x['dist_net'] = round(min(km(x['lat'], x['lon'], v[0], v[1]) for v in sta.values()))
AB = [r for r in EV if r['quality'] in 'AB']
prio = {'ISC': 0, 'GEOFON': 1, 'USGS': 2, 'GA': 3}
for r in AB + ([MS] if MS['quality'] == 'C' else []):
    c = []
    for x in ref:
        dt = U(r['ot_f']) - U(x['ot'])
        if abs(dt) <= 10:
            dd = km(r['lat_f'], r['lon_f'], x['lat'], x['lon'])
            if dd <= 120: c.append((abs(dt) + dd / 8.0, prio[x['src']], x, dt, dd))
    if c:
        c.sort(key=lambda z: (z[0], z[1])); _, _, x, dt, dd = c[0]
        r['ref'] = dict(src=x['src'], id=x['id'], author=x['author'], mt=x['mt'], mag=x['mag'], lat=x['lat'], lon=x['lon'], dep=x['dep'], dt=round(dt, 2), dd_km=round(dd, 1))
# ---------- kalibrasi ML terhadap ML/MLv katalog
pairs = [(r['ML'], r['ref']['mag']) for r in AB if r.get('ref') and r.get('ML') is not None and r['ref']['mt'].upper().startswith('ML')]
off = float(np.median([b - a for a, b in pairs])) if pairs else 0.0
for r in EV: r['ML_cal'] = round(r['ML'] + off, 2) if r.get('ML') is not None else None
# ---------- Mc (kurvatur maksimum + 0,2) dan b-value (Aki-Utsu, MLE)
M = np.array([r['ML_cal'] for r in AB if r['ML_cal'] is not None]); dm = 0.1
bins = np.arange(np.floor(M.min() * 10) / 10, M.max() + dm, dm); h, _ = np.histogram(M, bins)
Mc = float(round(bins[np.argmax(h)] + 0.2, 1)); Mab = M[M >= Mc - dm / 2]
b = float(np.log10(np.e) / (Mab.mean() - (Mc - dm / 2))); b_se = float(b / np.sqrt(len(Mab)))
a = float(np.log10(len(Mab)) + b * Mc)
# ---------- laju & foreshock (zona Alor, A/B)
zone = [r for r in AB if r['zona'].startswith('Alor') and r is not MS]
cnt = lambda p: [r for r in zone if r['periode_rinci'] == p]
Tbf = (U(FS['ot_f']) - T0) / 86400; Tbt = (U(MS['ot_f']) - U(FS['ot_f'])) / 86400; Ta = (T1 - U(MS['ot_f'])) / 86400
# ---------- Omori MLE (c tetap 0,02 hari) untuk aftershock zona Alor dengan ML >= Mc
aft = np.array(sorted((U(r['ot_f']) - U(MS['ot_f'])) / 86400 for r in zone if r['periode'] == 'sesudah' and (r['ML_cal'] or -9) >= Mc))
c = 0.02; T = Ta
def nll_p(p):
    if abs(p - 1) < 1e-6: A = np.log((T + c) / c)
    else: A = ((T + c) ** (1 - p) - c ** (1 - p)) / (1 - p)
    K = len(aft) / A; return -(len(aft) * np.log(K) - p * np.log(aft + c).sum() - K * A), K
ps = np.linspace(0.3, 2.0, 1701); L = np.array([nll_p(p)[0] for p in ps]); pbest = float(ps[L.argmin()])
curv = (nll_p(pbest + 0.01)[0] - 2 * nll_p(pbest)[0] + nll_p(pbest - 0.01)[0]) / 1e-4; p_se = float(1 / np.sqrt(curv)) if curv > 0 else None
# ---------- statistik pencocokan
m = [r for r in AB if r.get('ref')]; dd = [r['ref']['dd_km'] for r in m]
by = {}
for r in m: by.setdefault(r['ref']['author'] if r['ref']['src'] == 'ISC' else r['ref']['src'], []).append(r['ref']['dd_km'])
isc = [x for x in ref if x['src'] == 'ISC']
def found(x): return any(abs(U(r['ot_f']) - U(x['ot'])) <= 10 and km(r['lat_f'], r['lon_f'], x['lat'], x['lon']) <= 120 for r in EV)
hit = []
for lo, hi, lab in ((0, 50, '< 50 km'), (50, 100, '50–100 km'), (100, 1e4, '> 100 km')):
    sub = [x for x in isc if lo <= x['dist_net'] < hi]; hit.append((lab, sum(found(x) for x in sub), len(sub)))
big = [r['ref']['dd_km'] for r in m if r['ref']['mag'] >= 4.5]
ddz = [abs(r['dep_f'] - r['ref']['dep']) for r in m]
S = dict(n_events=len(EV), nA=sum(r['quality'] == 'A' for r in EV), nB=sum(r['quality'] == 'B' for r in EV), nC=sum(r['quality'] == 'C' for r in EV),
         n_dd=sum(r['metode'] == 'HypoDD' for r in EV), mainshock=MS['event_id'], foreshock=FS['event_id'], ml_offset=round(off, 2), n_ml_pairs=len(pairs),
         Mc=Mc, b=round(b, 2), b_se=round(b_se, 2), a=round(a, 2), n_above_Mc=int(len(Mab)),
         n_before_fore=len(cnt('sebelum foreshock')), n_between=len(cnt('foreshock s.d. mainshock')), n_after=len(cnt('sesudah mainshock')),
         T_before_fore=round(Tbf, 3), T_between=round(Tbt, 4), T_after=round(Ta, 3),
         rate_before_fore=round(len(cnt('sebelum foreshock')) / Tbf, 2), rate_between=round(len(cnt('foreshock s.d. mainshock')) / Tbt, 1), rate_after=round(len(cnt('sesudah mainshock')) / Ta, 1),
         n_after_24h=sum(1 for r in zone if 0 < U(r['ot_f']) - U(MS['ot_f']) < 86400), hours_between=round(Tbt * 24, 2), fore_d_ms=FS['d_ms'],
         omori_p=round(pbest, 2), omori_p_se=round(p_se, 2) if p_se else None, omori_n=int(len(aft)), omori_K=round(float(nll_p(pbest)[1]), 1),
         n_matched=len(m), dd_med=round(float(np.median(dd)), 1) if dd else None, dz_med=round(float(np.median(ddz)), 1) if ddz else None,
         dd_by={k: (len(v), round(float(np.median(v)), 1)) for k, v in by.items()}, dd_med_M45=(len(big), round(float(np.median(big)), 1) if big else None),
         hit_isc=hit, n_isc=len(isc), gap_med_AB=round(float(np.median([r['gap'] for r in AB])), 0))
# ---------- angka per tahap pipeline (untuk PPT/laporan)
import pandas as pd
pk = pd.read_csv(f'{OUT}/picks_phasenet.csv'); asg = pd.read_csv(f'{OUT}/pyocto_assign.csv'); pev = pd.read_csv(f'{OUT}/pyocto_events.csv')
WD = json.load(open(f'{OUT}/wadati.json')); VM = json.load(open(f'{OUT}/velmodel.json'))
ddv = [r for r in EV if r.get('dd')]
S.update(n_picks=len(pk), n_picks_P=int((pk.phase == 'P').sum()), n_picks_S=int((pk.phase == 'S').sum()), n_assoc_picks=len(asg), n_pyocto=len(pev),
         picks_per_sta={k: int(v) for k, v in pk.station.value_counts().items()},
         vpvs=round(WD['vpvs'], 3), n_wadati=WD['n'], vm_best=VM['best']['name'], rms_iasp=round(VM['iasp91']['rms'], 3), rms_best=round(VM['best']['rms'], 3), n_vm=VM['n_events'],
         dd_shift_h=round(float(np.median([km(r['lat'], r['lon'], r['dd']['lat'], r['dd']['lon']) for r in ddv])), 2) if ddv else None,
         dd_shift_z=round(float(np.median([abs(r['depth'] - r['dd']['depth']) for r in ddv])), 2) if ddv else None,
         dd_rct=round(float(np.median([r['dd']['rct'] for r in ddv])), 1) if ddv else None,
         rms_med_AB=round(float(np.median([r['rms'] for r in AB])), 2), sh_med_AB=round(float(np.median([r['sh'] for r in AB])), 1), sz_med_AB=round(float(np.median([r['sz'] for r in AB])), 1),
         depth_med_zone=round(float(np.median([r['dep_f'] for r in zone])), 1),
         ms=dict(ot=MS['ot_f'], lat=MS['lat_f'], lon=MS['lon_f'], dep=MS['dep_f'], ML=MS.get('ML_cal'), q=MS['quality'], gap=MS['gap'], rms=MS['rms'], nP=MS['nP'], nS=MS['nS'], sh=MS['sh'], sz=MS['sz'], metode=MS['metode'], dep_nll=MS['depth']),
         fs=dict(ot=FS['ot_f'], lat=FS['lat_f'], lon=FS['lon_f'], dep=FS['dep_f'], ML=FS.get('ML_cal'), q=FS['quality']))
json.dump(dict(events=EV, ref=ref, mainshock=MS['event_id'], foreshock=FS['event_id'], ml_offset=off), open(f'{OUT}/catalog_final.json', 'w'))
json.dump(S, open(f'{OUT}/stats.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in S.items() if k not in ('dd_by',)}, ensure_ascii=False))
print('MS', MS['event_id'], MS['ot_f'], MS['lat_f'], MS['lon_f'], MS['dep_f'], MS['quality'], MS.get('ML_cal'), 'FS', FS['event_id'], FS['ot_f'], FS.get('ML_cal'))
