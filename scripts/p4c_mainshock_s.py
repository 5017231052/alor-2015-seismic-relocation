"""Picking S terarah untuk mainshock (PhaseNet tidak mendapatkan S karena clipping dan coda P yang panjang).
Waktu S diprediksi dari pick P dan Vp/Vs Wadati, komponen horizontal dirotasi ke transversal, lalu onset S dipick dengan AIC.
Stasiun dekat yang clipping tidak digunakan. Mainshock kemudian dilokasikan ulang dengan NonLinLoc."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nll
from seis import read_raw, inv, PRE
from obspy import UTCDateTime as U
from obspy.geodetics import gps2dist_azimuth
OUT = os.environ.get('OUT', '/home/claude/ws3/out'); WORK = os.environ.get('WORK', '/home/claude/ws3/nllwork')
import shutil
if not os.path.exists(f'{OUT}/nll_events_before_msS.json'): shutil.copy(f'{OUT}/nll_events.json', f'{OUT}/nll_events_before_msS.json')   # salinan sebelum mainshock diperbarui
EV = json.load(open(f'{OUT}/nll_events_before_msS.json')); VM = json.load(open(f'{OUT}/velmodel.json')); STA = json.load(open(f'{OUT}/stations.json'))
DEL = {tuple(k.split('.')): v for k, v in json.load(open(f'{OUT}/station_delays.json')).items()}
near = [r for r in EV if abs(U(r['ot']) - U('2015-11-04T03:44:15')) < 20]
k = max(range(len(EV)), key=lambda i: (EV[i] in near, EV[i]['nP'])); MS = EV[k]
t0 = U(MS['ot']); vpvs = VM['vpvs']

def aic(x):
    n = len(x); a = np.full(n, np.inf)
    for i in range(10, n - 10):
        v1, v2 = np.var(x[:i]), np.var(x[i:])
        if v1 > 0 and v2 > 0: a[i] = i * np.log(v1) + (n - i - 1) * np.log(v2)
    return int(np.argmin(a))

import pandas as pd
PK = pd.read_csv(f'{OUT}/picks_phasenet.csv'); PK = PK[(PK.phase == 'P')]
PK['t'] = PK.time.apply(lambda x: U(x)); PK = PK[(PK.t > t0 - 5) & (PK.t < t0 + 60)]
CLIP = 1.6e7                                                # batas clipping digitizer (count), dari amplitudo maksimum rekaman
res = {}; addP = {}
for s, (la, lo, el) in STA.items():
    d = gps2dist_azimuth(MS['lat'], MS['lon'], la, lo)[0] / 1e3
    kp = f'{s}.P'
    if kp in MS['picks']: tp = U(MS['picks'][kp])
    else:                                                   # P PhaseNet yang tidak terasosiasi: ambil bila cocok dengan waktu tiba prediksi
        tpp = t0 + np.hypot(d, MS['depth']) / 6.3; c = PK[(PK.station == s)]
        c = c.iloc[(c.t - tpp).abs().argsort()[:1]] if len(c) else c
        if not len(c) or abs(c.t.iloc[0] - tpp) > 3: continue
        tp = c.t.iloc[0]; addP[s] = (str(tp), float(c.prob.iloc[0]))
    ts_pred = t0 + (tp - t0) * vpvs
    raw = read_raw(s, ts_pred - 120, ts_pred + 90); raw.merge(fill_value=0)
    hmax = max(abs(tr.slice(t0, ts_pred + 10).data).max() for tr in raw if tr.stats.channel[-1] in '12')
    if hmax >= CLIP:
        print(s, round(d), 'km: horizontal clipping, S tidak dipick'); continue
    st = raw.copy(); st.detrend('demean'); st.detrend('linear'); st.taper(0.05)
    st.remove_response(inventory=inv(), output='VEL', pre_filt=PRE)
    st.rotate('->ZNE', inventory=inv())
    baz = gps2dist_azimuth(la, lo, MS['lat'], MS['lon'])[1]
    st.rotate('NE->RT', back_azimuth=baz); st.filter('bandpass', freqmin=0.5, freqmax=5, zerophase=True)
    T = st.select(component='T')[0].slice(ts_pred - 5, ts_pred + 5)
    i = aic(T.data); tS = T.stats.starttime + i / T.stats.sampling_rate
    pre, post = T.data[max(0, i - 100):i], T.data[i:i + 100]
    snr = float(np.sqrt(np.mean(post ** 2) / (np.mean(pre ** 2) + 1e-30)))
    res[s] = dict(tS=str(tS), dt_pred=round(tS - ts_pred, 2), snr=round(snr, 2), accepted=snr >= 1.5 and abs(tS - ts_pred) < 4)
    print(s, round(d), 'km', 'S - prediksi', round(tS - ts_pred, 2), 's', 'SNR', round(snr, 2))
picks = [(k_.split('.')[0], k_.split('.')[1], t, 0.1) for k_, t in MS['picks'].items()]
picks += [(s, 'P', t, 0.1) for s, (t, p) in addP.items()]
picks += [(s, 'S', v['tS'], 0.2) for s, v in res.items() if v['accepted']]
w = f'{WORK}/final'
loc, _ = nll.locate(w, [picks], name='ms', delays=DEL, vpvs=vpvs)
r = loc[0]
nP = sum(x.endswith('.P') for x in r['picks']); nS = sum(x.endswith('.S') for x in r['picks']); r['nP'], r['nS'] = nP, nS
r['quality'] = 'A' if (r['gap'] <= 180 and r['sh'] <= 5 and r['sz'] <= 10 and r['rms'] <= 0.5 and nP >= 6) else ('B' if (r['gap'] <= 270 and r['sh'] <= 15 and r['sz'] <= 30 and r['rms'] <= 1.0 and nP >= 4) else 'C')
r['pyocto_idx'] = MS['pyocto_idx']; r['prob'] = dict(MS['prob']); r['prob'].update({f'{s}.S': 0.5 for s, v in res.items() if v['accepted']}); r['prob'].update({f'{s}.P': p for s, (t, p) in addP.items()})
r['ML'], r['ML_n'] = MS.get('ML'), MS.get('ML_n'); r['S_terarah'] = res
print('sebelum', round(MS['lat'], 4), round(MS['lon'], 4), round(MS['depth'], 1), MS['quality'], 'sh', round(MS['sh'], 1), 'sz', round(MS['sz'], 1), 'rms', round(MS['rms'], 3))
print('sesudah', round(r['lat'], 4), round(r['lon'], 4), round(r['depth'], 1), r['quality'], 'sh', round(r['sh'], 1), 'sz', round(r['sz'], 1), 'rms', round(r['rms'], 3), 'gap', round(r['gap']), 'nP/nS', nP, nS)
EV[k] = r; json.dump(EV, open(f'{OUT}/nll_events.json', 'w'))
json.dump(dict(event=k, before=dict(lat=MS['lat'], lon=MS['lon'], depth=MS['depth'], q=MS['quality'], sh=MS['sh'], sz=MS['sz'], rms=MS['rms']), picks=res, added_P=addP), open(f'{OUT}/mainshock_s.json', 'w'), indent=1)
