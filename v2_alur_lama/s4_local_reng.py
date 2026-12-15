"""Kandidat MEQ lokal Wae Sano: trigger RENG saja (tidak ikut coincidence) dengan S-P < 3 s."""
import sys, json, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')
from lib import *
single = json.load(open('/home/claude/ws2/out/single_trig.json'))['RENG']
coinc = json.load(open('/home/claude/ws2/out/coinc.json'))
ct = np.array([U(c['time']).timestamp for c in coinc])
res = []
d = T0
while d < T1:
    st = get3('RENG', d - 300, d + 86400 + 300, pad=60)
    z, h1, h2 = [st.select(component=c)[0].data for c in 'Z12']; sr = st[0].stats.sampling_rate; t00 = st[0].stats.starttime
    n_ = min(len(z), len(h1), len(h2)); z, h1, h2 = z[:n_], h1[:n_], h2[:n_]
    H = smooth(h1 ** 2 + h2 ** 2, int(0.25 * sr)); V = smooth(z ** 2, int(0.25 * sr))
    for t in single:
        t = U(t)
        if not (d <= t < d + 86400): continue
        if np.any(np.abs(ct - t.timestamp) < 60): continue           # bagian dari event regional
        k = int((t - t00) * sr); a0, a1 = k - int(3 * sr), k + int(1.5 * sr)
        if a0 < int(15 * sr): continue
        ip = a0 + aic(z[a0:a1])
        nz = np.std(z[ip - int(10 * sr):ip - int(0.5 * sr)]); snr = float(np.abs(z[ip:ip + int(1.5 * sr)]).max() / max(nz, 1e-20))
        if snr < 5: continue
        hvp = float(np.sqrt(H[ip:ip + int(0.3 * sr)].mean() / V[ip:ip + int(0.3 * sr)].mean()))
        b0, b1 = ip + int(0.4 * sr), ip + int(3.5 * sr)
        js = int(round((b0 + aic(h1[b0:b1]) + b0 + aic(h2[b0:b1])) / 2))
        hvs = float(np.sqrt(H[js:js + int(0.5 * sr)].mean() / max(V[js:js + int(0.5 * sr)].mean(), 1e-30)))
        jump = float(np.sqrt(H[js:js + int(0.5 * sr)].mean() / max(H[ip:js].mean(), 1e-30)))
        sp = (js - ip) / sr
        if hvp < 1.0 and hvs >= 2.0 and jump >= 1.5 and 0.5 <= sp <= 3.0:
            res.append(dict(tP=str(t00 + ip / sr), SP=round(sp, 2), D_km=round(sp * 7.0 * 4.0 / 3.0, 1),
                            snr=round(snr, 1), HV_P=round(hvp, 2), HV_S=round(hvs, 2), jump=round(jump, 2),
                            amp_um=round(float(np.abs(z[ip:ip + int(3 * sr)]).max() * 1e6), 3)))
    print(d.date, len(res), flush=True); d += 86400
json.dump(res, open('/home/claude/ws2/out/local_reng.json', 'w'), indent=1)
print('kandidat lokal', len(res))
