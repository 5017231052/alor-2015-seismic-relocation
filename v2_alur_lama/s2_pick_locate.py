"""Picking P (AIC Z) & S (AIC horizontal, dipandu prediksi), lokasi grid search."""
import sys, json, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')
from lib import *
from obspy.signal.trigger import recursive_sta_lta, trigger_onset

def pick_P(z, sr, t0, tc):
    """z: data from t0; tc: approx time. returns (time, snr) or None"""
    i0 = max(int((tc - t0 - 15) * sr), int(21 * sr)); i1 = min(len(z) - 1, int((tc - t0 + 45) * sr))
    cf = recursive_sta_lta(z.astype(float), int(1 * sr), int(20 * sr))
    trg = trigger_onset(cf[i0:i1], 3.5, 1.0)
    if not len(trg): return None
    # di sekuens aftershock bisa ada beberapa onset dalam jendela: ambil onset dengan puncak STA/LTA terbesar
    a_, b_ = max(trg, key=lambda ab: cf[i0 + ab[0]:i0 + ab[1] + 1].max())
    k = i0 + a_; a0, a1 = k - int(3 * sr), k + int(1.5 * sr)
    ip = a0 + aic(z[a0:a1])
    nz = np.std(z[ip - int(10 * sr):ip - int(0.5 * sr)]); snr = float(np.abs(z[ip:ip + int(2 * sr)]).max() / max(nz, 1e-20))
    return (t0 + ip / sr, snr) if snr >= 3 else None

def pick_S(h1, h2, sr, t0, tS_pred, tP, win):
    a0 = max(int((tS_pred - t0 - win) * sr), int((tP - t0 + 1) * sr)); a1 = min(len(h1) - 1, int((tS_pred - t0 + win) * sr))
    if a1 - a0 < int(2 * sr): return None
    k = int(round((a0 + aic(h1[a0:a1]) + a0 + aic(h2[a0:a1])) / 2))
    E = h1 ** 2 + h2 ** 2
    pre = E[max(k - int(3 * sr), 0):k].mean(); post = E[k:k + int(3 * sr)].mean()
    r = float(np.sqrt(post / max(pre, 1e-30)))
    return (t0 + k / sr, r) if r >= 1.5 else None

def proc(e):
  try:
      tc = U(e['time']); t0 = tc - 40; data = {}
      for s in STAS:
          try:
              st = get3(s, t0, tc + 160)
              data[s] = {c: st.select(component=c)[0].data for c in 'Z12'}; sr = st[0].stats.sampling_rate
          except Exception as ex:
              pass
      P = {}
      for s, d in data.items():
          p = pick_P(d['Z'], sr, t0, tc)
          if p: P[s] = p
      rec = dict(e, nP=len(P))
      if len(P) < 4: rec['status'] = 'P<4'; return rec
      picks = [(s, 'P', t, 1.0 if snr >= 10 else 0.5) for s, (t, snr) in P.items()]
      loc = locate(picks)
      S = {}
      for s in P:
          d = gc_deg(loc['lat'], loc['lon'], *COORD[s])
          tSp = loc['ot'] + float(tt_interp('S', d, loc['depth'])); tPp = loc['ot'] + float(tt_interp('P', d, loc['depth']))
          sp = pick_S(data[s]['1'], data[s]['2'], sr, t0, tSp, P[s][0], max(3.0, 0.12 * (tSp - loc['ot'])))
          if sp: S[s] = sp
      picks += [(s, 'S', t, 1.0 if r >= 3 else 0.5) for s, (t, r) in S.items()]
      if S: loc = locate(picks)
      picks, loc = clean_picks(picks, loc)
      nP = sum(1 for p in picks if p[1] == 'P'); nS = sum(1 for p in picks if p[1] == 'S')
      q = 'A' if (loc['rms'] <= 1.0 and nP + nS >= 7 and loc['erh_km'] <= 20) else ('B' if (loc['rms'] <= 2.0 and nP + nS >= 5) else 'C')
      rec.update(status='ok', ot=str(loc['ot']), lat=round(loc['lat'], 3), lon=round(loc['lon'], 3), depth=loc['depth'],
                 rms=round(loc['rms'], 2), erh_km=loc['erh_km'], erz_km=loc['erz_km'], gap=loc['gap'], nP=nP, nS=nS,
                 quality=q,
                 picks={f'{p[0]}.{p[1]}': str(p[2]) for p in picks}, res=loc['res'])
      return rec
  except Exception as ex:
    return dict(e, status='error', err=str(ex)[:200])

ev = json.load(open('/home/claude/ws2/out/coinc.json'))
if __name__ == '__main__':
    from multiprocessing import Pool
    out = []
    with Pool(2) as pool:
        for n, rec in enumerate(pool.imap(proc, ev, chunksize=4)):
            out.append(rec)
            if n % 50 == 0: print(n, len(ev), rec.get('ot', '')[:19], rec.get('lat'), rec.get('lon'), rec.get('depth'), rec.get('rms'), rec.get('quality'), flush=True)
    json.dump(out, open('/home/claude/ws2/out/events_located.json', 'w'), indent=1)
    ok = [r for r in out if r['status'] == 'ok']
    print('located', len(ok), 'of', len(out), {q: sum(1 for r in ok if r['quality'] == q) for q in 'ABC'})
