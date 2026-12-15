"""QC, preprocessing BHZ, STA/LTA per stasiun, coincidence trigger (>=4 dari 10 stasiun)."""
import sys, json, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')
from lib import *
from obspy.signal.trigger import coincidence_trigger, recursive_sta_lta, trigger_onset
STA_S, LTA_S, ON, OFF, NCO = 1.0, 20.0, 4.0, 1.5, 4
qc = {}; events = []; single = {s: [] for s in STAS}
import os
D0 = U(os.environ['D0']) if os.environ.get('D0') else T0; D1 = U(os.environ['D1']) if os.environ.get('D1') else T1
d = D0
import time, os
def _ready(day):
    if not os.environ.get('WAIT'): return True
    log = open('/home/claude/ws2/out/dl.log').read() if os.path.exists('/home/claude/ws2/out/dl.log') else ''
    days = [day.strftime('%Y-%m-%d')] + ([(day + 86400).strftime('%Y-%m-%d')] if day + 86400 < T1 else [])
    return all(f'{s} {x} 200' in log for s in STAS for x in days)
while d < D1:
    while not _ready(d): time.sleep(20)
    st = Stream()
    for s in STAS:
        raw = read_raw(s, d - 600, d + 86400 + 600, 'BHZ'); raw.merge(method=1, fill_value=None)
        for tr in raw.split():
            if tr.stats.npts < 50 * 300: continue
            tr.detrend('demean'); tr.detrend('linear'); tr.taper(0.05, max_length=60)
            tr.remove_response(inventory=inv(), output='VEL', pre_filt=PRE)
            tr.filter('bandpass', freqmin=FMIN, freqmax=FMAX, corners=4, zerophase=True)
            tr.data = tr.data.astype('float32'); st += tr
    st.merge(method=1, fill_value=0)
    # per-station triggers (untuk statistik)
    for tr in st:
        sr = tr.stats.sampling_rate; cf = recursive_sta_lta(tr.data.astype(float), int(STA_S * sr), int(LTA_S * sr)); cf[:int(LTA_S * sr)] = 0
        for a, b in trigger_onset(cf, ON, OFF):
            t = tr.stats.starttime + a / sr
            if d <= t < d + 86400: single[tr.stats.station].append(str(t))
    trg = coincidence_trigger('recstalta', ON, OFF, st, NCO, sta=STA_S, lta=LTA_S, trigger_off_extension=5, details=True)
    for t in trg:
        if d <= t['time'] < d + 86400:
            events.append(dict(time=str(t['time']), dur=round(t['duration'], 1), stations=sorted(t['stations']),
                               coinc=t['coincidence_sum'], cft_peak=round(float(np.mean(t['cft_peaks'])), 2)))
    print(d.date, len([e for e in events if e['time'][:10] == str(d.date)]), 'coincidence', flush=True)
    json.dump(dict(events=[e for e in events if e['time'][:10] == str(d.date)], single={k: [t for t in v if t[:10] == str(d.date)] for k, v in single.items()}),
              open(f'/home/claude/ws2/out/s1_{d.strftime("%Y-%m-%d")}.json', 'w'))
    d += 86400
# gabungkan hasil harian (bisa dijalankan paralel per rentang hari)
import glob
events = []; single = {s: [] for s in STAS}
for f in sorted(glob.glob('/home/claude/ws2/out/s1_*.json')):
    x = json.load(open(f)); events += x['events']
    for k, v in x['single'].items(): single[k] += v
json.dump(events, open('/home/claude/ws2/out/coinc.json', 'w'), indent=1)
json.dump(single, open('/home/claude/ws2/out/single_trig.json', 'w'))
print('total coincidence events', len(events), {s: len(v) for s, v in single.items()})
