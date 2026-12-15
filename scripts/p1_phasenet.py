"""Picking P & S dengan PhaseNet (SeisBench, bobot pretrained 'instance') pada data kontinu 10 stasiun x 14 hari."""
import os, sys, glob, csv, time, torch, seisbench.models as sbm
from obspy import read, UTCDateTime as U
torch.set_num_threads(2)
DATA = os.environ.get('DATA', '/home/claude/ws2/data'); OUT = os.environ.get('OUT', '/home/claude/ws3/out')
STAS = ['MTNG', 'ALRB', 'TL04', 'TL03', 'TL02', 'TL05', 'TL1B', 'MALK', 'NOMU', 'HADA']
T0 = U('2015-10-28'); NDAY = 14
model = sbm.PhaseNet.from_pretrained('instance'); model.eval()
rows = []
for k in range(NDAY):
    d = T0 + k * 86400; t = time.time(); n0 = len(rows)
    for s in STAS:
        st = read(f'{DATA}/YS.{s}_{d.strftime("%Y-%m-%d")}.mseed')
        nxt = f'{DATA}/YS.{s}_{(d + 86400).strftime("%Y-%m-%d")}.mseed'
        if os.path.exists(nxt): st += read(nxt, starttime=d + 86400, endtime=d + 86400 + 120)   # 2 menit tumpang tindih
        if k > 0: st += read(f'{DATA}/YS.{s}_{(d - 86400).strftime("%Y-%m-%d")}.mseed', starttime=d - 120)
        st.merge(fill_value=0); st.detrend('demean')
        out = model.classify(st, P_threshold=0.3, S_threshold=0.3, batch_size=256)
        for p in out.picks:
            if d <= p.peak_time < d + 86400:
                rows.append((s, p.phase, str(p.peak_time), round(float(p.peak_value), 3)))
    print(d.date, len(rows) - n0, 'pick', round(time.time() - t), 's', flush=True)
with open(f'{OUT}/picks_phasenet.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['station', 'phase', 'time', 'prob']); w.writerows(rows)
print('total', len(rows))
