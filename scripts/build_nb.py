"""Bangun notebook versi 3 dari skrip pipeline (isi sel = isi skrip yang benar-benar dijalankan)."""
import nbformat, re
S = '/home/claude/ws3/scripts/'
def clean(fn):
    s = open(S + fn).read()
    s = re.sub(r'^""".*?"""\n', '', s, flags=re.S)
    s = s.replace("sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))\n", '')
    s = s.replace("os.environ.get('OUT', '/home/claude/ws3/out')", "'hasil'").replace("os.environ.get('DATA', '/home/claude/ws2/data')", "'data'")
    s = s.replace("os.environ.get('WORK', '/home/claude/ws3/nllwork')", "'hasil/nllwork'").replace("os.environ.get('DDWORK', '/home/claude/ws3/hypodd')", "'hasil/hypodd'")
    s = s.replace("os.environ.get('DDBIN', '/home/claude/tools/HypoDD/src')", "HYPODD_SRC").replace("os.environ.get('CAT', '/home/claude/ws2/cat')", "'katalog_referensi'")
    s = s.replace("os.environ.get('FIG', '/home/claude/ws3/fig') + '/'", "'hasil/fig/'").replace("os.environ.get('DELIVER', '/home/claude/ws3/deliver')", "'hasil'")
    s = s.replace("matplotlib.use('Agg'); ", '').replace('plt.close()', 'plt.show()')
    s = s.replace("only = sys.argv[1:] or [", "only = [")
    s = s.replace("from seis import ", "# fungsi dari sel 'seis'\n# from seis import ").replace("import nll\n", "").replace("from p3_velmodel import nll_picks\n", "")
    s = s.replace("from p3_velmodel import load_events", "")
    s = s.replace("nll.", "")
    s = s.replace("if __name__ == '__main__':\n", "if True:\n")
    return s.strip()
def seq(code):
    return code.replace("""    try:
        from multiprocessing import Pool
        with Pool(2) as pool: ev = pool.map(add_ml, ev, chunksize=8)
    except Exception:
        ev = [add_ml(r) for r in ev]""", "    ev = [add_ml(r) for r in ev]")
M, Cd = nbformat.v4.new_markdown_cell, nbformat.v4.new_code_cell
def guard(code, f):
    body = '\n'.join(('    ' + l) if l.strip() else l for l in code.split('\n'))
    return f"if JALANKAN_ULANG or not os.path.exists('{f}'):\n{body}\nelse:\n    print('Menggunakan hasil tersimpan: {f} (set JALANKAN_ULANG = True untuk menghitung ulang)')"
nll_lib = clean('nll.py').replace("BIN = os.environ.get('NLLBIN', '/home/claude/tools/NonLinLoc/src/bin')", "BIN = NLL_BIN")
p3 = clean('p3_velmodel.py'); i = p3.index('if True:'); p3_fun, p3_main = p3[:i].strip(), p3[i:]
cells = [
M("""# Deteksi dan Relokasi Event Seismik 10 Stasiun: Gempa Alor 4 November 2015 (Mw 6,5)
**Ahmad Mudzakkir Amin** · Departemen Teknik Geofisika, Institut Teknologi Sepuluh Nopember

Alur kerja versi 3, dari waveform kontinu **AusPass** sampai **katalog terelokasi**:

| Tahap | Isi | Alat |
|---|---|---|
| 0 | Setup, download waveform (jaringan YS, 10 stasiun) dan katalog referensi | ObsPy, FDSN |
| 1 | Fungsi bersama: baca data, koreksi respons, ML | ObsPy |
| 2 | **Picking P dan S** per stasiun per hari | PhaseNet (SeisBench) |
| 3 | **Asosiasi fase** menjadi event (≥ 6 fase, ≥ 4 P, ≥ 1 S) | PyOcto |
| 4 | **Vp/Vs (Wadati)** dan **model 1D minimum** (konsep VELEST) | NonLinLoc |
| 5 | **Lokasi absolut** + koreksi stasiun + **QC (gap, σh, σz, RMS)** | NonLinLoc |
| 6 | Magnitudo lokal | ObsPy |
| 7 | **Relokasi double-difference** | HypoDD |
| 8 | Katalog: Mc, nilai b, Omori, pencocokan katalog global | NumPy |
| 9 | Gambar: PhaseNet, Wadati, model kecepatan, gap, HypoDD, polaritas P, dll. | Matplotlib, Cartopy |
| 10 | Ekspor katalog (CSV + Excel) | openpyxl |

**Data:** stasiun MTNG, ALRB, TL04, TL03, TL02, TL05, TL1B, MALK, NOMU, HADA; 28 Okt 00:00 – 11 Nov 00:00 UTC 2015.

**Kebutuhan:** `pip install obspy seisbench pyocto pyrocko numpy pandas scipy matplotlib cartopy openpyxl`. NonLinLoc (github.com/alomax/NonLinLoc) dan HypoDD 2.1b (github.com/fwaldhauser/HypoDD) dikompilasi sendiri (Linux, macOS, atau WSL di Windows; HypoDD perlu gfortran, dengan MAXEVE dinaikkan ke 6500 di `hypoDD.inc` dan MEV 12000 di `ph2dt.inc`).

Struktur folder: `data/` (miniSEED + `YS.xml`), `katalog_referensi/`, `hasil/` (dibuat otomatis). Tahap 2 paling lama (±40 menit di CPU 2 core). Dengan `JALANKAN_ULANG = False`, tahap berat menggunakan hasil yang sudah tersimpan di `hasil/`."""),
Cd("""import os, sys, json, csv, glob, subprocess
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
os.makedirs('hasil/fig', exist_ok=True); os.makedirs('katalog_referensi', exist_ok=True)
DOWNLOAD = False        # True: unduh ulang data AusPass (±2,3 GB)
JALANKAN_ULANG = False  # True: hitung ulang tahap berat (PhaseNet, asosiasi, model kecepatan, lokasi, HypoDD)
NLL_BIN = os.path.expanduser('~/NonLinLoc/src/bin')     # folder program NLLoc, Vel2Grid, Grid2Time
HYPODD_SRC = os.path.expanduser('~/HypoDD/src')         # berisi ph2dt/ph2dt dan hypoDD/hypoDD"""),
M("## 0. Download waveform AusPass dan katalog referensi"),
Cd("""from obspy import UTCDateTime
STA10 = ['MTNG', 'ALRB', 'TL04', 'TL03', 'TL02', 'TL05', 'TL1B', 'MALK', 'NOMU', 'HADA']
if DOWNLOAD:
    from obspy.clients.fdsn import Client
    c = Client('https://auspass.edu.au'); os.makedirs('data', exist_ok=True)
    c.get_stations(network='YS', station=','.join(STA10), channel='BH?', level='response',
                   starttime=UTCDateTime('2015-10-28'), endtime=UTCDateTime('2015-11-11'), filename='data/YS.xml')
    for s in STA10:
        for i in range(14):
            t = UTCDateTime('2015-10-28') + i * 86400
            c.get_waveforms('YS', s, '*', 'BH?', t, t + 86400, filename=f'data/YS.{s}_{t.strftime("%Y-%m-%d")}.mseed')
import urllib.request
R = 'minlatitude=-11.5&maxlatitude=-6&minlongitude=121.5&maxlongitude=128.5&starttime=2015-10-28&endtime=2015-11-11'
for fn, url in {'isc.txt': f'https://www.isc.ac.uk/fdsnws/event/1/query?{R}&format=text',
                'geofon.txt': f'https://geofon.gfz-potsdam.de/fdsnws/event/1/query?{R}&format=text',
                'usgs.csv': f'https://earthquake.usgs.gov/fdsnws/event/1/query?{R}&format=csv',
                'ga.txt': f'https://auspass.edu.au/fdsnws/event/1/query?{R}&format=text'}.items():
    if not os.path.exists(f'katalog_referensi/{fn}'):
        urllib.request.urlretrieve(url, f'katalog_referensi/{fn}'); print('unduh', fn)
from obspy import read_inventory
inv0 = read_inventory('data/YS.xml')
json.dump({s.code: (s.latitude, s.longitude, s.elevation) for s in inv0[0] if s.code in STA10}, open('hasil/stations.json', 'w'), indent=1)
print(len(glob.glob('data/*.mseed')), 'file miniSEED')"""),
M("## 1. Fungsi bersama\nBaca data harian, koreksi respons instrumen (respons di-cache), dan **ML Hutton & Boore (1987)** dari simulasi Wood-Anderson."),
Cd(clean('seis.py').replace("os.environ.get('DATA', '/home/claude/ws2/data')", "'data'")),
M("""## 2. Picking PhaseNet
PhaseNet (U-Net) mengeluarkan probabilitas P, S, dan noise untuk setiap sampel. Per stasiun per hari dibaca data dengan tambahan 120 s di kedua sisi agar pick di batas hari tidak hilang. Ambang probabilitas 0,3; probabilitas disimpan dan digunakan sebagai bobot pick di tahap lokasi."""),
Cd(guard(clean('p1_phasenet.py'), 'hasil/picks_phasenet.csv')),
M("""## 3. Asosiasi fase PyOcto
Pick dari 10 stasiun dikelompokkan menjadi event. **Keputusan di diagram alir:** kelompok diterima bila memiliki **≥ 6 pick, ≥ 4 P, ≥ 1 S** (dan ≥ 1 stasiun dengan P dan S). Empat P adalah jumlah minimum untuk 4 parameter hiposenter (lat, lon, kedalaman, origin time); sisanya kelebihan data untuk menilai residual. Pick yang tidak masuk event dibuang."""),
Cd(guard(clean('p2_associate.py'), 'hasil/pyocto_events.csv')),
M("## 4a. Wrapper NonLinLoc\nMenulis file kontrol, menjalankan Vel2Grid, Grid2Time, dan NLLoc, lalu membaca hasil (.hyp): lokasi, RMS, gap, σh, σz, residual, jarak, dan azimut per fase."),
Cd(nll_lib),
M("""## 4b. Vp/Vs (diagram Wadati) dan model kecepatan 1D minimum
Wadati: kemiringan (tS − tP) terhadap (tP − t0) per event = Vp/Vs − 1. Model 1D minimum (konsep VELEST): ±300 event terbaik dilokasikan dengan setiap kandidat model tiga lapis, dan model dengan RMS rata-rata terkecil dipilih."""),
Cd(p3_fun),
Cd(guard(p3_main, 'hasil/velmodel.json')),
M("""## 5. Lokasi absolut NonLinLoc, koreksi stasiun, dan QC
Misfit EDT, pencarian oct-tree. Ketidakpastian pick dari probabilitas PhaseNet. Tiga iterasi koreksi stasiun (LOCDELAY).
**Kualitas A:** gap ≤ 180°, σh ≤ 5 km, σz ≤ 10 km, RMS ≤ 0,5 s, nP ≥ 6. **B:** gap ≤ 270°, σh ≤ 15 km, σz ≤ 30 km, RMS ≤ 1 s, nP ≥ 4. **C:** lainnya."""),
Cd(guard(clean('p4_locate.py'), 'hasil/station_delays.json')),
M("## 6. Magnitudo lokal"),
Cd("if JALANKAN_ULANG or 'ML' not in json.load(open('hasil/nll_events.json'))[0]:\n" + '\n'.join(('    ' + l) if l.strip() else l for l in seq(clean('p4b_magnitude.py')).split('\n')) + "\nelse:\n    print('ML sudah ada di hasil/nll_events.json')"),
M("""## 6b. Picking S terarah untuk mainshock
PhaseNet tidak mendapatkan S mainshock (clipping dan coda P panjang). Waktu S diprediksi dari pick P dan Vp/Vs Wadati, komponen horizontal dirotasi ke transversal, lalu onset S dipick dengan AIC (±5 s). Stasiun yang horizontalnya clipping (> 1,6 × 10⁷ *count*) tidak digunakan. Mainshock lalu dilokasikan ulang dengan NonLinLoc."""),
Cd(guard(clean('p4c_mainshock_s.py'), 'hasil/mainshock_s.json')),
M("""## 7. Relokasi HypoDD
Event A/B → `phase.dat` → **ph2dt** (pasangan ≤ 10 km, ≥ 8 selisih waktu) → **hypoDD** (LSQR, 4 set iterasi, model 1D minimum dan Vp/Vs Wadati)."""),
Cd(guard(clean('p5_hypodd.py'), 'hasil/hypodd/hypoDD.reloc')),
M("## 8. Katalog final dan statistik\nLokasi final (HypoDD bila ada), zona dan periode, pencocokan ISC/GEOFON/USGS/GA, offset ML, Mc dan nilai b (Aki), laju sebelum/sesudah, Omori (MLE, c tetap, ML ≥ Mc)."),
Cd(clean('p6_catalog.py')),
M("## 9. Gambar"),
Cd(clean('p7_figs.py')),
M("## 10. Ekspor katalog (CSV + Excel)"),
Cd(clean('p8_export.py')),
M("""## Ringkasan
* Waveform kontinu AusPass (10 stasiun, 14 hari) → **PhaseNet** → **PyOcto** (≥ 4 P, ≥ 6 fase) → **Wadati + model 1D minimum** → **NonLinLoc** + koreksi stasiun → **QC gap/σ/RMS** → **HypoDD** → ML, Mc, b, Omori → katalog.
* Validasi: katalog global, regresi waktu tempuh, polaritas P vs mekanisme USGS.
* Semua output ada di folder `hasil/`."""),
]
nb = nbformat.v4.new_notebook(cells=cells); nb.metadata['kernelspec'] = {'name': 'python3', 'display_name': 'Python 3', 'language': 'python'}
nbformat.write(nb, '/home/claude/ws3/Deteksi_Event_Alor_2015.ipynb'); print(len(cells))
