import nbformat, re
S = '/home/claude/ws2/scripts/'
def clean(fn):
    s = open(S + fn).read()
    s = re.sub(r'^""".*?"""\n', '', s, flags=re.S)
    s = s.replace("import sys, json, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')\n", '')
    s = s.replace("import sys, json, csv, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')\n", '')
    s = s.replace("import sys, json, glob, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')\n", '')
    s = s.replace("import sys, json, csv; sys.path.insert(0, '/home/claude/ws2/scripts')\n", '')
    s = s.replace('from lib import *\n', '')
    s = s.replace("W = '/home/claude/ws2'; F = f'{W}/fig/'", "F = 'hasil/fig/'")
    s = s.replace("W = '/home/claude/ws2'; O = f'{W}/deliver'; os.makedirs(O, exist_ok=True)", "O = 'hasil'")
    s = s.replace("W = '/home/claude/ws2'\n", '')
    s = s.replace("f'{W}/out/", "f'hasil/").replace("f'{W}/cat/", "f'katalog_referensi/")
    s = s.replace("'/home/claude/ws2/out/", "'hasil/")
    s = s.replace("matplotlib.use('Agg'); ", '').replace('plt.close()', 'plt.show()')
    s = s.replace("only = sys.argv[1:] or [", "only = [")
    return s.strip()
lib = clean('lib.py').replace("os.environ.get('DATA_DIR', '/home/claude/ws2/data')", "'data'").replace("os.environ.get('TT_FILE', '/home/claude/ws2/out/tt_iasp91.npz')", "'hasil/tt_iasp91.npz'")
tt = clean('tt_table.py').replace("np.savez('out/tt_iasp91.npz'", "np.savez('hasil/tt_iasp91.npz'").replace("    print(z,flush=True)\n", "")
M, Cd = nbformat.v4.new_markdown_cell, nbformat.v4.new_code_cell
def guard(code, f):
    """bungkus tahap berat: hitung ulang hanya bila diminta atau hasil belum ada"""
    body = '\n'.join(('    ' + l) if l.strip() else l for l in code.split('\n'))
    return f"if JALANKAN_ULANG or not os.path.exists('{f}'):\n{body}\nelse:\n    print('Memakai hasil tersimpan: {f} (set JALANKAN_ULANG = True untuk menghitung ulang)')"
def seq(code):
    """versi notebook: tanpa multiprocessing (aman di Windows/macOS)"""
    code = code.replace("""if __name__ == '__main__':
    from multiprocessing import Pool
    out = []
    with Pool(2) as pool:
        for n, rec in enumerate(pool.imap(proc, ev, chunksize=4)):""", """if True:
    out = []
    if True:
        for n, rec in enumerate(map(proc, ev)):""")
    code = code.replace("""if __name__ == '__main__':
    from multiprocessing import Pool
""", """if True:
""").replace("with Pool(2) as pool: res = pool.map(reloc, [(r, corr) for r in ok], chunksize=8)", "res = list(map(reloc, [(r, corr) for r in ok]))")
    return code
s1 = clean('s1_detect.py')
s1 = re.sub(r"import time, os\ndef _ready.*?return all\(.*?\)\n", "", s1, flags=re.S).replace("    while not _ready(d): time.sleep(20)\n", "")
cells = [
M("""# Deteksi Event Seismik 10 Stasiun: Gempa Alor 4 November 2015 (Mw 6,5)
**Ahmad Mudzakkir Amin** · Departemen Teknik Geofisika ITS

Notebook ini menjalankan seluruh proses, dari waveform kontinu **AusPass** sampai **katalog event hasil deteksi**:

| Tahap | Isi |
|---|---|
| 0 | Setup, download waveform AusPass (jaringan YS, 10 stasiun) & katalog referensi |
| 1 | Fungsi bersama (baca data, AIC, lokasi grid search, ML) |
| 2 | Quality control (gap/overlap) |
| 3 | Tabel travel time iasp91 (TauP) |
| 4 | Preprocessing + STA/LTA per stasiun + **coincidence trigger (≥ 4 dari 10 stasiun)** |
| 5 | Picking P/S + **lokasi hiposenter** + magnitudo lokal |
| 6 | **Koreksi stasiun** + relokasi |
| 7 | Katalog: deduplikasi, kategori, pencocokan dengan ISC/GEOFON/USGS/GA |
| 8 | Gambar & analisis: sebelum vs sesudah mainshock, foreshock, Omori, perbandingan katalog |
| 9 | Ekspor katalog (CSV + Excel) |

**Data:** jaringan YS (Banda Arc, AusPass), stasiun MTNG, ALRB, TL04, TL03, TL02, TL05, TL1B, MALK, NOMU, HADA; 28 Okt 00:00 – 11 Nov 00:00 UTC 2015.
**Mainshock:** Alor, 4 Nov 2015 03:44 UTC (Mw 6,5), di tengah sebaran 10 stasiun. Foreshock Mw 5,7 pada 3 Nov 21:25 UTC.

Struktur folder: `data/` (miniSEED + `YS.xml`), `katalog_referensi/`, `hasil/` (otomatis dibuat). Paket: `obspy numpy scipy matplotlib openpyxl` (+ `cartopy` untuk peta). Waktu jalan penuh ±2 jam (paling lama di tahap 4 dan 5)."""),
Cd("""import os, json, csv, glob
import numpy as np
import matplotlib.pyplot as plt
os.makedirs('hasil/fig', exist_ok=True); os.makedirs('katalog_referensi', exist_ok=True)
DOWNLOAD = False      # True untuk mengunduh ulang data dari AusPass (±2,3 GB)
JALANKAN_ULANG = False  # True: tahap 4–6 (deteksi, picking, koreksi stasiun) dihitung ulang (±2 jam).
                        # False: bila hasil/ sudah berisi hasilnya, file tersimpan dipakai agar notebook cepat."""),
M("## 0. Download waveform AusPass & katalog referensi\nWaveform diminta per stasiun per hari lewat FDSN web service AusPass. Katalog referensi: ISC, GEOFON, USGS, dan Geoscience Australia (via layanan event AusPass)."),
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
            print(s, t.date)
import urllib.request
R = 'minlatitude=-11.5&maxlatitude=-6&minlongitude=121.5&maxlongitude=128.5&starttime=2015-10-28&endtime=2015-11-11'
for fn, url in {'isc.txt': f'https://www.isc.ac.uk/fdsnws/event/1/query?{R}&format=text',
                'geofon.txt': f'https://geofon.gfz-potsdam.de/fdsnws/event/1/query?{R}&format=text',
                'usgs.csv': f'https://earthquake.usgs.gov/fdsnws/event/1/query?{R}&format=csv',
                'ga.txt': f'https://auspass.edu.au/fdsnws/event/1/query?{R}&format=text'}.items():
    if not os.path.exists(f'katalog_referensi/{fn}'):
        urllib.request.urlretrieve(url, f'katalog_referensi/{fn}'); print('unduh', fn)
print(len(glob.glob('data/*.mseed')), 'file miniSEED')"""),
M("## 1. Fungsi bersama\nPembacaan data + koreksi respons, picker **AIC**, interpolasi travel time iasp91, **lokasi grid search** (kasar → halus, origin time dihitung analitik, RMS residual), dan **ML Hutton & Boore (1987)** dari simulasi Wood-Anderson. Koordinat stasiun dibaca langsung dari StationXML."),
Cd(lib),
M("## 2. Quality control"),
Cd("""from obspy import read, Stream
for s in STAS:
    st = Stream()
    for f in sorted(glob.glob(f'data/YS.{s}_*.mseed')): st += read(f, headonly=True)
    g = [x for x in st.get_gaps(min_gap=1.0) if x[6] > 0]
    print(f'{s}: {len(st)} trace, gap > 1 s: {len(g)}', [(x[3], str(x[4])[:19], round(x[6], 1)) for x in g][:5])"""),
M("## 3. Tabel travel time iasp91\nWaktu tiba P dan S pertama untuk jarak 0–7° dan kedalaman 0–300 km (±3 menit)."),
Cd("if not os.path.exists('hasil/tt_iasp91.npz'):\n" + '\n'.join('    ' + l for l in tt.split('\n'))),
M("""## 4. Deteksi: STA/LTA per stasiun + coincidence trigger
Setiap hari, BHZ kesepuluh stasiun dikoreksi respons dan difilter **2–15 Hz**. Recursive STA/LTA: **STA 1 s, LTA 20 s, ON 4, OFF 1,5**.
Sebuah event diterima bila trigger muncul bersamaan di **≥ 4 dari 10 stasiun** (`coincidence_trigger`): empat stasiun = jumlah minimum pick P untuk 4 parameter (lat, lon, kedalaman, origin time), sekaligus menyaring noise lokal yang hanya muncul di satu atau dua stasiun."""),
Cd(guard(s1, 'hasil/coinc.json')),
M("""## 5. Picking P/S, lokasi hiposenter, magnitudo
1. **P**: STA/LTA pada BHZ mencari onset, lalu **AIC** memperhalus (SNR ≥ 3).
2. **Lokasi awal** dari pick P (≥ 4 stasiun).
3. **S**: AIC pada komponen horizontal (BH1, BH2) di jendela sekitar prediksi S dari lokasi awal; diterima jika energi horizontal naik ≥ 1,5×.
4. **Relokasi** dengan P + S (bobot S 0,5), pick dengan residual > 3 s dibuang.
5. **ML** per stasiun dari pick S, median antar-stasiun.
6. **Kualitas** A: RMS ≤ 1 s, ≥ 7 fase, erh ≤ 20 km; B: RMS ≤ 2 s, ≥ 5 fase; C: lainnya."""),
Cd(guard(seq(clean('s2_pick_locate.py')), 'hasil/events_located_sebelum_koreksi.json')),
M("""## 6. Koreksi stasiun dan relokasi
Residual P/S yang selalu bergeser ke satu arah di sebuah stasiun berasal dari struktur lokal di bawah stasiun (atau selisih jam digitizer). Median residual setiap stasiun dari event A/B dipakai sebagai **koreksi stasiun**, lalu semua event dilokasikan ulang (2 iterasi)."""),
Cd(guard(seq(clean('s2b_station_corr.py')), 'hasil/station_corr.json')),
M("## 7. Katalog: deduplikasi, kategori, pencocokan referensi\nSolusi di batas grid diturunkan ke kualitas C. Event dicocokkan dengan ISC/GEOFON/USGS/GA bila |Δt| ≤ 10 s dan jarak ≤ 120 km. Kategori: **zona Alor** (≤ 60 km dari mainshock) atau regional; **periode** sebelum/sesudah mainshock."),
Cd(clean('s3_catalog.py')),
M("## 8. Gambar & analisis\nPeta + penampang A–A′, spectrogram 10 stasiun, helicorder MTNG, ilustrasi coincidence, record section, laju sebelum/sesudah mainshock, foreshock, **hukum Omori** (MLE, c tetap), perbandingan dengan katalog."),
Cd(clean('s5_figs.py')),
M("## 9. Ekspor katalog (CSV + Excel)"),
Cd(clean('s6_export.py')),
M("""## Ringkasan
* Waveform kontinu AusPass (10 stasiun, 14 hari) → trigger per stasiun → **coincidence ≥ 4 stasiun** → picking P/S → **lokasi grid search** → koreksi stasiun → ML → katalog.
* Mainshock Alor berada di tengah jaringan sehingga terekam di semua stasiun; laju event di zona Alor naik tajam setelah foreshock dan mainshock, lalu meluruh mengikuti pola Omori.
* Semua output ada di folder `hasil/`."""),
]
nb = nbformat.v4.new_notebook(cells=cells); nb.metadata['kernelspec'] = {'name': 'python3', 'display_name': 'Python 3', 'language': 'python'}
nbformat.write(nb, '/home/claude/ws2/Deteksi_Event_Alor_2015.ipynb'); print(len(cells))
