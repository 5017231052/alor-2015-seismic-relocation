"""Fungsi bersama untuk pengolahan data YS (AusPass), gempa Alor 4 November 2015."""
import os, numpy as np
from obspy import read, read_inventory, UTCDateTime as U, Stream

DATA = os.environ.get('DATA_DIR', '/home/claude/ws2/data')
STAS = ['MTNG', 'ALRB', 'TL04', 'TL03', 'TL02', 'TL05', 'TL1B', 'MALK', 'NOMU', 'HADA']
COORD = {}                                     # diisi dari StationXML (lihat _coords)
T0, T1 = U('2015-10-28'), U('2015-11-11')
MAIN_T = U('2015-11-04T03:44:15.19')           # USGS origin time, Mw 6.5 Alor
MAIN_LL = (-8.3381, 124.8754)                  # USGS epicenter
FORE_T = U('2015-11-03T21:25:00')              # foreshock Mw 5.7 (USGS)
GRID = dict(lat=(-11.5, -5.5), lon=(121.5, 128.5))
FMIN, FMAX = 2.0, 15.0
PRE = (0.02, 0.04, 20, 24)                     # pre-filter remove_response (Nyquist 25 Hz)
# respons instrumen di-cache per (stasiun, panjang FFT): hasil sama persis, hanya lebih cepat
from obspy.core.inventory.response import Response
_orig_resp = Response.get_evalresp_response; _RC = {}
def _cached_resp(self, t_samp, nfft, output='VEL', start_stage=None, end_stage=None, **kw):
    k = (id(self), t_samp, nfft, output, start_stage, end_stage)
    if k not in _RC: _RC[k] = _orig_resp(self, t_samp, nfft, output=output, start_stage=start_stage, end_stage=end_stage, **kw)
    return _RC[k][0].copy(), _RC[k][1].copy()
Response.get_evalresp_response = _cached_resp

_INV = None
def inv():
    global _INV
    if _INV is None: _INV = read_inventory(f'{DATA}/YS.xml')
    return _INV

def _coords():
    for net in inv():
        for st in net:
            if st.code in STAS: COORD[st.code] = (round(st.latitude, 4), round(st.longitude, 4))
if os.path.exists(f'{DATA}/YS.xml'): _coords()

def day_file(sta, day): return f'{DATA}/YS.{sta}_{U(day).strftime("%Y-%m-%d")}.mseed'

from collections import OrderedDict
_CACHE = OrderedDict()
def _day(f):
    """cache file harian (mempercepat picking ribuan event)"""
    if f not in _CACHE:
        _CACHE[f] = read(f)
        while len(_CACHE) > 24: _CACHE.popitem(last=False)
    _CACHE.move_to_end(f); return _CACHE[f]

def read_raw(sta, t1, t2, cha='BH?'):
    t1, t2 = U(t1), U(t2); st = Stream()
    d = U(t1.date)
    while d <= t2:
        f = day_file(sta, d)
        if os.path.exists(f): st += _day(f).slice(t1, t2).copy()
        d += 86400
    st = st.select(channel=cha); st.trim(t1, t2)
    return st

def get3(sta, t1, t2, fmin=FMIN, fmax=FMAX, out='VEL', pad=60):
    """3 komponen terkoreksi respons, terfilter. Komponen: Z, 1, 2"""
    t1, t2 = U(t1), U(t2)
    st = read_raw(sta, t1 - pad, t2 + pad); st.merge(method=1, fill_value=0)
    st.detrend('demean'); st.detrend('linear'); st.taper(0.05, max_length=pad / 2)
    st.remove_response(inventory=inv(), output=out, pre_filt=PRE)
    if fmin: st.filter('bandpass', freqmin=fmin, freqmax=fmax, corners=4, zerophase=True)
    st.trim(t1, t2); return st

def aic(x):
    n = len(x); k = np.arange(1, n - 1); c = np.cumsum(x ** 2); s = np.cumsum(x)
    v1 = c[k - 1] / k - (s[k - 1] / k) ** 2
    v2 = (c[-1] - c[k - 1]) / (n - k) - ((s[-1] - s[k - 1]) / (n - k)) ** 2
    a = np.where((v1 > 0) & (v2 > 0), k * np.log(np.maximum(v1, 1e-30)) + (n - k - 1) * np.log(np.maximum(v2, 1e-30)), np.inf)
    a[:5] = np.inf; a[-5:] = np.inf
    return int(np.argmin(a)) + 1

def smooth(x, n): return np.convolve(x, np.ones(max(n, 1)) / max(n, 1), 'same')

# ---------------- travel-time table (iasp91) & location
_TT = None
def tt():
    global _TT
    if _TT is None:
        f = np.load(os.environ.get('TT_FILE', '/home/claude/ws2/out/tt_iasp91.npz')); _TT = {k: f[k] for k in f}
    return _TT

def tt_interp(phase, deg, z):
    T = tt(); D, Z = T['D'], T['Z']; A = T['TP'] if phase == 'P' else T['TS']
    fi = np.clip((deg - D[0]) / (D[1] - D[0]), 0, len(D) - 1.001); fj = np.clip((z - Z[0]) / (Z[1] - Z[0]), 0, len(Z) - 1.001)
    i0 = fi.astype(int); j0 = fj.astype(int); a = fi - i0; b = fj - j0
    return (A[j0, i0] * (1 - a) * (1 - b) + A[j0, i0 + 1] * a * (1 - b) + A[j0 + 1, i0] * (1 - a) * b + A[j0 + 1, i0 + 1] * a * b)

def gc_deg(la1, lo1, la2, lo2):
    la1, lo1, la2, lo2 = map(np.radians, (la1, lo1, la2, lo2))
    c = np.sin(la1) * np.sin(la2) + np.cos(la1) * np.cos(la2) * np.cos(lo1 - lo2)
    return np.degrees(np.arccos(np.clip(c, -1, 1)))

_CG = None
def coarse_grid():
    """grid kasar 0,05° x 10 km; waktu tempuh tiap stasiun dihitung sekali saja"""
    global _CG
    if _CG is None:
        la = np.arange(GRID['lat'][0], GRID['lat'][1], 0.05); lo = np.arange(GRID['lon'][0], GRID['lon'][1], 0.05); z = np.arange(0, 301, 10.0)
        LA, LO, Z = np.meshgrid(la, lo, z, indexing='ij')
        TTC = {(s, ph): tt_interp(ph, gc_deg(LA, LO, *COORD[s]), Z).astype('float32') for s in STAS for ph in 'PS'}
        _CG = (LA, LO, Z, TTC)
    return _CG

def locate(picks, wS=0.5):
    """picks: list of (sta, phase, UTCDateTime, weight). Grid search coarse->fine.
    Return dict lat, lon, depth, ot, rms, residuals."""
    ref = min(p[2] for p in picks)
    obs = np.array([p[2] - ref for p in picks]); w = np.array([p[3] * (1 if p[1] == 'P' else wS) for p in picks])
    def solve(LA, LO, Z):
        pred = np.zeros((len(picks),) + LA.shape)
        for k, (s, ph, t, ww) in enumerate(picks):
            d = gc_deg(LA, LO, *COORD[s]); pred[k] = tt_interp(ph, d, Z)
        r0 = obs[:, None, None, None] - pred                     # obs - travel time = origin estimate
        ot = (w[:, None, None, None] * r0).sum(0) / w.sum()
        res = r0 - ot; rms = np.sqrt((w[:, None, None, None] * res ** 2).sum(0) / w.sum())
        i = np.unravel_index(np.nanargmin(rms), rms.shape)
        return i, rms, ot, res
    LA, LO, Z, TTC = coarse_grid()
    pred = np.array([TTC[(s, ph)] for s, ph, t, ww in picks]); r0 = obs[:, None, None, None] - pred
    ot = (w[:, None, None, None] * r0).sum(0) / w.sum(); res = r0 - ot; rms = np.sqrt((w[:, None, None, None] * res ** 2).sum(0) / w.sum())
    i = np.unravel_index(np.nanargmin(rms), rms.shape)
    c = (LA[i], LO[i], Z[i])
    la = np.arange(c[0] - 0.25, c[0] + 0.251, 0.01); lo = np.arange(c[1] - 0.25, c[1] + 0.251, 0.01); z = np.arange(max(0, c[2] - 20), c[2] + 21, 2.0)
    LA, LO, Z = np.meshgrid(la, lo, z, indexing='ij'); i, rms, ot, res = solve(LA, LO, Z)
    best = rms[i]
    ok = rms <= best + max(0.25, 0.5 * best)                    # rough confidence region
    km = 111.2
    erh = float(np.sqrt(((LA[ok] - LA[i]) * km) ** 2 + ((LO[ok] - LO[i]) * km * np.cos(np.radians(LA[i]))) ** 2).max())
    erz = float(np.abs(Z[ok] - Z[i]).max())
    az = sorted(np.degrees(np.arctan2((COORD[s][1] - LO[i]) * np.cos(np.radians(LA[i])), COORD[s][0] - LA[i])) % 360 for s in {p[0] for p in picks})
    gap = max([(az[(k + 1) % len(az)] - az[k]) % 360 for k in range(len(az))]) if len(az) > 1 else 360
    return dict(lat=float(LA[i]), lon=float(LO[i]), depth=float(Z[i]), ot=ref + float(ot[i]), rms=float(best),
                erh_km=round(erh, 1), erz_km=round(erz, 1), gap=round(float(gap)),
                res={f'{p[0]}.{p[1]}': round(float(res[(k,) + i]), 2) for k, p in enumerate(picks)})

def clean_picks(picks, loc, lim=2.5):
    """buang pick dengan residual terbesar satu per satu (bila > lim detik) lalu relokasi,
    sampai semua residual <= lim; minimal 4 pick P tetap dipertahankan"""
    while True:
        k, v = max(loc['res'].items(), key=lambda kv: abs(kv[1]))
        nP = sum(p[1] == 'P' for p in picks)
        if abs(v) <= lim or len(picks) <= 5 or (k.endswith('.P') and nP <= 4): return picks, loc
        picks = [p for p in picks if f'{p[0]}.{p[1]}' != k]; loc = locate(picks)

# Wood-Anderson (1 zero): input KECEPATAN tanah -> output perpindahan jarum WA (gain 2080)
PAZ_WA = {'poles': [-6.283 + 4.7124j, -6.283 - 4.7124j], 'zeros': [0j], 'gain': 1.0, 'sensitivity': 2080}
def ml_station(sta, tS, R):
    st = get3(sta, U(tS) - 20, U(tS) + 60, fmin=None, out='VEL')
    st.filter('highpass', freq=0.5); st.simulate(paz_remove=None, paz_simulate=PAZ_WA)
    A = np.mean([np.abs(st.select(component=c)[0].slice(U(tS) - 2, U(tS) + 40).data).max() * 1000 for c in '12'])
    return float(np.log10(A) + 1.110 * np.log10(R / 100) + 0.00189 * (R - 100) + 3.0)
