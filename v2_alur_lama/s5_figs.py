"""Semua gambar untuk PPT/laporan + statistik akhir."""
import sys, json, glob, numpy as np; sys.path.insert(0, '/home/claude/ws2/scripts')
from lib import *
from obspy.geodetics import gps2dist_azimuth
from obspy.signal.trigger import recursive_sta_lta
from scipy.optimize import minimize
from scipy.signal import welch
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.dates as mdates
plt.rcParams.update({'font.family': 'Liberation Sans', 'font.size': 12, 'axes.titleweight': 'bold'})
NAVY, YEL, BLUE, GRY, RED, ORG = '#233D80', '#F5B700', '#0077C8', '#8C8C8C', '#C0392B', '#E08E00'
W = '/home/claude/ws2'; F = f'{W}/fig/'
km = lambda a, b, c, d: gps2dist_azimuth(a, b, c, d)[0] / 1e3
C = json.load(open(f'{W}/out/catalog_full.json')); EV = C['events']; REF = C['ref']; OFF = C['ml_offset']
AB = [r for r in EV if r['quality'] in 'AB']; MS = [r for r in EV if r['event_id'] == C['mainshock']][0]
coinc = json.load(open(f'{W}/out/coinc.json')); single = json.load(open(f'{W}/out/single_trig.json'))
S = {}
only = sys.argv[1:] or ['map', 'spec', 'heli', 'coinc', 'events', 'rate', 'fore', 'omori', 'compare', 'depth', 'hypo']
NEAR = min(STAS, key=lambda s: km(*MAIN_LL, *COORD[s]))   # stasiun terdekat mainshock (MTNG)
ZN = 'Alor'
# Penampang A–A': garis utara–selatan melalui mainshock (bujur 124,9°, Timor -> Alor -> Laut Banda), lebar jalur ±100 km
PA, PB, PLON, PW = -10.6, -6.6, 124.9, 100.0
def prof(lat, lon):
    return (lat - PA) * 111.19, (lon - PLON) * 111.19 * np.cos(np.radians(lat))   # jarak sepanjang A–A', jarak tegak lurus (km)
dlon_w = PW / (111.19 * np.cos(np.radians(-8.6)))

# ---------------------------------------------------------------- map
if 'map' in only:
    import cartopy.crs as ccrs, cartopy.feature as cf
    fig = plt.figure(figsize=(10, 8.5)); ax = plt.axes(projection=ccrs.PlateCarree()); ax.set_extent([122.0, 127.8, -10.9, -6.4])
    ax.add_feature(cf.LAND.with_scale('10m'), facecolor='#EDEFF3'); ax.add_feature(cf.OCEAN.with_scale('10m'), facecolor='#DCE8F5'); ax.coastlines('10m', lw=.6, color='#555')
    g = ax.gridlines(draw_labels=True, lw=.3, alpha=.5); g.top_labels = g.right_labels = False
    for per, col, lab in (('sebelum', BLUE, 'Event sebelum mainshock'), ('sesudah', ORG, 'Event sesudah mainshock')):
        s = [r for r in AB if r['periode'] == per]
        ax.scatter([r['lon'] for r in s], [r['lat'] for r in s], s=[12 + 18 * max(r['ML_cal'] or 1, 0.5) ** 2 / 2 for r in s], c=col, alpha=.75, edgecolors='white', lw=.4, zorder=4, label=f'{lab} ({len(s)})')
    rf = [x for x in REF if x['src'] == 'ISC']
    ax.scatter([x['lon'] for x in rf], [x['lat'] for x in rf], marker='x', s=40, c='k', lw=1, zorder=5, label=f'Katalog ISC ({len(rf)})')
    ax.scatter(MS['lon'], MS['lat'], marker='*', s=650, c=RED, edgecolors='k', zorder=7, label='Mainshock (hasil studi ini)')
    for s_, (la, lo) in COORD.items():
        ax.scatter(lo, la, marker='^', s=200, c=NAVY, edgecolors='white', zorder=8)
        ax.text(lo + 0.06, la + 0.06, s_, fontsize=11, fontweight='bold', color=NAVY, zorder=9)
    ax.fill([PLON - dlon_w, PLON + dlon_w, PLON + dlon_w, PLON - dlon_w], [PA, PA, PB, PB], fc='k', alpha=.06, ec='none', zorder=2)
    for xx in (PLON - dlon_w, PLON + dlon_w): ax.plot([xx, xx], [PA, PB], c='k', lw=.8, ls=':', zorder=3)
    ax.plot([PLON, PLON], [PA, PB], c='k', lw=2.2, ls='--', zorder=6, label='Garis penampang A–A′ (jalur ±100 km)')
    for la, t in ((PA, 'A'), (PB, 'A′')):
        ax.text(PLON, la + (-0.02 if t == 'A' else 0.02), t, ha='center', va='top' if t == 'A' else 'bottom', fontsize=17, fontweight='bold', zorder=9,
                bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='k', lw=1))
    ax.legend(loc='lower left', fontsize=10, framealpha=.92)
    ax.set_title('10 stasiun YS (AusPass) dan event hasil deteksi kualitas A/B, 28 Okt – 10 Nov 2015')
    plt.savefig(F + 'map.png', dpi=200, bbox_inches='tight'); plt.close()

# ---------------------------------------------------------------- spectrograms
if 'spec' in only:
    fig, axs = plt.subplots(len(STAS), 1, figsize=(14, 19), sharex=True)
    for ax, s in zip(axs, STAS):
        sens = inv().select(station=s, channel='BHZ')[0][0][0].response.instrument_sensitivity.value
        P, T = [], []
        for f in sorted(glob.glob(f'{DATA}/YS.{s}_*.mseed')):
            tr = read(f).select(channel='BHZ').merge(fill_value=None)[0]; t0 = tr.stats.starttime; d = tr.data
            for k in range(144):
                seg = d[k * 30000:(k + 1) * 30000]; T.append((t0 + k * 600).datetime)
                if len(seg) < 30000 or (np.ma.isMaskedArray(seg) and np.ma.count_masked(seg)): P.append(np.full(513, np.nan)); continue
                fr, p = welch((np.asarray(seg, float) - np.mean(seg)) / sens, fs=50, nperseg=1024)
                P.append(10 * np.log10(np.maximum(p * (2 * np.pi * np.maximum(fr, 1e-3)) ** 2, 1e-30)))
        P = np.array(P).T; sel = (fr > 0.5) & (fr < 20)
        m = ax.pcolormesh(mdates.date2num(T), fr[1:], P[1:], cmap='viridis', shading='auto', vmin=np.nanpercentile(P[sel], 2), vmax=np.nanpercentile(P[sel], 99))
        ax.set_yscale('log'); ax.set_ylim(0.05, 25); ax.set_ylabel('Hz'); ax.text(0.005, 0.85, s, transform=ax.transAxes, color='white', fontweight='bold', fontsize=13)
        ax.axvline(MAIN_T.datetime, c=RED, lw=1.2, ls='--')
    axs[-1].xaxis.set_major_locator(mdates.DayLocator()); axs[-1].xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
    axs[0].set_title('Spectrogram BHZ 10 stasiun (jendela 10 menit); garis merah = mainshock')
    plt.tight_layout(); plt.savefig(F + 'spectrogram.png', dpi=170); plt.close()

# ---------------------------------------------------------------- helicorder RENG
if 'heli' in only:
    fig, ax = plt.subplots(figsize=(14, 8))
    for k in range(14):
        d = T0 + k * 86400; st = read_raw(NEAR, d, d + 86400, 'BHZ').merge(fill_value=0)
        tr = st[0]; tr.detrend('demean'); tr.filter('bandpass', freqmin=FMIN, freqmax=FMAX)
        n = 500; nb = len(tr.data) // n; env = np.abs(tr.data[:nb * n]).reshape(nb, n).max(1)
        if k == 0: med = np.median(env)
        ax.plot(np.arange(nb) * 10 / 3600, k + np.clip(np.log10(env / med) / 2.5, -.45, 1.2), lw=.5, c=NAVY)
    for r in EV:
        t = U(r['ot']); k = int((t - T0) // 86400); hr = ((t - T0) % 86400) / 3600
        c = RED if r['quality'] in 'AB' and r['zona'].startswith(ZN) else (YEL if r['quality'] in 'AB' else '#BBBBBB')
        ax.plot(hr, k - 0.42, '|', ms=6, mew=1.4, c=c)
    ax.set_yticks(range(14)); ax.set_yticklabels([(T0 + 86400 * k).strftime('%d %b') for k in range(14)]); ax.invert_yaxis()
    ax.set_xlim(0, 24); ax.set_xticks(range(0, 25, 2)); ax.set_xlabel('Jam (UTC)')
    ax.plot([], [], '|', c=RED, mew=2, ms=10, label='Event A/B zona Alor'); ax.plot([], [], '|', c=YEL, mew=2, ms=10, label='Event A/B regional'); ax.plot([], [], '|', c='#BBBBBB', mew=2, ms=10, label='Event kualitas C')
    ax.legend(loc='upper center', bbox_to_anchor=(.5, 1.07), ncol=3, frameon=False)
    km_ = int((MAIN_T - T0) // 86400); hm_ = ((MAIN_T - T0) % 86400) / 3600
    ax.annotate('Mainshock', xy=(hm_, km_ - .1), xytext=(hm_ + 3, km_ - .8), color=RED, fontweight='bold', arrowprops=dict(arrowstyle='->', color=RED))
    ax.set_title(f'Helicorder {NEAR} (stasiun terdekat mainshock), BHZ 2–15 Hz, 14 hari', pad=28)
    plt.savefig(F + 'helicorder.png', dpi=200, bbox_inches='tight'); plt.close()

# ---------------------------------------------------------------- coincidence illustration
def record(ax, r, pre=10, post=None, fmin=FMIN, fmax=FMAX, title=None, cf=False):
    t0 = U(r['ot']); picks = r['picks']; post = post or 75
    order = sorted(STAS, key=lambda s: km(r['lat'], r['lon'], *COORD[s]))
    for k, s in enumerate(order):
        st = get3(s, t0 - pre - 60, t0 + post, fmin, fmax); z = st.select(component='Z')[0]
        cfull = recursive_sta_lta(z.data.astype(float), 50, 1000) if cf else None
        z = z.slice(t0 - pre, t0 + post); n0 = len(st.select(component='Z')[0].data) - len(z.data)
        y = z.data / np.abs(z.data).max(); tt_ = z.times() - pre
        ax.plot(tt_, y * 0.45 + k, lw=.5, c=NAVY)
        if cf:
            c = cfull[n0:n0 + len(tt_)]; ax.plot(tt_, k - 0.45 + np.clip(c, 0, 20) / 20 * 0.9, c=ORG, lw=.8)
        d = km(r['lat'], r['lon'], *COORD[s]); ax.text(-pre + 0.5, k + 0.3, f'{s} ({np.hypot(d, r["depth"]):.0f} km)', fontsize=9, fontweight='bold', color=NAVY)
        for ph, col in (('P', RED), ('S', ORG)):
            if f'{s}.{ph}' in picks:
                x = U(picks[f'{s}.{ph}']) - t0; ax.plot([x, x], [k - 0.45, k + 0.45], c=col, lw=1.6)
    ax.set_yticks([]); ax.set_xlim(-pre, post); ax.set_xlabel('Detik sejak origin time'); ax.set_ylim(-0.6, len(order) - 0.4)
    if title: ax.set_title(title, loc='left', fontsize=11)

def lbl(r):
    rf = r.get('ref'); s = f"{r['ot'][:19].replace('T', ' ')} | {r['lat']:.2f}, {r['lon']:.2f}, {r['depth']:.0f} km | ML {r['ML_cal']:.1f}"
    return s + (f" | {rf['src']}/{rf['author']} {rf['mt']} {rf['mag']:.1f}" if rf else ' | tidak ada di katalog')

if 'coinc' in only:
    cand = [x for x in AB if x['quality'] == 'A' and x['periode'] == 'sesudah' and x['zona'].startswith(ZN) and 3600 < U(x['ot']) - MAIN_T < 2 * 86400 and x['nP'] >= 9]
    r = sorted(cand, key=lambda x: (-x['nP'] - x['nS'], x['rms']))[0]; S['coinc_example'] = r['event_id']
    fig, ax = plt.subplots(figsize=(12, 9)); record(ax, r, pre=15, post=50, cf=True, title=f"Aftershock {r['ot'][8:10]} Nov {r['ot'][11:16]} UTC: waveform BHZ (biru) dan rasio STA/LTA (oranye) di 10 stasiun")
    ax.plot([], [], c=NAVY, label='BHZ 2–15 Hz'); ax.plot([], [], c=ORG, label='STA/LTA (skala 0–20)'); ax.plot([], [], c=RED, label='pick P'); ax.plot([], [], c=ORG, lw=3, label='pick S'); ax.legend(loc='upper right', fontsize=9)
    plt.tight_layout(); plt.savefig(F + 'coincidence.png', dpi=200); plt.close()

if 'events' in only:
    fig, ax = plt.subplots(figsize=(12, 8.5)); record(ax, MS, pre=10, post=60, fmin=0.5, fmax=5, title='Mainshock: ' + lbl(MS)); plt.tight_layout(); plt.savefig(F + 'event_mainshock.png', dpi=200); plt.close()
    picks_ = {'after': sorted([x for x in AB if x['periode'] == 'sesudah' and x['zona'].startswith(ZN) and x.get('ref') and x['quality'] == 'A' and x['event_id'] != S.get('coinc_example')], key=lambda x: (x['rms'], -x['nS']))[0],
              'before': sorted([x for x in AB if x['periode'] == 'sebelum' and x['quality'] == 'A' and x['zona'].startswith(ZN)], key=lambda x: (-(x['ML_cal'] or 0)))[0],
              'regional': sorted([x for x in AB if x['quality'] == 'A' and x['zona'] == 'regional' and not x.get('ref')], key=lambda x: (x['rms'], -x['nS']))[0]}
    S['showcase'] = {k: v['event_id'] for k, v in picks_.items()}
    fig, axs = plt.subplots(3, 1, figsize=(12, 19))
    for ax, (k, r) in zip(axs, picks_.items()):
        record(ax, r, pre=8, post=55, title={'after': 'Aftershock', 'before': 'Event sebelum mainshock (zona Alor)', 'regional': 'Event regional tidak terkatalog'}[k] + ': ' + lbl(r))
    plt.tight_layout(); plt.savefig(F + 'event_gallery.png', dpi=170); plt.close()
    for k, r in picks_.items():
        fig, ax = plt.subplots(figsize=(12, 7)); record(ax, r, pre=8, post=55, title=lbl(r)); plt.tight_layout(); plt.savefig(F + f'event_{k}.png', dpi=200); plt.close()

# ---------------------------------------------------------------- rates
zone = [r for r in AB if r['zona'].startswith(ZN) and r is not MS]
bef = [r for r in zone if r['periode'] == 'sebelum']; aft = [r for r in zone if r['periode'] == 'sesudah']
Tb = (MAIN_T - T0) / 86400; Ta = (T1 - MAIN_T) / 86400
FS = min((r for r in EV if r['ML'] and abs(U(r['ot']) - FORE_T) < 40), key=lambda r: (abs(U(r['ot']) - FORE_T) > 15, -(r['ML'] or 0)))
bef_fs = [r for r in bef if U(r['ot']) < U(FS['ot'])]; btw = [r for r in bef if U(r['ot']) >= U(FS['ot'])]
Tbf = (U(FS['ot']) - T0) / 86400
S.update(n_trig={s: len(v) for s, v in single.items()}, n_coinc=len(coinc), n_located=len(EV), nA=sum(r['quality'] == 'A' for r in EV), nB=sum(r['quality'] == 'B' for r in EV), nC=sum(r['quality'] == 'C' for r in EV),
         n_zone_before=len(bef), n_zone_after=len(aft), rate_before=round(len(bef) / Tb, 2), rate_after=round(len(aft) / Ta, 2),
         n_after_24h=sum(1 for r in aft if U(r['ot']) - MAIN_T < 86400), fore_id=FS['event_id'], fore_ot=FS['ot'], fore_ML=FS['ML_cal'], fore_q=FS['quality'],
         fore_d_ms=FS['d_mainshock_km'], n_before_fore=len(bef_fs), rate_before_fore=round(len(bef_fs) / Tbf, 2), n_between=len(btw),
         hours_between=round((MAIN_T - U(FS['ot'])) / 3600, 2), rate_between=round(len(btw) / ((MAIN_T - U(FS['ot'])) / 86400), 1))
if 'rate' in only:
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 7.5), sharex=True)
    days = [T0 + k * 86400 for k in range(15)]
    for lab, sub, col in (('Zona Alor (≤ 60 km)', zone, RED), ('Regional', [r for r in AB if r['zona'] == 'regional'], GRY)):
        cnt = [sum(1 for r in sub if d <= U(r['ot']) < d + 86400) for d in days[:-1]]
        a1.bar([d.datetime for d in days[:-1]], cnt, width=0.4 if lab.startswith('Zona') else -0.4, align='edge', color=col, label=lab)
    a1.axvline(MAIN_T.datetime, c=RED, ls='--'); a1.axvline(U(FS['ot']).datetime, c=ORG, ls=':', lw=2, label='Foreshock Mw 5,7'); a1.set_ylabel('Event A/B per hari'); a1.legend(); a1.set_title('Jumlah event per hari: sebelum vs sesudah mainshock')
    tz = sorted(U(r['ot']).datetime for r in zone); a2.step(tz, np.arange(1, len(tz) + 1), where='post', c=RED, lw=2, label='Zona Alor')
    tr_ = sorted(U(r['ot']).datetime for r in AB if r['zona'] == 'regional'); a2.step(tr_, np.arange(1, len(tr_) + 1), where='post', c=GRY, lw=2, label='Regional')
    a2.axvline(MAIN_T.datetime, c=RED, ls='--'); a2.axvline(U(FS['ot']).datetime, c=ORG, ls=':', lw=2); a2.set_ylabel('Jumlah kumulatif'); a2.legend()
    a2.xaxis.set_major_locator(mdates.DayLocator()); a2.xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
    plt.tight_layout(); plt.savefig(F + 'rate.png', dpi=200); plt.close()

# ---------------------------------------------------------------- foreshock & magnitudo terhadap waktu
if 'fore' in only:
    z_ = sorted(zone + [MS], key=lambda r: r['ot'])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 5.6), gridspec_kw={'width_ratios': [1.6, 1]})
    for ax, (ta, tb_) in ((a1, (T0, T1)), (a2, (U(FS['ot']) - 6 * 3600, MAIN_T + 6 * 3600))):
        sub = [r for r in z_ if ta <= U(r['ot']) < tb_ and r['ML_cal'] is not None]
        col = [BLUE if U(r['ot']) < U(FS['ot']) else (ORG if U(r['ot']) < MAIN_T else '#7A7A7A') for r in sub]
        ax.vlines([U(r['ot']).datetime for r in sub], 0, [r['ML_cal'] for r in sub], colors=col, lw=1)
        ax.scatter([U(r['ot']).datetime for r in sub], [r['ML_cal'] for r in sub], c=col, s=18, zorder=3)
        ax.scatter(U(MS['ot']).datetime, MS['ML_cal'], marker='*', s=520, c=RED, edgecolors='k', zorder=5, label='Mainshock (Mw 6,5)')
        ax.scatter(U(FS['ot']).datetime, FS['ML_cal'], marker='*', s=330, c=YEL, edgecolors='k', zorder=5, label='Foreshock (Mw 5,7)')
        ax.set_ylim(0, 7); ax.set_ylabel('ML kalibrasi'); ax.grid(alpha=.25); ax.set_xlim(ta.datetime, tb_.datetime)
    a1.xaxis.set_major_locator(mdates.DayLocator(interval=2)); a1.xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
    a1.set_title('Magnitudo terhadap waktu, zona Alor (≤ 60 km), 14 hari'); a1.legend(loc='upper left')
    a2.xaxis.set_major_locator(mdates.HourLocator(interval=3)); a2.xaxis.set_major_formatter(mdates.DateFormatter('%d/%H:%M'))
    a2.set_title('Zoom: 6 jam sebelum foreshock s.d. 6 jam sesudah mainshock'); a2.tick_params(axis='x', labelsize=9)
    a2.scatter([], [], c=BLUE, s=18, label='sebelum foreshock'); a2.scatter([], [], c=ORG, s=18, label='antara foreshock–mainshock'); a2.scatter([], [], c='#7A7A7A', s=18, label='sesudah mainshock'); a2.legend(loc='upper left', fontsize=9)
    plt.tight_layout(); plt.savefig(F + 'foreshock.png', dpi=200); plt.close()

# ---------------------------------------------------------------- Omori (MLE, c tetap)
if 'omori' in only:
    t = np.array(sorted((U(r['ot']) - MAIN_T) / 86400 for r in aft)); T = Ta; c = 0.02
    def nll(x):
        K, p = np.exp(x[0]), x[1]
        integ = K * (np.log((T + c) / c) if abs(p - 1) < 1e-6 else ((T + c) ** (1 - p) - c ** (1 - p)) / (1 - p))
        return -(np.sum(np.log(K) - p * np.log(t + c)) - integ)
    best = min((minimize(nll, [np.log(3), p0], method='Nelder-Mead') for p0 in (0.6, 1.0, 1.4)), key=lambda o: o.fun)
    K, p = np.exp(best.x[0]), best.x[1]
    h = 1e-3; f0 = nll(best.x); fpp = (nll(best.x + [0, h]) - 2 * f0 + nll(best.x - [0, h])) / h ** 2; pse = float(1 / np.sqrt(fpp)) if fpp > 0 else np.nan
    S.update(omori_K=round(float(K), 2), omori_p=round(float(p), 2), omori_p_se=round(pse, 2), omori_c=c)
    edges = np.logspace(np.log10(0.01), np.log10(T), 9); cnt, _ = np.histogram(t, edges); mid = np.sqrt(edges[1:] * edges[:-1]); rate = cnt / np.diff(edges)
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.errorbar(mid[cnt > 0], rate[cnt > 0], yerr=np.sqrt(cnt[cnt > 0]) / np.diff(edges)[cnt > 0], fmt='o', c=NAVY, ms=8, capsize=3, label='Aftershock zona Alor (A/B)')
    tt_ = np.logspace(-2, np.log10(T), 100); ax.plot(tt_, K / (tt_ + c) ** p, c=RED, lw=2, label=f'Omori: n(t) = K/(t+c)^p, p = {p:.2f} ± {pse:.2f}'.replace('.', ','))
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('Waktu sejak mainshock (hari)'); ax.set_ylabel('Laju aftershock (event/hari)')
    ax.axhline(S['rate_before_fore'], c=BLUE, ls='--', label=f"Laju sebelum foreshock = {S['rate_before_fore']:.2f}/hari".replace('.', ','))
    ax.legend(fontsize=10); ax.set_title(f'Peluruhan aftershock (n = {len(t)})'); ax.grid(alpha=.3, which='both')
    plt.tight_layout(); plt.savefig(F + 'omori.png', dpi=200); plt.close()

# ---------------------------------------------------------------- catalog comparison
if 'compare' in only:
    m = [r for r in AB if r.get('ref')]
    S['n_matched'] = len(m); S['matched_ids'] = [r['event_id'] for r in m]
    dd = np.array([r['ref']['dd_km'] for r in m]); dt = np.array([r['ref']['dt'] for r in m]); dz = np.array([r['depth'] - r['ref']['dep'] for r in m])
    by = {}
    for r in m: by.setdefault(r['ref']['author'] if r['ref']['src'] == 'ISC' else r['ref']['src'], []).append(r['ref']['dd_km'])
    S['dd_by'] = {k: (len(v), round(float(np.median(v)), 1)) for k, v in by.items()}
    big = [r['ref']['dd_km'] for r in m if r['ref']['mag'] >= 4.5]; S['dd_med_M45'] = (len(big), round(float(np.median(big)), 1) if big else None)
    S.update(dd_med=round(float(np.median(dd)), 1), dd_mean=round(float(dd.mean()), 1), dt_mean=round(float(dt.mean()), 2), dt_std=round(float(dt.std()), 2), dz_med=round(float(np.median(dz)), 1))
    # hit rate vs ISC berdasarkan jarak ke stasiun terdekat
    isc = [x for x in REF if x['src'] == 'ISC']
    def found(x): return any(abs(U(r['ot']) - U(x['ot'])) <= 10 and km(r['lat'], r['lon'], x['lat'], x['lon']) <= 120 for r in EV)
    rows = []
    dn = lambda x: min(km(x['lat'], x['lon'], *COORD[s]) for s in STAS)
    for lo, hi, lab in ((0, 50, '< 50 km'), (50, 100, '50–100 km'), (100, 1e4, '> 100 km')):
        sub = [x for x in isc if lo <= dn(x) < hi]; h = [x for x in sub if found(x)]
        rows.append((lab, len(h), len(sub)))
    S['hit_isc'] = rows
    S['missed_isc_near'] = [(x['ot'][:19], x['mt'], x['mag'], round(dn(x))) for x in isc if dn(x) < 100 and not found(x)]
    fig, axs = plt.subplots(1, 3, figsize=(17, 5.4))
    ax = axs[0]; labs = [r[0] for r in rows]; n = [r[2] for r in rows]; h = [r[1] for r in rows]
    ax.bar(labs, n, color='#DDE3EE', edgecolor=NAVY, label='Event di katalog ISC'); ax.bar(labs, h, color=NAVY, label='Terdeteksi & terlokasi (A/B/C)')
    for i, (a, b) in enumerate(zip(h, n)): ax.text(i, b + 0.3, f'{a}/{b}', ha='center', fontweight='bold', color=NAVY)
    ax.set_ylabel('Jumlah event'); ax.set_title('Hit rate terhadap ISC (jarak ke stasiun terdekat)'); ax.legend(fontsize=9); ax.set_ylim(0, max(n) + 3)
    ax = axs[1]
    ax.hist(dd, bins=np.arange(0, 125, 10), color=BLUE, edgecolor='white'); ax.axvline(np.median(dd), c=RED, ls='--')
    ax.text(np.median(dd) + 2, ax.get_ylim()[1] * .85, f'median {np.median(dd):.0f} km'.replace('.', ','), color=RED)
    ax.set_xlabel('Selisih episenter studi ini – katalog (km)'); ax.set_ylabel('Jumlah event'); ax.set_title(f'Selisih lokasi (n = {len(m)})')
    ax = axs[2]
    for r in m:
        mt = r['ref']['mt'].lower(); col = YEL if mt.startswith('ml') else (RED if mt.startswith('mw') else NAVY)
        ax.scatter(r['ref']['mag'], r['ML'], s=60, c=col, edgecolors=NAVY, zorder=3)
    ax.plot([1, 7], [1, 7], '--', c=GRY, label='1 : 1'); ax.plot([1, 7], [1 - OFF, 7 - OFF], ':', c=RED, label=f'offset −{OFF:.2f}'.replace('.', ','))
    ax.scatter([], [], c=YEL, edgecolors=NAVY, label='ML/MLv (BMKG, IDC)'); ax.scatter([], [], c=NAVY, label='mb / MS'); ax.scatter([], [], c=RED, edgecolors=NAVY, label='Mw')
    ax.set_xlabel('Magnitudo katalog (multi-station)'); ax.set_ylabel('ML studi ini (median stasiun, mentah)'); ax.set_xlim(2, 6.6); ax.set_ylim(0, 6); ax.legend(fontsize=9, loc='upper left'); ax.set_title('Magnitudo')
    plt.tight_layout(); plt.savefig(F + 'compare.png', dpi=200); plt.close()

# ---------------------------------------------------------------- depth section A–A'
if 'depth' in only:
    fig, ax = plt.subplots(figsize=(10, 5)); L = (PB - PA) * 111.19; nin = 0
    for per, col in (('sebelum', BLUE), ('sesudah', ORG)):
        s = [r for r in AB if r['quality'] == 'A' and r['periode'] == per and abs(prof(r['lat'], r['lon'])[1]) <= PW]; nin += len(s)   # kualitas A: kedalaman lebih terkendali
        ax.scatter([prof(r['lat'], r['lon'])[0] for r in s], [r['depth'] for r in s], c=col, s=30, alpha=.7, label=f'{per} mainshock ({len(s)})')
    ax.scatter(prof(MS['lat'], MS['lon'])[0], MS['depth'], marker='*', s=500, c=RED, edgecolors='k', label='mainshock')
    for k, (s_, x_) in enumerate(sorted(((s_, prof(la, lo)[0]) for s_, (la, lo) in COORD.items()), key=lambda v: v[1])):
        ax.plot(x_, -12, '^', c=NAVY, ms=11); ax.text(x_, -27 - 13 * (k % 2), s_, ha='center', fontsize=9, color=NAVY, fontweight='bold')
    for x_, t, ha in ((0, 'A', 'left'), (1, 'A′', 'right')): ax.text(x_, 1.02, t, ha=ha, va='bottom', fontsize=16, fontweight='bold', transform=ax.transAxes)
    ax.axhline(0, c='#999', lw=.6)
    ax.set_xlim(0, L); ax.set_ylim(250, -48); ax.set_xlabel('Jarak sepanjang A–A′ dari selatan ke utara (km)'); ax.set_ylabel('Kedalaman (km)')
    ax.legend(loc='lower left', fontsize=9); ax.set_title(f'Penampang A–A′ (bujur {PLON}°, jalur ±{PW:.0f} km): {nin} event kualitas A'.replace('.', ','), pad=22)
    ax.grid(alpha=.25); plt.tight_layout(); plt.savefig(F + 'depth_section.png', dpi=200); plt.close(); S['n_section'] = nin

# ---------------------------------------------------------------- epicenter & hypocenter: studi ini vs katalog
if 'hypo' in only:
    import cartopy.crs as ccrs, cartopy.feature as cf
    M = sorted(sorted([r for r in AB if r.get('ref')], key=lambda r: -r['ref']['mag'])[:15], key=lambda r: r['ot'])   # 15 event terbesar yang cocok
    S['table_ids'] = [r['event_id'] for r in M]
    ext = [123.3, 126.0, -9.85, -7.85]; zmax = 120
    fig = plt.figure(figsize=(13, 10.4))
    axm = fig.add_axes([0.06, 0.33, 0.62, 0.62], projection=ccrs.PlateCarree()); axm.set_extent(ext)
    axm.add_feature(cf.LAND.with_scale('10m'), facecolor='#EDEFF3'); axm.add_feature(cf.OCEAN.with_scale('10m'), facecolor='#DCE8F5'); axm.coastlines('10m', lw=.6, color='#555')
    g = axm.gridlines(draw_labels=True, lw=.3, alpha=.5); g.top_labels = g.right_labels = False
    axz = fig.add_axes([0.71, 0.33, 0.26, 0.62]); axx = fig.add_axes([0.06, 0.06, 0.62, 0.22])
    for k, r in enumerate(M, 1):
        f = r['ref']; c_ = RED if r['event_id'] == MS['event_id'] else NAVY
        axm.plot([r['lon'], f['lon']], [r['lat'], f['lat']], c='#666', lw=1, zorder=4)
        axz.plot([r['depth'], f['dep']], [r['lat'], f['lat']], c='#666', lw=1); axx.plot([r['lon'], f['lon']], [r['depth'], f['dep']], c='#666', lw=1)
        axm.scatter(f['lon'], f['lat'], marker='s', s=70, fc='white', ec='k', lw=1.4, zorder=5)
        axm.scatter(r['lon'], r['lat'], marker='o', s=95, c=c_, ec='white', lw=.8, zorder=6)
        ox, oy, ha_ = (-0.07, -0.13, 'right') if r['event_id'] == MS['event_id'] else (0.05, 0.05, 'left')
        axm.text(r['lon'] + ox, r['lat'] + oy, str(k), ha=ha_, fontsize=10, fontweight='bold', color=c_, zorder=7,
                 bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=.75))
        for ax_, a, b, fa, fb in ((axz, r['depth'], r['lat'], f['dep'], f['lat']), (axx, r['lon'], r['depth'], f['lon'], f['dep'])):
            ax_.scatter(fa, fb, marker='s', s=55, fc='white', ec='k', lw=1.3, zorder=5); ax_.scatter(a, b, marker='o', s=70, c=c_, ec='white', lw=.6, zorder=6)
        axz.text(r['depth'] + 4, r['lat'] + 0.04, str(k), fontsize=8, color=c_)
    for s_, (la, lo) in COORD.items():
        axm.scatter(lo, la, marker='^', s=170, c=YEL, edgecolors=NAVY, zorder=8); dx_, dy_, ha_ = {'TL04': (0.06, 0.06, 'left'), 'MTNG': (-0.06, 0.08, 'right'), 'TL03': (0.06, -0.13, 'left')}.get(s_, (0.04, -0.07, 'left')); axm.text(lo + dx_, la + dy_, s_, fontsize=10, fontweight='bold', color=NAVY, zorder=9, ha=ha_)
    axm.scatter([], [], marker='o', s=95, c=NAVY, label='Lokasi studi ini (picking P/S + grid search)')
    axm.scatter([], [], marker='s', s=70, fc='white', ec='k', label='Lokasi katalog (ISC/GEOFON/USGS/GA)')
    axm.scatter([], [], marker='o', s=95, c=RED, label='Mainshock (studi ini)'); axm.plot([], [], c='#666', label='Pasangan event yang sama')
    axm.scatter([], [], marker='^', s=170, c=YEL, edgecolors=NAVY, label='Stasiun YS')
    axm.legend(loc='lower left', fontsize=9.5, framealpha=.93); axm.set_title(f'Episenter: studi ini vs katalog ({len(M)} event cocok terbesar)')
    axz.set_ylim(ext[2], ext[3]); axz.set_xlim(0, zmax); axz.set_xlabel('Kedalaman (km)'); axz.set_ylabel('Lintang (°)'); axz.set_title('Hiposenter: lintang–kedalaman'); axz.yaxis.tick_right(); axz.yaxis.set_label_position('right'); axz.grid(alpha=.25)
    axx.set_xlim(ext[0], ext[1]); axx.set_ylim(zmax, 0); axx.set_xlabel('Bujur (°)'); axx.set_ylabel('Kedalaman (km)'); axx.set_title('Hiposenter: bujur–kedalaman', fontsize=11); axx.grid(alpha=.25)
    fig.canvas.draw(); pm = axm.get_position()
    axx.set_position([pm.x0, pm.y0 - 0.29, pm.width, 0.22]); axz.set_position([pm.x1 + 0.025, pm.y0, 0.93 - pm.x1 - 0.025, pm.height])
    dd = [r['ref']['dd_km'] for r in M]; dz = [abs(r['depth'] - r['ref']['dep']) for r in M if r['ref']['dep'] not in (None, '')]
    fig.text(pm.x1 + 0.04, pm.y0 - 0.25, f"Selisih episenter (median): {np.median(dd):.1f} km\nSelisih kedalaman (median): {np.median(dz):.0f} km\nNomor = urutan waktu,\nsama dengan tabel".replace('.', ','),
             fontsize=11, va='bottom', color=NAVY, bbox=dict(boxstyle='round,pad=0.6', fc='#F3F5FA', ec=NAVY))
    plt.savefig(F + 'hypo_compare.png', dpi=200, bbox_inches='tight'); plt.close(); S['dz_median'] = float(np.median(dz))

old = json.load(open(f'{W}/out/stats.json')) if os.path.exists(f'{W}/out/stats.json') else {}
old.update(S); json.dump(old, open(f'{W}/out/stats.json', 'w'), indent=1, default=str); print(json.dumps(S, indent=1, default=str)[:3000])
