"""Semua gambar alur kerja baru (PhaseNet, PyOcto, NonLinLoc, HypoDD) untuk PPT dan laporan."""
import os, sys, json, glob, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from seis import get3, read_raw, inv
from obspy import UTCDateTime as U
from obspy.geodetics import gps2dist_azimuth
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.dates as mdates
plt.rcParams.update({'font.family': 'Liberation Sans', 'font.size': 12, 'axes.titleweight': 'bold'})
NAVY, YEL, BLUE, GRY, RED, ORG, GRN = '#233D80', '#F5B700', '#0077C8', '#8C8C8C', '#C0392B', '#E08E00', '#2E8B57'
OUT = os.environ.get('OUT', '/home/claude/ws3/out'); F = os.environ.get('FIG', '/home/claude/ws3/fig') + '/'; os.makedirs(F, exist_ok=True)
km = lambda a, b, c, d: gps2dist_azimuth(a, b, c, d)[0] / 1e3
C = json.load(open(f'{OUT}/catalog_final.json')); EV = C['events']; REF = C['ref']; OFF = C['ml_offset']
S = json.load(open(f'{OUT}/stats.json')); VM = json.load(open(f'{OUT}/velmodel.json')); WD = json.load(open(f'{OUT}/wadati.json'))
STA = {k: tuple(v[:2]) for k, v in json.load(open(f'{OUT}/stations.json')).items()}
AB = [r for r in EV if r['quality'] in 'AB']; MS = [r for r in EV if r['event_id'] == C['mainshock']][0]; FS = [r for r in EV if r['event_id'] == C['foreshock']][0]
T0, T1 = U('2015-10-28'), U('2015-11-11'); MT = U(MS['ot_f']); FT = U(FS['ot_f'])
zone = [r for r in AB if r['zona'].startswith('Alor') and r is not MS]
only = sys.argv[1:] or ['map', 'ddmap', 'depth', 'hypo', 'pn', 'wadati', 'vel', 'gap', 'tt', 'pol', 'rate', 'fore', 'omori', 'gr', 'compare', 'heli']
fmt = lambda x, n=1: f'{x:.{n}f}'.replace('.', ',')
PA, PB, PLON, PW = -10.6, -6.6, 124.9, 100.0         # penampang A–A' utara–selatan melalui mainshock, jalur ±100 km
prof = lambda la, lo: ((la - PA) * 111.19, (lo - PLON) * 111.19 * np.cos(np.radians(la)))
dlon_w = PW / (111.19 * np.cos(np.radians(-8.6)))
def base(ax, ext):
    import cartopy.feature as cf
    ax.set_extent(ext); ax.add_feature(cf.LAND.with_scale('10m'), facecolor='#EDEFF3'); ax.add_feature(cf.OCEAN.with_scale('10m'), facecolor='#DCE8F5')
    ax.coastlines('10m', lw=.6, color='#555'); g = ax.gridlines(draw_labels=True, lw=.3, alpha=.5); g.top_labels = g.right_labels = False
def stations(ax, lab=True, s=170, ext=None):
    for k, (la, lo) in STA.items():
        if ext and not (ext[0] < lo < ext[1] and ext[2] < la < ext[3]): continue
        ax.scatter(lo, la, marker='^', s=s, c=YEL, edgecolors=NAVY, zorder=8)
        if lab: ax.text(lo + 0.03, la + 0.03, k, fontsize=10, fontweight='bold', color=NAVY, zorder=9, clip_on=True)
msz = lambda r: 10 + 9 * max(r['ML_cal'] or 1, 0.5) ** 2

# ------------------------------------------------ peta seluruh event final
if 'map' in only:
    import cartopy.crs as ccrs
    fig = plt.figure(figsize=(10, 8.5)); ax = plt.axes(projection=ccrs.PlateCarree()); base(ax, [122.0, 127.8, -10.9, -6.4])
    for q, col, lab in (('A', RED, 'Kualitas A'), ('B', ORG, 'Kualitas B')):
        s = [r for r in EV if r['quality'] == q and r is not MS]
        ax.scatter([r['lon_f'] for r in s], [r['lat_f'] for r in s], s=[msz(r) for r in s], c=col, alpha=.7, edgecolors='white', lw=.3, zorder=4, label=f'{lab} ({len(s)})')
    rf = [x for x in REF if x['src'] == 'ISC']
    ax.scatter([x['lon'] for x in rf], [x['lat'] for x in rf], marker='x', s=40, c='k', lw=1, zorder=5, label=f'Katalog ISC ({len(rf)})')
    ax.scatter(MS['lon_f'], MS['lat_f'], marker='*', s=650, c=RED, edgecolors='k', zorder=7, label='Mainshock (studi ini)')
    stations(ax)
    ax.fill([PLON - dlon_w, PLON + dlon_w, PLON + dlon_w, PLON - dlon_w], [PA, PA, PB, PB], fc='k', alpha=.06, ec='none', zorder=2)
    ax.plot([PLON, PLON], [PA, PB], c='k', lw=2.2, ls='--', zorder=6, label='Garis penampang A–A′ (jalur ±100 km)')
    for la, t in ((PA, 'A'), (PB, 'A′')):
        ax.text(PLON, la, t, ha='center', va='top' if t == 'A' else 'bottom', fontsize=17, fontweight='bold', zorder=9, bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='k', lw=1))
    ax.legend(loc='lower left', fontsize=10, framealpha=.92)
    ax.set_title(f'Katalog final: {S["nA"] + S["nB"]} event kualitas A/B (HypoDD bila terelokasi)')
    plt.savefig(F + 'map.png', dpi=200, bbox_inches='tight'); plt.close()

# ------------------------------------------------ NonLinLoc vs HypoDD (zona Alor)
if 'ddmap' in only:
    import cartopy.crs as ccrs
    dd = [r for r in AB if r.get('dd') and km(r['lat'], r['lon'], MS['lat_f'], MS['lon_f']) < 80]
    ext = [124.25, 125.55, -8.85, -7.85]
    fig = plt.figure(figsize=(16, 7.6))
    for i, (key, ttl) in enumerate((('nll', 'Sebelum: lokasi absolut NonLinLoc'), ('dd', 'Sesudah: relokasi HypoDD'))):
        ax = fig.add_axes([0.03 + 0.49 * i, 0.08, 0.45, 0.84], projection=ccrs.PlateCarree()); base(ax, ext)
        la = [r['lat'] if key == 'nll' else r['dd']['lat'] for r in dd]; lo = [r['lon'] if key == 'nll' else r['dd']['lon'] for r in dd]
        z = [r['depth'] if key == 'nll' else r['dd']['depth'] for r in dd]
        sc = ax.scatter(lo, la, c=z, cmap='viridis_r', vmin=0, vmax=40, s=[msz(r) for r in dd], edgecolors='k', lw=.2, zorder=5)
        m = MS['dd'] if key == 'dd' and MS.get('dd') else MS
        ax.scatter(m['lon'], m['lat'], marker='*', s=600, c=RED, edgecolors='k', zorder=7)
        stations(ax, ext=ext); ax.set_title(f'{ttl} ({len(dd)} event)')
    cb = fig.colorbar(sc, ax=fig.axes, shrink=.7, pad=.01); cb.set_label('Kedalaman (km)')
    plt.savefig(F + 'nll_vs_hypodd.png', dpi=200, bbox_inches='tight'); plt.close()

# ------------------------------------------------ penampang A–A'
if 'depth' in only:
    fig, ax = plt.subplots(figsize=(11, 5.2)); L = (PB - PA) * 111.19; nin = 0
    for per, col in (('sebelum', BLUE), ('sesudah', ORG)):
        s = [r for r in AB if r['periode'] == per and abs(prof(r['lat_f'], r['lon_f'])[1]) <= PW]; nin += len(s)
        ax.scatter([prof(r['lat_f'], r['lon_f'])[0] for r in s], [r['dep_f'] for r in s], c=col, s=[msz(r) * .6 for r in s], alpha=.6, edgecolors='white', lw=.3, label=f'{per} mainshock ({len(s)})')
    ax.scatter(prof(MS['lat_f'], MS['lon_f'])[0], MS['dep_f'], marker='*', s=500, c=RED, edgecolors='k', label='mainshock')
    for k, (s_, x_) in enumerate(sorted(((s_, prof(la, lo)[0]) for s_, (la, lo) in STA.items()), key=lambda v: v[1])):
        ax.plot(x_, -6, '^', c=NAVY, ms=11); ax.text(x_, -14 - 8 * (k % 2), s_, ha='center', fontsize=9, color=NAVY, fontweight='bold')
    for x_, t, ha in ((0, 'A', 'left'), (1, 'A′', 'right')): ax.text(x_, 1.02, t, ha=ha, va='bottom', fontsize=16, fontweight='bold', transform=ax.transAxes)
    ax.set_xlim(0, L); ax.set_ylim(120, -30); ax.axhline(0, c='#999', lw=.6)
    ax.set_xlabel('Jarak sepanjang A–A′ dari selatan ke utara (km)'); ax.set_ylabel('Kedalaman (km)'); ax.grid(alpha=.25)
    ax.legend(loc='lower left', fontsize=9); ax.set_title(f'Penampang A–A′ (bujur {fmt(PLON)}°, jalur ±{PW:.0f} km): {nin} event A/B', pad=22)
    plt.tight_layout(); plt.savefig(F + 'depth_section.png', dpi=200); plt.close(); S['n_section'] = nin

# ------------------------------------------------ studi ini vs katalog
if 'hypo' in only:
    import cartopy.crs as ccrs
    M = sorted(sorted([r for r in AB + ([MS] if MS not in AB else []) if r.get('ref')], key=lambda r: -r['ref']['mag'])[:15], key=lambda r: r['ot_f'])
    S['table_ids'] = [r['event_id'] for r in M]
    ext = [123.3, 126.0, -9.85, -7.85]; zmax = 80
    fig = plt.figure(figsize=(13, 10.4))
    axm = fig.add_axes([0.06, 0.33, 0.62, 0.62], projection=ccrs.PlateCarree()); base(axm, ext)
    axz = fig.add_axes([0.71, 0.33, 0.26, 0.62]); axx = fig.add_axes([0.06, 0.06, 0.62, 0.22])
    for k, r in enumerate(M, 1):
        f = r['ref']; c_ = RED if r is MS else NAVY
        axm.plot([r['lon_f'], f['lon']], [r['lat_f'], f['lat']], c='#666', lw=1, zorder=4)
        axz.plot([r['dep_f'], f['dep']], [r['lat_f'], f['lat']], c='#666', lw=1); axx.plot([r['lon_f'], f['lon']], [r['dep_f'], f['dep']], c='#666', lw=1)
        axm.scatter(f['lon'], f['lat'], marker='s', s=70, fc='white', ec='k', lw=1.4, zorder=5); axm.scatter(r['lon_f'], r['lat_f'], s=95, c=c_, ec='white', lw=.8, zorder=6)
        axm.text(r['lon_f'] + 0.04, r['lat_f'] + 0.04, str(k), fontsize=10, fontweight='bold', color=c_, zorder=7, bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=.75))
        for ax_, a, b, fa, fb in ((axz, r['dep_f'], r['lat_f'], f['dep'], f['lat']), (axx, r['lon_f'], r['dep_f'], f['lon'], f['dep'])):
            ax_.scatter(fa, fb, marker='s', s=55, fc='white', ec='k', lw=1.3, zorder=5); ax_.scatter(a, b, s=70, c=c_, ec='white', lw=.6, zorder=6)
        axz.text(r['dep_f'] + 2, r['lat_f'] + 0.04, str(k), fontsize=8, color=c_)
    stations(axm)
    axm.scatter([], [], s=95, c=NAVY, label='Studi ini (PhaseNet + NonLinLoc + HypoDD)'); axm.scatter([], [], marker='s', s=70, fc='white', ec='k', label='Katalog (ISC/GEOFON/USGS/GA)')
    axm.scatter([], [], s=95, c=RED, label='Mainshock'); axm.plot([], [], c='#666', label='Pasangan event yang sama'); axm.scatter([], [], marker='^', s=170, c=YEL, edgecolors=NAVY, label='Stasiun YS')
    axm.legend(loc='lower left', fontsize=9.5, framealpha=.93); axm.set_title(f'Episenter: studi ini vs katalog ({len(M)} event cocok terbesar)')
    axz.set_ylim(ext[2], ext[3]); axz.set_xlim(0, zmax); axz.set_xlabel('Kedalaman (km)'); axz.set_ylabel('Lintang (°)'); axz.yaxis.tick_right(); axz.yaxis.set_label_position('right'); axz.grid(alpha=.25); axz.set_title('Lintang–kedalaman')
    axx.set_xlim(ext[0], ext[1]); axx.set_ylim(zmax, 0); axx.set_xlabel('Bujur (°)'); axx.set_ylabel('Kedalaman (km)'); axx.grid(alpha=.25); axx.set_title('Bujur–kedalaman', fontsize=11)
    fig.canvas.draw(); pm = axm.get_position()
    axx.set_position([pm.x0, pm.y0 - 0.29, pm.width, 0.22]); axz.set_position([pm.x1 + 0.025, pm.y0, 0.93 - pm.x1 - 0.025, pm.height])
    dd_ = [r['ref']['dd_km'] for r in M]; dz_ = [abs(r['dep_f'] - r['ref']['dep']) for r in M]
    fig.text(pm.x1 + 0.04, pm.y0 - 0.25, f"Selisih episenter (median): {fmt(np.median(dd_))} km\nSelisih kedalaman (median): {np.median(dz_):.0f} km\nNomor = urutan waktu,\nsama dengan tabel", fontsize=11, va='bottom', color=NAVY, bbox=dict(boxstyle='round,pad=0.6', fc='#F3F5FA', ec=NAVY))
    plt.savefig(F + 'hypo_compare.png', dpi=200, bbox_inches='tight'); plt.close()

# ------------------------------------------------ contoh PhaseNet: waveform + probabilitas
if 'pn' in only:
    import seisbench.models as sbm, torch; torch.set_num_threads(2)
    model = sbm.PhaseNet.from_pretrained('instance')
    cand = [r for r in AB if r['quality'] == 'A' and r['periode'] == 'sesudah' and r['zona'].startswith('Alor') and 3600 < U(r['ot_f']) - MT < 2 * 86400]
    ex = sorted(cand, key=lambda x: (-(x['nP'] + x['nS']), x['rms']))[0]; S['pn_example'] = ex['event_id']
    def pnfig(r, fn, ttl, pre=10, post=45, f1=2, f2=15):
        t0 = U(r['ot_f']); order = sorted(STA, key=lambda s: km(r['lat_f'], r['lon_f'], *STA[s]))
        fig, ax = plt.subplots(figsize=(12, 10))
        for k, s in enumerate(order):
            st = read_raw(s, t0 - 90, t0 + 90); st.merge(fill_value=0); st.detrend('demean')
            ann = model.annotate(st)
            z = st.select(channel='BHZ')[0].copy().filter('bandpass', freqmin=f1, freqmax=f2).slice(t0 - pre, t0 + post)
            ax.plot(z.times() - pre, z.data / np.abs(z.data).max() * .42 + k, lw=.5, c=NAVY)
            for ph, col in (('P', RED), ('S', BLUE)):
                a_ = ann.select(channel=f'*_{ph}')
                if a_:
                    a_ = a_[0].slice(t0 - pre, t0 + post); ax.fill_between(a_.times() + (a_.stats.starttime - t0), k - .45, k - .45 + a_.data * .9, color=col, alpha=.25, lw=0)
                kk = f'{s}.{ph}'
                if kk in r['picks']: x = U(r['picks'][kk]) - t0; ax.plot([x, x], [k - .45, k + .45], c=col, lw=1.8)
            ax.text(-pre + .4, k + .28, f'{s} ({km(r["lat_f"], r["lon_f"], *STA[s]):.0f} km)', fontsize=9, fontweight='bold', color=NAVY)
        ax.set_yticks([]); ax.set_xlim(-pre, post); ax.set_ylim(-.6, len(order) - .4); ax.set_xlabel('Detik sejak origin time')
        ax.fill_between([], [], color=RED, alpha=.3, label='Probabilitas P (PhaseNet)'); ax.fill_between([], [], color=BLUE, alpha=.3, label='Probabilitas S (PhaseNet)')
        ax.plot([], [], c=RED, lw=2, label='pick P'); ax.plot([], [], c=BLUE, lw=2, label='pick S'); ax.legend(loc='upper right', fontsize=9, framealpha=.9)
        ax.set_title(ttl, loc='left', fontsize=11); plt.tight_layout(); plt.savefig(F + fn, dpi=200); plt.close()
    pnfig(ex, 'phasenet_example.png', f'PhaseNet pada aftershock {ex["ot_f"][8:10]} Nov {ex["ot_f"][11:19]} UTC (ML {fmt(ex["ML_cal"])}): BHZ 2–15 Hz dan probabilitas fase')
    pnfig(MS, 'phasenet_mainshock.png', f'Mainshock {MS["ot_f"][11:19]} UTC: BHZ 0,5–5 Hz, probabilitas dan pick PhaseNet', pre=10, post=60, f1=0.5, f2=5)

# ------------------------------------------------ Wadati
if 'wadati' in only:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5.6))
    for e in WD['examples']:
        a1.plot(e['tp'], e['ts_tp'], 'o', ms=4, alpha=.5)
    xx = np.linspace(0, max(max(e['tp']) for e in WD['examples']), 10); a1.plot(xx, (WD['vpvs'] - 1) * xx, c=RED, lw=2.5, label=f'median slope = Vp/Vs − 1 = {fmt(WD["vpvs"] - 1, 3)}')
    a1.set_xlabel('tP − t0 (s)'); a1.set_ylabel('tS − tP (s)'); a1.set_title(f'Diagram Wadati ({len(WD["examples"])} event contoh)'); a1.legend(); a1.grid(alpha=.3)
    a2.hist(WD['slopes'], bins=np.arange(1.55, 1.95, .01), color=NAVY, edgecolor='white'); a2.axvline(WD['vpvs'], c=RED, ls='--', lw=2)
    a2.text(WD['vpvs'] + .005, a2.get_ylim()[1] * .9, f'Vp/Vs = {fmt(WD["vpvs"], 3)}\nn = {WD["n"]} event', color=RED, fontweight='bold')
    a2.set_xlabel('Vp/Vs per event'); a2.set_ylabel('Jumlah event'); a2.set_title('Sebaran Vp/Vs per event (≥ 4 stasiun P+S)')
    plt.tight_layout(); plt.savefig(F + 'wadati.png', dpi=200); plt.close()

# ------------------------------------------------ model kecepatan
if 'vel' in only:
    def step(lay, zmax=60):
        z, v = [], []
        for i, (zt, vp) in enumerate(lay):
            zb = lay[i + 1][0] if i + 1 < len(lay) else zmax; z += [zt, zb]; v += [vp, vp]
        return v, z
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw={'width_ratios': [1, 1.6]})
    for m in VM['models']:
        v, z = step(m['layers']); a1.plot(v, z, c='#BBBBBB', lw=1)
    v, z = step(VM['iasp91']['layers']); a1.plot(v, z, c=BLUE, lw=2.5, ls='--', label='iasp91 (awal)')
    v, z = step(VM['best']['layers']); a1.plot(v, z, c=RED, lw=3, label='Model 1D minimum (terbaik)')
    v, z = step(VM['best']['layers']); a1.plot(np.array(v) / VM['vpvs'], z, c=RED, lw=1.8, ls=':', label=f'Vs = Vp / {fmt(VM["vpvs"], 2)}')
    a1.plot([], [], c='#BBBBBB', label='Model kandidat'); a1.set_ylim(60, 0); a1.set_xlim(2.5, 8.6); a1.set_xlabel('Kecepatan (km/s)'); a1.set_ylabel('Kedalaman (km)'); a1.legend(fontsize=9, loc='lower left'); a1.grid(alpha=.3); a1.set_title('Model kecepatan 1D')
    ms_ = sorted(VM['models'], key=lambda m: m['rms'])
    lab = [m['name'] for m in ms_]; a2.barh(range(len(ms_)), [m['rms'] for m in ms_], color=[RED if m['name'] == VM['best']['name'] else NAVY for m in ms_])
    a2.axvline(VM['iasp91']['rms'], c=BLUE, ls='--', lw=2, label=f'iasp91: {fmt(VM["iasp91"]["rms"], 3)} s'); a2.set_yticks(range(len(ms_))); a2.set_yticklabels(lab, fontsize=8); a2.invert_yaxis()
    a2.set_xlim(min(m['rms'] for m in ms_) * .95, max(max(m['rms'] for m in ms_), VM['iasp91']['rms']) * 1.02)
    a2.set_xlabel(f'RMS residual rata-rata (s), {VM["n_events"]} event terbaik'); a2.legend(); a2.set_title('Pencarian model: RMS tiap kandidat'); a2.grid(alpha=.3, axis='x')
    plt.tight_layout(); plt.savefig(F + 'velmodel.png', dpi=200); plt.close()

# ------------------------------------------------ azimuthal gap
if 'gap' in only:
    fig = plt.figure(figsize=(14, 6))
    ax = fig.add_subplot(121, projection='polar'); ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
    az = MS['az']; ds = MS['dist']
    for s in az: ax.plot([0, np.radians(az[s])], [0, ds[s]], c=NAVY, lw=1); ax.scatter(np.radians(az[s]), ds[s], marker='^', s=140, c=YEL, edgecolors=NAVY, zorder=5); ax.text(np.radians(az[s]), ds[s] + 12, s, fontsize=9, ha='center', fontweight='bold', color=NAVY)
    a_ = np.sort(np.radians(list(az.values()))); gaps = np.diff(np.r_[a_, a_[0] + 2 * np.pi]); i = gaps.argmax()
    th = np.linspace(a_[i], a_[i] + gaps[i], 60); ax.fill_between(th, 0, max(ds.values()) * 1.15, color=RED, alpha=.15)
    ax.set_title(f'Cakupan azimut mainshock: gap {MS["gap"]:.0f}°', pad=18); ax.set_rlabel_position(135)
    a2 = fig.add_subplot(122)
    a2.hist([[r['gap'] for r in EV if r['quality'] == q] for q in 'ABC'], bins=np.arange(0, 365, 15), color=[RED, ORG, GRY], stacked=True, label=['Kualitas A', 'Kualitas B', 'Kualitas C'], edgecolor='white')
    a2.axvline(180, c='k', ls='--'); a2.axvline(270, c='k', ls=':'); a2.text(182, a2.get_ylim()[1] * .9, 'batas A\n180°'); a2.text(272, a2.get_ylim()[1] * .9, 'batas B\n270°')
    a2.set_xlabel('Azimuthal gap (°)'); a2.set_ylabel('Jumlah event'); a2.legend(); a2.set_title('Gap seluruh event terlokasi')
    plt.tight_layout(); plt.savefig(F + 'azgap.png', dpi=200); plt.close()

# ------------------------------------------------ regresi waktu tempuh
if 'tt' in only:
    fig, ax = plt.subplots(figsize=(10, 6.5)); TT = {}
    for ph, col in (('P', RED), ('S', BLUE)):
        X, Y = [], []
        for r in AB:
            if r['quality'] != 'A' or r['dep_f'] > 40: continue
            for k, t in r['picks'].items():
                s, p = k.split('.')
                if p == ph and s in r['dist']: X.append(r['dist'][s]); Y.append(U(t) - U(r['ot']))
        X, Y = np.array(X), np.array(Y); sel = X > 60   # di atas ~60 km gelombang pertama cenderung refraksi (Pn/Sn), slope = 1/v
        p = np.polyfit(X[sel], Y[sel], 1); TT[ph] = (round(1 / p[0], 2), round(float(p[1]), 2), int(sel.sum()))
        ax.scatter(X, Y, s=4, c=col, alpha=.15); xx = np.linspace(60, X.max(), 10); ax.plot(xx, np.polyval(p, xx), c=col, lw=2.5, label=f'{ph}: v = {fmt(1 / p[0], 2)} km/s (jarak > 60 km, n = {sel.sum()})')
    S['tt_fit'] = TT; ax.set_xlabel('Jarak episenter (km)'); ax.set_ylabel('Waktu tempuh (s)'); ax.grid(alpha=.3); ax.legend(); ax.set_title('Regresi waktu tempuh, event kualitas A (kedalaman ≤ 40 km)')
    plt.tight_layout(); plt.savefig(F + 'traveltime.png', dpi=200); plt.close()

# ------------------------------------------------ polaritas P mainshock vs mekanisme USGS
if 'pol' in only:
    from obspy.imaging.beachball import beach
    from obspy.taup import TauPyModel
    from obspy.taup.taup_create import build_taup_model
    lay = VM['best']['layers']; nd = f'{OUT}/best.nd'
    with open(nd, 'w') as f:
        for i, (zt, vp) in enumerate(lay):
            zb = lay[i + 1][0] if i + 1 < len(lay) else 200
            for z in (zt, zb): f.write(f'{z:.2f} {vp:.3f} {vp / VM["vpvs"]:.3f} 2.7\n')
            if i == 0: pass
        f.write('200.0 8.1 4.6 3.3\n6371.0 8.1 4.6 3.3\n')
    try:
        build_taup_model(nd, output_folder=OUT); tm = TauPyModel(f'{OUT}/best.npz')
    except Exception as e:
        print('taup model gagal, gunakan iasp91', e); tm = TauPyModel('iasp91')
    res = []
    for r_, name in ((MS, 'mainshock'), (FS, 'foreshock')):
        for s in STA:
            k = f'{s}.P'
            if k not in r_['picks']: continue
            tp = U(r_['picks'][k])
            try:
                z = get3(s, tp - 5, tp + 2, fmin=1, fmax=10).select(component='Z')[0]
            except Exception: continue
            i0 = int((tp - z.stats.starttime) * z.stats.sampling_rate); n = z.data[:i0 - 25]; thr = 4 * np.std(n)
            w = z.data[i0 - 10:i0 + 40]; j = np.argmax(np.abs(w) > thr) if np.any(np.abs(w) > thr) else None
            if j is None: continue
            pol = 1 if w[j] > 0 else -1; snr = np.abs(w).max() / (np.std(n) + 1e-20)
            d = km(r_['lat_f'], r_['lon_f'], *STA[s]); az = gps2dist_azimuth(r_['lat_f'], r_['lon_f'], *STA[s])[1]
            arr = tm.get_ray_paths(source_depth_in_km=max(r_['dep_f'], 1), distance_in_degree=d / 111.19, phase_list=['p', 'P', 'Pn'])
            if not arr: continue
            res.append(dict(ev=name, sta=s, pol=pol, snr=round(float(snr), 1), az=az, toa=arr[0].takeoff_angle, dist=d))
    np1 = (11, 67, -31); np2 = (114, 61, -154)
    def pred(az, toa, sdr):
        st, dp, rk = np.radians(sdr); ph = np.radians(az); ih = np.radians(toa)
        return np.sign(np.cos(rk) * np.sin(dp) * np.sin(ih) ** 2 * np.sin(2 * (ph - st)) - np.cos(rk) * np.cos(dp) * np.sin(2 * ih) * np.cos(ph - st)
                       + np.sin(rk) * np.sin(2 * dp) * (np.cos(ih) ** 2 - np.sin(ih) ** 2 * np.sin(ph - st) ** 2) + np.sin(rk) * np.cos(2 * dp) * np.sin(2 * ih) * np.sin(ph - st))
    for x in res: x['pred'] = int(pred(x['az'], x['toa'], np1))
    fig, axs = plt.subplots(1, 2, figsize=(13, 6.6)); out_pol = {}
    for ax, name in zip(axs, ('mainshock', 'foreshock')):
        ax.add_collection(beach(np1, xy=(0, 0), width=2, facecolor='#F2C9C4', edgecolor='k', linewidth=1.2)); ax.set_xlim(-1.35, 1.35); ax.set_ylim(-1.35, 1.35); ax.set_aspect('equal'); ax.axis('off')
        sub = [x for x in res if x['ev'] == name]; ok = 0
        for x in sub:
            ih = np.radians(x['toa']);
            if x['toa'] > 90: ih = np.radians(180 - x['toa']); azp = (x['az'] + 180) % 360
            else: azp = x['az']
            rr = np.sqrt(2) * np.sin(ih / 2); X = rr * np.sin(np.radians(azp)); Y = rr * np.cos(np.radians(azp))
            ax.scatter(X, Y, s=170, c='k' if x['pol'] > 0 else 'white', edgecolors=GRN if x['pol'] == x['pred'] else RED, lw=2.2, zorder=5)
            ax.text(X * 1.16, Y * 1.16, x['sta'], fontsize=10, fontweight='bold', color=NAVY, zorder=6, ha='center', va='center'); ok += x['pol'] == x['pred']
        out_pol[name] = (ok, len(sub))
        ax.set_title(f'{name.capitalize()}: {ok} dari {len(sub)} polaritas P cocok\ndengan bidang nodal USGS (11/67/−31)', fontsize=12)
    axs[0].scatter([], [], c='k', s=100, label='Kompresi (naik)'); axs[0].scatter([], [], c='white', edgecolors='k', s=100, label='Dilatasi (turun)')
    axs[0].scatter([], [], c='white', edgecolors=GRN, lw=2.2, s=100, label='Cocok dengan prediksi'); axs[0].scatter([], [], c='white', edgecolors=RED, lw=2.2, s=100, label='Tidak cocok')
    fig.legend(*axs[0].get_legend_handles_labels(), loc='lower center', ncol=4, fontsize=10, frameon=False)
    plt.subplots_adjust(top=.86, bottom=.1)
    plt.savefig(F + 'polarity.png', dpi=200, bbox_inches='tight'); plt.close(); S['polarity'] = out_pol; json.dump(res, open(f'{OUT}/polarity.json', 'w'), indent=1)

# ------------------------------------------------ laju harian & kumulatif
if 'rate' in only:
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 7.5), sharex=True); days = [T0 + k * 86400 for k in range(15)]
    reg = [r for r in AB if r['zona'] == 'regional']
    for lab, sub, col, w in (('Zona Alor (≤ 60 km)', zone, RED, .4), ('Regional', reg, GRY, -.4)):
        a1.bar([d.datetime for d in days[:-1]], [sum(1 for r in sub if d <= U(r['ot_f']) < d + 86400) for d in days[:-1]], width=w, align='edge', color=col, label=lab)
    for a in (a1, a2): a.axvline(MT.datetime, c=RED, ls='--'); a.axvline(FT.datetime, c=ORG, ls=':', lw=2)
    a1.plot([], [], c=ORG, ls=':', lw=2, label='Foreshock Mw 5,7'); a1.set_ylabel('Event A/B per hari'); a1.legend(); a1.set_title('Jumlah event per hari: sebelum vs sesudah mainshock')
    for sub, col, lab in ((zone, RED, 'Zona Alor'), (reg, GRY, 'Regional')):
        t_ = sorted(U(r['ot_f']).datetime for r in sub); a2.step(t_, np.arange(1, len(t_) + 1), where='post', c=col, lw=2, label=lab)
    a2.set_ylabel('Jumlah kumulatif'); a2.legend(); a2.xaxis.set_major_locator(mdates.DayLocator()); a2.xaxis.set_major_formatter(mdates.DateFormatter('%d %b'))
    plt.tight_layout(); plt.savefig(F + 'rate.png', dpi=200); plt.close()

if 'fore' in only:
    z_ = sorted(zone + [MS], key=lambda r: r['ot_f'])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 5.6), gridspec_kw={'width_ratios': [1.6, 1]})
    for ax, (ta, tb_) in ((a1, (T0, T1)), (a2, (FT - 6 * 3600, MT + 6 * 3600))):
        sub = [r for r in z_ if ta <= U(r['ot_f']) < tb_ and r['ML_cal'] is not None]
        col = [BLUE if U(r['ot_f']) < FT else (ORG if U(r['ot_f']) < MT else '#7A7A7A') for r in sub]
        ax.vlines([U(r['ot_f']).datetime for r in sub], 0, [r['ML_cal'] for r in sub], colors=col, lw=.8)
        ax.scatter([U(r['ot_f']).datetime for r in sub], [r['ML_cal'] for r in sub], c=col, s=12, zorder=3)
        ax.scatter(MT.datetime, MS['ML_cal'], marker='*', s=520, c=RED, edgecolors='k', zorder=5, label='Mainshock (Mw 6,5)')
        ax.scatter(FT.datetime, FS['ML_cal'], marker='*', s=330, c=YEL, edgecolors='k', zorder=5, label='Foreshock (Mw 5,7)')
        ax.axhline(S['Mc'], c=GRN, ls='--', lw=1); ax.set_ylim(0, 7); ax.set_ylabel('ML terkalibrasi'); ax.grid(alpha=.25); ax.set_xlim(ta.datetime, tb_.datetime)
    a1.xaxis.set_major_locator(mdates.DayLocator(interval=2)); a1.xaxis.set_major_formatter(mdates.DateFormatter('%d %b')); a1.set_title('Magnitudo terhadap waktu, zona Alor, 14 hari'); a1.legend(loc='upper left')
    a2.xaxis.set_major_locator(mdates.HourLocator(interval=3)); a2.xaxis.set_major_formatter(mdates.DateFormatter('%d/%H:%M')); a2.tick_params(axis='x', labelsize=9)
    a2.set_title('Zoom: 6 jam sebelum foreshock s.d. 6 jam sesudah mainshock'); a2.plot([], [], c=GRN, ls='--', label=f'Mc = {fmt(S["Mc"])}'); a2.legend(loc='upper left', fontsize=9)
    plt.tight_layout(); plt.savefig(F + 'foreshock.png', dpi=200); plt.close()

if 'omori' in only:
    t = np.array(sorted((U(r['ot_f']) - MT) / 86400 for r in zone if r['periode'] == 'sesudah' and (r['ML_cal'] or -9) >= S['Mc'])); T = S['T_after']; c = 0.02
    K, p = S['omori_K'], S['omori_p']
    edges = np.logspace(np.log10(0.01), np.log10(T), 10); cnt, _ = np.histogram(t, edges); mid = np.sqrt(edges[1:] * edges[:-1]); rate = cnt / np.diff(edges)
    fig, ax = plt.subplots(figsize=(8, 6)); k_ = cnt > 0
    ax.errorbar(mid[k_], rate[k_], yerr=np.sqrt(cnt[k_]) / np.diff(edges)[k_], fmt='o', c=NAVY, ms=8, capsize=3, label=f'Aftershock zona Alor, ML ≥ Mc ({fmt(S["Mc"])})')
    tt_ = np.logspace(-2, np.log10(T), 100); ax.plot(tt_, K / (tt_ + c) ** p, c=RED, lw=2, label=f'Omori: n(t) = K/(t+c)^p, p = {fmt(p, 2)} ± {fmt(S["omori_p_se"] or 0, 2)}')
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('Waktu sejak mainshock (hari)'); ax.set_ylabel('Laju aftershock (event/hari)')
    ax.legend(fontsize=10); ax.set_title(f'Peluruhan aftershock (n = {len(t)})'); ax.grid(alpha=.3, which='both')
    plt.tight_layout(); plt.savefig(F + 'omori.png', dpi=200); plt.close()

if 'gr' in only:
    M = np.array([r['ML_cal'] for r in AB if r['ML_cal'] is not None]); bins = np.arange(np.floor(M.min() * 10) / 10, M.max() + .1, .1)
    N = np.array([(M >= b_ - 0.05).sum() for b_ in bins]); h, _ = np.histogram(M, np.r_[bins - .05, bins[-1] + .05])
    fig, ax = plt.subplots(figsize=(8.5, 6))
    ax.semilogy(bins, N, 's', c=NAVY, ms=6, label='Kumulatif N(≥M)'); ax.semilogy(bins, np.maximum(h, .8), 'o', mfc='white', c=NAVY, ms=5, label='Non-kumulatif')
    xx = np.linspace(S['Mc'], M.max(), 20); ax.semilogy(xx, 10 ** (S['a'] - S['b'] * xx), c=RED, lw=2.5, label=f'log N = {fmt(S["a"], 2)} − {fmt(S["b"], 2)} M  (b = {fmt(S["b"], 2)} ± {fmt(S["b_se"], 2)})')
    ax.axvline(S['Mc'], c=GRN, ls='--', lw=2, label=f'Mc = {fmt(S["Mc"])} (kurvatur maks. + 0,2)')
    ax.set_xlabel('ML terkalibrasi'); ax.set_ylabel('Jumlah event'); ax.grid(alpha=.3, which='both'); ax.legend(fontsize=10); ax.set_title(f'Distribusi frekuensi–magnitudo, {len(M)} event A/B')
    plt.tight_layout(); plt.savefig(F + 'gutenberg_richter.png', dpi=200); plt.close()

if 'compare' in only:
    m = [r for r in AB if r.get('ref')]; rows = S['hit_isc']
    fig, axs = plt.subplots(1, 3, figsize=(17, 5.4))
    ax = axs[0]; labs = [r[0] for r in rows]; n = [r[2] for r in rows]; h = [r[1] for r in rows]
    ax.bar(labs, n, color='#DDE3EE', edgecolor=NAVY, label='Event di katalog ISC'); ax.bar(labs, h, color=NAVY, label='Terdeteksi studi ini')
    for i, (a, b) in enumerate(zip(h, n)): ax.text(i, b + 0.3, f'{a}/{b}', ha='center', fontweight='bold', color=NAVY)
    ax.set_ylabel('Jumlah event'); ax.set_title('Hit rate terhadap ISC'); ax.legend(fontsize=9); ax.set_ylim(0, max(n) + 3); ax.set_xlabel('Jarak event ke stasiun terdekat')
    ax = axs[1]; dd = np.array([r['ref']['dd_km'] for r in m])
    ax.hist(dd, bins=np.arange(0, 125, 5), color=BLUE, edgecolor='white'); ax.axvline(np.median(dd), c=RED, ls='--')
    ax.text(np.median(dd) + 2, ax.get_ylim()[1] * .85, f'median {fmt(np.median(dd))} km', color=RED)
    ax.set_xlabel('Selisih episenter studi ini – katalog (km)'); ax.set_ylabel('Jumlah event'); ax.set_title(f'Selisih lokasi (n = {len(m)})')
    ax = axs[2]
    for r in m:
        if r.get('ML') is None: continue
        mt = r['ref']['mt'].lower(); col = YEL if mt.startswith('ml') else (RED if mt.startswith('mw') else NAVY)
        ax.scatter(r['ref']['mag'], r['ML'], s=50, c=col, edgecolors=NAVY, zorder=3)
    ax.plot([1, 7], [1, 7], '--', c=GRY, label='1 : 1'); ax.plot([1, 7], [1 - OFF, 7 - OFF], ':', c=RED, label=f'offset {fmt(-OFF, 2)}')
    ax.scatter([], [], c=YEL, edgecolors=NAVY, label='ML/MLv'); ax.scatter([], [], c=NAVY, label='mb / MS'); ax.scatter([], [], c=RED, edgecolors=NAVY, label='Mw')
    ax.set_xlabel('Magnitudo katalog'); ax.set_ylabel('ML studi ini (mentah)'); ax.set_xlim(2, 6.8); ax.set_ylim(0, 6.5); ax.legend(fontsize=9, loc='upper left'); ax.set_title('Magnitudo')
    plt.tight_layout(); plt.savefig(F + 'compare.png', dpi=200); plt.close()

if 'heli' in only:
    NEAR = min(STA, key=lambda s: km(MS['lat_f'], MS['lon_f'], *STA[s]))
    fig, ax = plt.subplots(figsize=(14, 8))
    for k in range(14):
        d = T0 + k * 86400; st = read_raw(NEAR, d, d + 86400).select(channel='BHZ').merge(fill_value=0)
        tr = st[0]; tr.detrend('demean'); tr.filter('bandpass', freqmin=2, freqmax=15)
        n = 500; nb = len(tr.data) // n; env = np.abs(tr.data[:nb * n]).reshape(nb, n).max(1)
        if k == 0: med = np.median(env)
        ax.plot(np.arange(nb) * 10 / 3600, k + np.clip(np.log10(env / med) / 2.5, -.45, 1.2), lw=.5, c=NAVY)
    for r in EV:
        t = U(r['ot_f']); k = int((t - T0) // 86400)
        c = RED if r['quality'] in 'AB' and r['zona'].startswith('Alor') else (YEL if r['quality'] in 'AB' else '#BBBBBB')
        ax.plot(((t - T0) % 86400) / 3600, k - 0.42, '|', ms=6, mew=1.2, c=c)
    ax.set_yticks(range(14)); ax.set_yticklabels([(T0 + 86400 * k).strftime('%d %b') for k in range(14)]); ax.invert_yaxis(); ax.set_xlim(0, 24); ax.set_xticks(range(0, 25, 2)); ax.set_xlabel('Jam (UTC)')
    for c, l in ((RED, 'Event A/B zona Alor'), (YEL, 'Event A/B regional'), ('#BBBBBB', 'Event kualitas C')): ax.plot([], [], '|', c=c, mew=2, ms=10, label=l)
    ax.legend(loc='upper center', bbox_to_anchor=(.5, 1.07), ncol=3, frameon=False)
    ax.set_title(f'Helicorder {NEAR} (stasiun terdekat mainshock), BHZ 2–15 Hz, 14 hari', pad=28)
    plt.savefig(F + 'helicorder.png', dpi=200, bbox_inches='tight'); plt.close()

S.pop('dd_by', None) if False else None
json.dump(S, open(f'{OUT}/stats.json', 'w'), indent=1, default=str); print({k: S[k] for k in ('pn_example', 'tt_fit', 'polarity', 'n_section') if k in S})
