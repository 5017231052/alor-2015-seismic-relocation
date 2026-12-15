"""Pembungkus NonLinLoc (Vel2Grid, Grid2Time, NLLoc): tulis control file, jalankan, baca hasil .hyp."""
import os, subprocess, re, numpy as np
from obspy import UTCDateTime as U
BIN = os.environ.get('NLLBIN', '/home/claude/tools/NonLinLoc/src/bin')
LAT0, LON0 = -8.9, 124.9          # pusat proyeksi (tengah jaringan)

def run(cmd, cwd):
    r = subprocess.run(cmd, cwd=cwd, shell=True, capture_output=True, text=True)
    if r.returncode != 0: raise RuntimeError(cmd + '\n' + r.stdout[-2000:] + r.stderr[-2000:])
    return r.stdout

def model_lines(layers, vpvs):
    """layers: list (kedalaman_atas_km, Vp) ; Vs = Vp / vpvs"""
    return '\n'.join(f'LAYER {z:.1f} {vp:.3f} 0.0 {vp / vpvs:.3f} 0.0 2.7 0.0' for z, vp in layers)

def build_times(work, layers, vpvs, stations):
    """stations: dict kode -> (lat, lon, elev_m)"""
    for d in ('model', 'time', 'loc'): os.makedirs(f'{work}/{d}', exist_ok=True)
    src = '\n'.join(f'GTSRCE {s} LATLON {la:.4f} {lo:.4f} 0.0 {el / 1000:.3f}' for s, (la, lo, el) in stations.items())
    for ph in 'PS':
        ctl = f"""CONTROL 0 54321
TRANS AZIMUTHAL_EQUIDIST WGS-84 {LAT0} {LON0} 0.0
VGOUT ./model/layer
VGTYPE {ph}
VGGRID 2 801 301 0.0 0.0 -3.0 1.0 1.0 1.0 SLOW_LEN
{model_lines(layers, vpvs)}
GTFILES ./model/layer ./time/layer {ph}
GTMODE GRID2D ANGLES_YES
{src}
GT_PLFD 1.0e-3 0
"""
        open(f'{work}/vg_{ph}.in', 'w').write(ctl)
        run(f'{BIN}/Vel2Grid vg_{ph}.in', work); run(f'{BIN}/Grid2Time vg_{ph}.in', work)

def obs_line(sta, ph, t, err):
    t = U(t)
    return f'{sta:<6} ?    ?    ? {ph:<6} ? {t.strftime("%Y%m%d %H%M")} {t.second + t.microsecond / 1e6:9.4f} GAU {err:9.2e} -1.00e+00 -1.00e+00 -1.00e+00 1'

def locate(work, events, name='alor', delays=None, vpvs=1.75):
    """events: list of list (sta, phase, time, err). Hasil: list dict, urut sama dengan input"""
    with open(f'{work}/{name}.obs', 'w') as f:
        for ev in events:
            for p in ev: f.write(obs_line(*p) + '\n')
            f.write('\n')
    dl = '\n'.join(f'LOCDELAY {k} {ph} 1 {v:.3f}' for (k, ph), v in (delays or {}).items())
    ctl = f"""CONTROL 0 54321
TRANS AZIMUTHAL_EQUIDIST WGS-84 {LAT0} {LON0} 0.0
LOCSIG Ahmad Mudzakkir Amin, ITS
LOCFILES ./{name}.obs NLLOC_OBS ./time/layer ./loc/{name}
LOCHYPOUT SAVE_NLLOC_ALL
LOCSEARCH OCT 12 12 4 0.01 20000 1000 0 1
LOCGRID 401 401 128 -400.0 -400.0 -2.0 2.0 2.0 2.0 PROB_DENSITY SAVE
LOCMETH EDT_OT_WT 9999.0 4 -1 -1 {vpvs} 6 -1.0 1
LOCGAU 0.2 0.0
LOCGAU2 0.02 0.05 2.0
LOCPHASEID P P p Pn Pg
LOCPHASEID S S s Sn Sg
LOCQUAL2ERR 0.05 0.1 0.2 0.5 99999.9
LOCANGLES ANGLES_NO 5
LOCPHSTAT 9999.0 -1 9999.0 1.0 1.0 9999.9 -9999.9 9999.9
{dl}
"""
    open(f'{work}/{name}.in', 'w').write(ctl)
    for f in os.listdir(f'{work}/loc'):
        if f.startswith(name + '.'): os.remove(f'{work}/loc/{f}')
    run(f'{BIN}/NLLoc {name}.in', work)
    out = []
    for l in open(f'{work}/loc/{name}.sum.grid0.loc.hyp'):
        if l.startswith('NLLOC '):
            p = l.split('"')[1]; f = f'{work}/{p[2:]}.loc.hyp'
            out.append(parse_sum(f)[0] if os.path.exists(f) else dict(status=False))
    return out, read_delays(f'{work}/loc/{name}.sum.grid0.loc.stat_totcorr')

def read_delays(path):
    d = {}
    if os.path.exists(path):
        for l in open(path):
            f = l.split()
            if f and f[0] == 'LOCDELAY': d[(f[1], f[2])] = float(f[4])
    return d

def parse_sum(path):
    out = []; cur = None; inph = False
    for l in open(path):
        f = l.split()
        if not f: continue
        if f[0] == 'NLLOC':
            cur = dict(status='LOCATED' in l, picks={}, res={}); inph = False
        elif cur is None: continue
        elif f[0] == 'GEOGRAPHIC':
            yr, mo, dy, hh, mi = map(int, f[2:7]); sec = float(f[7])
            cur['ot'] = str(U(yr, mo, dy, hh, mi) + sec); cur['lat'] = float(f[9]); cur['lon'] = float(f[11]); cur['depth'] = float(f[13])
        elif f[0] == 'QUALITY':
            q = dict(zip(f[1::2], f[2::2])); cur['rms'] = float(q['RMS']); cur['nphs'] = int(q['Nphs']); cur['gap'] = float(q['Gap']); cur['dmin'] = float(q['Dist'])
        elif f[0] == 'STATISTICS':
            q = dict(zip(f[1::2], f[2::2]))
            cur['sz'] = float(np.sqrt(max(float(q['ZZ']), 0)))
        elif f[0] == 'QML_OriginUncertainty':
            q = dict(zip(f[1::2], f[2::2])); cur['sh'] = float(q['maxHorUnc'])
        elif f[0] == 'PHASE': inph = True
        elif f[0] == 'END_PHASE': inph = False
        elif inph and '>' in f:
            g = f.index('>'); k = f'{f[0]}.{f[4][0]}'; hm = int(f[7]); t = U(int(f[6][:4]), int(f[6][4:6]), int(f[6][6:8])) + (hm // 100) * 3600 + (hm % 100) * 60 + float(f[8])
            cur['picks'][k] = str(t); cur['res'][k] = float(f[g + 2]); cur.setdefault('w', {})[k] = float(f[g + 3])
            cur.setdefault('dist', {})[f[0]] = float(f[g + 7]); cur.setdefault('az', {})[f[0]] = float(f[g + 8])
            try: cur.setdefault('toa', {})[k] = float(f[g + 10])
            except Exception: pass
        elif f[0] == 'END_NLLOC':
            out.append(cur); cur = None
    return out
