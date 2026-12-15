"""Ekspor katalog final (CSV + Excel) untuk alur kerja PhaseNet, PyOcto, NonLinLoc, HypoDD."""
import os, json, csv
from obspy import UTCDateTime as U
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
OUT = os.environ.get('OUT', '/home/claude/ws3/out'); O = os.environ.get('DELIVER', '/home/claude/ws3/deliver'); os.makedirs(O, exist_ok=True)
C = json.load(open(f'{OUT}/catalog_final.json')); EV = C['events']; S = json.load(open(f'{OUT}/stats.json'))
STAS = list(json.load(open(f'{OUT}/stations.json')))
T0, T1 = U('2015-10-28'), U('2015-11-11'); MS = [r for r in EV if r['event_id'] == C['mainshock']][0]; FS = [r for r in EV if r['event_id'] == C['foreshock']][0]
MT, FT = U(MS['ot_f']), U(FS['ot_f'])
r3 = lambda v, n=3: round(v, n) if isinstance(v, (int, float)) else v
def row(r):
    rf = r.get('ref') or {}; d = r.get('dd') or {}
    sP = ','.join(sorted(k.split('.')[0] for k in r['picks'] if k.endswith('.P'))); sS = ','.join(sorted(k.split('.')[0] for k in r['picks'] if k.endswith('.S')))
    return {'event_id': r['event_id'], 'origin_time_utc': r['ot_f'][:22].replace('T', ' '), 'origin_time_wita': (U(r['ot_f']) + 8 * 3600).strftime('%Y-%m-%d %H:%M:%S'),
            'lat': r3(r['lat_f'], 4), 'lon': r3(r['lon_f'], 4), 'depth_km': r3(r['dep_f'], 2), 'metode_lokasi': r['metode'],
            'lat_nll': r3(r['lat'], 4), 'lon_nll': r3(r['lon'], 4), 'depth_nll_km': r3(r['depth'], 2), 'sigma_h_km': r3(r['sh'], 2), 'sigma_z_km': r3(r['sz'], 2),
            'rms_s': r3(r['rms'], 3), 'gap_deg': r3(r['gap'], 0), 'jarak_stasiun_terdekat_km': r3(r['dmin'], 1), 'nP': r['nP'], 'nS': r['nS'], 'stasiun_P': sP, 'stasiun_S': sS,
            'ML_mentah': r.get('ML'), 'ML_kalibrasi': r.get('ML_cal'), 'kualitas': r['quality'], 'periode': r['periode'], 'periode_rinci': r['periode_rinci'], 'zona': r['zona'],
            'jarak_mainshock_km': r['d_ms'], 'hypodd_rms_ct_ms': d.get('rct', ''), 'hypodd_n_dt': d.get('nct', ''),
            'katalog_ref': f"{rf['src']}/{rf['author']}" if rf else '', 'ref_id': rf.get('id', ''), 'ref_magtype': rf.get('mt', ''), 'ref_mag': rf.get('mag', ''),
            'ref_lat': rf.get('lat', ''), 'ref_lon': rf.get('lon', ''), 'ref_depth_km': rf.get('dep', ''), 'dt_origin_s': rf.get('dt', ''), 'selisih_episenter_km': rf.get('dd_km', '')}
AB = [row(r) for r in EV if r['quality'] in 'AB']; ALL = [row(r) for r in EV]
PK = []
for r in EV:
    for k, t in r['picks'].items():
        s, ph = k.split('.')
        PK.append({'event_id': r['event_id'], 'kualitas_event': r['quality'], 'stasiun': s, 'fase': ph, 'waktu_tiba_utc': t[:23].replace('T', ' '),
                   'probabilitas_phasenet': r3(r['prob'].get(k, ''), 3), 'residual_s': r3(r['res'].get(k, ''), 3), 'jarak_km': r3(r['dist'].get(s, ''), 1), 'azimut_deg': r3(r['az'].get(s, ''), 0)})
def wcsv(fn, rows):
    with open(f'{O}/{fn}', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
wcsv('katalog_event_AB.csv', AB); wcsv('katalog_semua_lokasi.csv', ALL); wcsv('picks_fase.csv', PK)

wb = Workbook(); NAVY = '233D80'
hf = Font(name='Arial', bold=True, color='FFFFFF'); hfill = PatternFill('solid', fgColor=NAVY); bf = Font(name='Arial', size=10); thin = Side(style='thin', color='D0D5DE')
def sheet(ws, rows, widths=None):
    hdr = list(rows[0]); ws.append(hdr)
    for c in ws[1]: c.font = hf; c.fill = hfill; c.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
    for r in rows: ws.append([r[h] for h in hdr])
    for row_ in ws.iter_rows(min_row=2):
        for c in row_: c.font = bf; c.border = Border(bottom=thin)
    for i, h in enumerate(hdr, 1): ws.column_dimensions[get_column_letter(i)].width = (widths or {}).get(h, max(10, min(28, len(h) + 3)))
    ws.freeze_panes = 'B2'; ws.auto_filter.ref = ws.dimensions; ws.row_dimensions[1].height = 32
W_ = {'origin_time_utc': 22, 'origin_time_wita': 20, 'zona': 30, 'stasiun_P': 30, 'stasiun_S': 30, 'periode_rinci': 24}
ws = wb.active; ws.title = 'Ringkasan'
ws1 = wb.create_sheet('Katalog_AB'); sheet(ws1, AB, W_)
ws2 = wb.create_sheet('Semua_Lokasi'); sheet(ws2, ALL, W_)
ws3 = wb.create_sheet('Picks'); sheet(ws3, PK, {'waktu_tiba_utc': 24})
for wsx in (ws1, ws2):
    for c in wsx['B'][1:] + wsx['C'][1:]: c.number_format = '@'
n = len(AB) + 1; col = {h: get_column_letter(i + 1) for i, h in enumerate(AB[0])}
R = lambda h: f"Katalog_AB!${col[h]}$2:${col[h]}${n}"
ws['A1'] = 'Katalog event jaringan YS (AusPass), 28 Oktober – 10 November 2015: PhaseNet, PyOcto, NonLinLoc, HypoDD'; ws['A1'].font = Font(name='Arial', bold=True, size=14, color=NAVY)
ws['A2'] = 'Stasiun: ' + ', '.join(STAS) + ' | Mainshock: Alor, 4 Nov 2015 03:44 UTC (Mw 6,5)'; ws['A2'].font = Font(name='Arial', italic=True, size=10)
items = [('Jumlah event kualitas A/B', f'=COUNTA({R("event_id")})'),                                                    # B4
         ('  kualitas A', f'=COUNTIF({R("kualitas")},"A")'), ('  kualitas B', f'=COUNTIF({R("kualitas")},"B")'),          # B5, B6
         ('Event kualitas C (lembar Semua_Lokasi)', f'=COUNTIF(Semua_Lokasi!${col["kualitas"]}$2:${col["kualitas"]}${len(ALL) + 1},"C")'),  # B7
         ('Event A/B terelokasi HypoDD', f'=COUNTIF({R("metode_lokasi")},"HypoDD")'),                                     # B8
         ('Zona Alor, sebelum foreshock', f'=COUNTIFS({R("zona")},"Alor*",{R("periode_rinci")},"sebelum foreshock")'),     # B9
         ('Zona Alor, foreshock s.d. mainshock', f'=COUNTIFS({R("zona")},"Alor*",{R("periode_rinci")},"foreshock s.d. mainshock")'),  # B10
         ('Zona Alor, sesudah mainshock', f'=COUNTIFS({R("zona")},"Alor*",{R("periode_rinci")},"sesudah mainshock")'),     # B11
         ('Durasi sebelum foreshock (hari)', round((FT - T0) / 86400, 4)),                                                 # B12
         ('Durasi foreshock s.d. mainshock (hari)', round((MT - FT) / 86400, 4)),                                          # B13
         ('Durasi sesudah mainshock (hari)', round((T1 - MT) / 86400, 4)),                                                 # B14
         ('Laju zona Alor sebelum foreshock (event/hari)', '=B9/B12'), ('Laju zona Alor foreshock s.d. mainshock (event/hari)', '=B10/B13'),  # B15, B16
         ('Laju zona Alor sesudah mainshock (event/hari)', '=B11/B14'), ('Rasio laju sesudah mainshock / sebelum foreshock', '=B17/B15'),    # B17, B18
         ('Median azimuthal gap event A/B (°)', f'=MEDIAN({R("gap_deg")})'), ('Median RMS event A/B (s)', f'=MEDIAN({R("rms_s")})'),             # B19, B20
         ('Event cocok dengan katalog referensi', f'=COUNTIF({R("katalog_ref")},"?*")'),                                    # B21
         ('Median selisih episenter vs katalog (km)', f'=MEDIAN({R("selisih_episenter_km")})'),                             # B22
         ('Offset ML (katalog − ML mentah)', round(C['ml_offset'], 2)),                                                     # B23
         ('Vp/Vs (diagram Wadati)', S['vpvs']), ('Mc (kurvatur maksimum + 0,2)', S['Mc']), ('Nilai b (Aki, MLE)', S['b']), ('Omori p (ML ≥ Mc)', S['omori_p'])]  # B24–B27
ws['A3'] = 'Besaran'; ws['B3'] = 'Nilai'
for c in ws[3][:2]: c.font = hf; c.fill = hfill
for i, (a, b) in enumerate(items, start=4):
    ws.cell(i, 1, a).font = bf; c = ws.cell(i, 2, b); c.font = Font(name='Arial', size=10, color='0000FF' if not str(b).startswith('=') else '000000')
    if a.startswith(('Laju', 'Rasio', 'Median', 'Vp', 'Nilai', 'Omori')): c.number_format = '0.00'
notes = {'C12': 'input: 28 Okt 00:00 UTC s.d. foreshock (3 Nov ' + FT.strftime('%H:%M') + ' UTC)', 'C13': 'input: foreshock s.d. mainshock', 'C14': 'input: mainshock s.d. 11 Nov 00:00 UTC',
         'C23': 'dari notebook: median ML/MLv referensi − ML studi ini', 'C24': 'dari notebook: median kemiringan diagram Wadati + 1', 'C25': 'dari notebook (tahap statistik)', 'C26': 'dari notebook (tahap statistik)', 'C27': 'dari notebook (tahap statistik)'}
for k, v in notes.items(): ws[k] = v; ws[k].font = Font(name='Arial', size=9, italic=True, color='666666')
ws.column_dimensions['A'].width = 52; ws.column_dimensions['B'].width = 14; ws.column_dimensions['C'].width = 52
k0 = 4 + len(items) + 2
ws.cell(k0, 1, 'Keterangan kolom (lembar Katalog_AB)').font = Font(name='Arial', bold=True, color=NAVY)
desc = {'lat/lon/depth_km': 'Hiposenter final: HypoDD bila terelokasi; jika tidak, NonLinLoc (lihat metode_lokasi)', 'lat_nll ... depth_nll_km': 'Hiposenter NonLinLoc (model 1D minimum + koreksi stasiun)',
        'sigma_h_km / sigma_z_km': 'Ketidakpastian horizontal maksimum / vertikal dari PDF NonLinLoc', 'rms_s': 'RMS residual waktu tiba (detik)', 'gap_deg': 'Azimuthal gap stasiun (derajat)',
        'nP/nS, stasiun_P/S': 'Jumlah dan nama stasiun dengan pick P dan S (PhaseNet, terasosiasi PyOcto)', 'ML_mentah / ML_kalibrasi': 'ML Hutton & Boore (1987) median antar-stasiun; kalibrasi = + offset (B23)',
        'kualitas': 'A: gap≤180°, σh≤5 km, σz≤10 km, RMS≤0,5 s, nP≥6; B: gap≤270°, σh≤15 km, σz≤30 km, RMS≤1 s, nP≥4; C: lainnya',
        'zona / periode_rinci': 'Alor: ≤60 km dari mainshock; sebelum foreshock / foreshock s.d. mainshock / mainshock / sesudah mainshock',
        'hypodd_*': 'RMS residual selisih waktu katalog (ms) dan jumlah selisih waktu HypoDD', 'katalog_ref ... selisih_episenter_km': 'Pasangan di ISC/GEOFON/USGS/GA (|Δt|≤10 s, jarak≤120 km)'}
for i, (a, b) in enumerate(desc.items(), start=k0 + 1):
    ws.cell(i, 1, a).font = Font(name='Arial', size=10, bold=True); ws.cell(i, 2, b).font = bf
wb.save(f'{O}/Katalog_Event_Alor_2015.xlsx'); print('ok', len(AB), len(ALL), len(PK))
