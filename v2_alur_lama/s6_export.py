"""Ekspor katalog: CSV + Excel."""
import sys, json, csv; sys.path.insert(0, '/home/claude/ws2/scripts')
from lib import *
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
W = '/home/claude/ws2'; O = f'{W}/deliver'; os.makedirs(O, exist_ok=True)
C = json.load(open(f'{W}/out/catalog_full.json')); EV = C['events']
FORE = U(json.load(open(f'{W}/out/stats.json'))['fore_ot'])
def rinci(r):
    t = U(r['ot'])
    if r['periode'] == 'mainshock': return 'mainshock'
    if r['periode'] == 'sesudah': return 'sesudah mainshock'
    return 'sebelum foreshock' if t < FORE - 1 else 'foreshock s.d. mainshock'
def row(r):
    rf = r.get('ref') or {}
    sP = ','.join(sorted(k.split('.')[0] for k in r['picks'] if k.endswith('.P'))); sS = ','.join(sorted(k.split('.')[0] for k in r['picks'] if k.endswith('.S')))
    return {'event_id': r['event_id'], 'origin_time_utc': r['ot'][:22].replace('T', ' '), 'origin_time_wita': (U(r['ot']) + 8 * 3600).strftime('%Y-%m-%d %H:%M:%S'),
            'lat': r['lat'], 'lon': r['lon'], 'depth_km': r['depth'], 'erh_km': r['erh_km'], 'erz_km': r['erz_km'], 'rms_s': r['rms'], 'gap_deg': r['gap'],
            'nP': r['nP'], 'nS': r['nS'], 'stasiun_P': sP, 'stasiun_S': sS, 'ML_mentah': r['ML'], 'ML_kalibrasi': r['ML_cal'], 'kualitas': r['quality'],
            'periode': r['periode'], 'periode_rinci': rinci(r), 'zona': r['zona'], 'jarak_mainshock_km': r['d_mainshock_km'],
            'katalog_ref': f"{rf['src']}/{rf['author']}" if rf else '', 'ref_id': rf.get('id', ''), 'ref_magtype': rf.get('mt', ''), 'ref_mag': rf.get('mag', ''),
            'ref_lat': rf.get('lat', ''), 'ref_lon': rf.get('lon', ''), 'ref_depth_km': rf.get('dep', ''), 'dt_origin_s': rf.get('dt', ''), 'selisih_episenter_km': rf.get('dd_km', '')}
AB = [row(r) for r in EV if r['quality'] in 'AB']; ALL = [row(r) for r in EV]
PK = []
for r in EV:
    for k, t in r['picks'].items():
        s, ph = k.split('.'); PK.append({'event_id': r['event_id'], 'kualitas_event': r['quality'], 'stasiun': s, 'fase': ph, 'waktu_tiba_utc': t[:23].replace('T', ' '), 'residual_s': r['res'].get(k, '')})
def wcsv(fn, rows):
    with open(f'{O}/{fn}', 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
wcsv('katalog_event_AB.csv', AB); wcsv('katalog_semua_lokasi.csv', ALL); wcsv('picks_fase.csv', PK)

wb = Workbook(); NAVY = '233D80'
hf = Font(name='Arial', bold=True, color='FFFFFF'); hfill = PatternFill('solid', fgColor=NAVY); bf = Font(name='Arial', size=10)
thin = Side(style='thin', color='D0D5DE')
def sheet(ws, rows, widths=None):
    hdr = list(rows[0]); ws.append(hdr)
    for c in ws[1]: c.font = hf; c.fill = hfill; c.alignment = Alignment(horizontal='center', vertical='center', wrap_text=True)
    for r in rows: ws.append([r[h] for h in hdr])
    for row_ in ws.iter_rows(min_row=2):
        for c in row_: c.font = bf; c.border = Border(bottom=thin)
    for i, h in enumerate(hdr, 1): ws.column_dimensions[get_column_letter(i)].width = (widths or {}).get(h, max(10, min(28, len(h) + 3)))
    ws.freeze_panes = 'B2'; ws.auto_filter.ref = ws.dimensions; ws.row_dimensions[1].height = 32
ws = wb.active; ws.title = 'Ringkasan'
ws1 = wb.create_sheet('Katalog_AB'); sheet(ws1, AB, {'origin_time_utc': 22, 'origin_time_wita': 20, 'zona': 30, 'stasiun_P': 26, 'stasiun_S': 26})
ws2 = wb.create_sheet('Semua_Lokasi'); sheet(ws2, ALL, {'origin_time_utc': 22, 'origin_time_wita': 20, 'zona': 30, 'stasiun_P': 26, 'stasiun_S': 26})
ws3 = wb.create_sheet('Picks'); sheet(ws3, PK, {'waktu_tiba_utc': 24})
for wsx in (ws1, ws2):
    for c in wsx['B'][1:] + wsx['C'][1:]: c.number_format = '@'
# ---- Ringkasan with formulas
n = len(AB) + 1; col = {h: get_column_letter(i + 1) for i, h in enumerate(AB[0])}
R = lambda h: f"Katalog_AB!${col[h]}$2:${col[h]}${n}"
ws['A1'] = 'Katalog Event Hasil Deteksi — Jaringan YS (AusPass), 28 Oktober – 10 November 2015'; ws['A1'].font = Font(name='Arial', bold=True, size=14, color=NAVY)
ws['A2'] = 'Stasiun: ' + ', '.join(STAS) + ' | Mainshock: Alor, 4 Nov 2015 03:44 UTC (Mw 6,5)'; ws['A2'].font = Font(name='Arial', italic=True, size=10)
items = [('Jumlah event kualitas A/B', f'=COUNTA({R("event_id")})'),                                                   # B4
         ('  kualitas A', f'=COUNTIF({R("kualitas")},"A")'), ('  kualitas B', f'=COUNTIF({R("kualitas")},"B")'),         # B5, B6
         ('Event kualitas C (lembar Semua_Lokasi)', f'=COUNTIF(Semua_Lokasi!${col["kualitas"]}$2:${col["kualitas"]}${len(ALL) + 1},"C")'),  # B7
         ('Zona Alor, sebelum foreshock', f'=COUNTIFS({R("zona")},"Alor*",{R("periode_rinci")},"sebelum foreshock")'),   # B8
         ('Zona Alor, foreshock s.d. mainshock', f'=COUNTIFS({R("zona")},"Alor*",{R("periode_rinci")},"foreshock s.d. mainshock")'),  # B9
         ('Zona Alor, sesudah mainshock', f'=COUNTIFS({R("zona")},"Alor*",{R("periode")},"sesudah")'),                    # B10
         ('Durasi sebelum foreshock (hari)', round((FORE - T0) / 86400, 3)),                                               # B11
         ('Durasi foreshock s.d. mainshock (hari)', round((MAIN_T - FORE) / 86400, 4)),                                    # B12
         ('Durasi sesudah mainshock (hari)', round((T1 - MAIN_T) / 86400, 3)),                                             # B13
         ('Laju zona Alor sebelum foreshock (event/hari)', '=B8/B11'), ('Laju zona Alor foreshock s.d. mainshock (event/hari)', '=B9/B12'),  # B14, B15
         ('Laju zona Alor sesudah mainshock (event/hari)', '=B10/B13'), ('Rasio laju sesudah mainshock / sebelum foreshock', '=B16/B14'),    # B16, B17
         ('Event cocok dengan katalog referensi', f'=COUNTIF({R("katalog_ref")},"?*")'),                                   # B18
         ('Median selisih episenter vs katalog (km)', f'=MEDIAN({R("selisih_episenter_km")})'),                            # B19
         ('Offset ML (katalog − ML mentah), dari event berpasangan', round(C['ml_offset'], 2))]                             # B20
ws['A3'] = 'Besaran'; ws['B3'] = 'Nilai'
for c in ws[3][:2]: c.font = hf; c.fill = hfill
for i, (a, b) in enumerate(items, start=4):
    ws.cell(i, 1, a).font = bf; c = ws.cell(i, 2, b); c.font = Font(name='Arial', size=10, color='0000FF' if not str(b).startswith('=') else '000000')
    if a.startswith('Laju') or a.startswith('Rasio') or a.startswith('Median'): c.number_format = '0.00'
ws['C11'] = 'input: 28 Okt 00:00 UTC s.d. foreshock (3 Nov ' + FORE.strftime('%H:%M') + ' UTC)'; ws['C12'] = 'input: foreshock s.d. mainshock (4 Nov 03:44 UTC)'; ws['C13'] = 'input: mainshock s.d. 11 Nov 00:00 UTC'; ws['C20'] = 'dihitung di notebook (median ML/MLv referensi − ML studi ini)'
for k in ('C11', 'C12', 'C13', 'C20'): ws[k].font = Font(name='Arial', size=9, italic=True, color='666666')
ws.column_dimensions['A'].width = 52; ws.column_dimensions['B'].width = 14; ws.column_dimensions['C'].width = 48
k0 = 4 + len(items) + 2
ws.cell(k0, 1, 'Keterangan kolom (lembar Katalog_AB)').font = Font(name='Arial', bold=True, color=NAVY)
desc = {'origin_time_utc': 'Waktu terjadinya gempa (UTC), hasil lokasi grid search', 'origin_time_wita': 'Waktu lokal WITA (UTC+8)', 'lat/lon/depth_km': 'Hiposenter hasil grid search model iasp91',
        'erh_km/erz_km': 'Perkiraan ketidakpastian horizontal / vertikal', 'rms_s': 'RMS residual waktu tiba (detik)', 'gap_deg': 'Azimuthal gap stasiun (derajat)',
        'nP/nS, stasiun_P/S': 'Jumlah dan nama stasiun yang dipakai untuk pick P dan S', 'ML_mentah': 'ML Hutton & Boore (1987), median antar-stasiun',
        'ML_kalibrasi': 'ML_mentah + offset terhadap katalog (lihat B17)', 'kualitas': 'A: RMS≤1 s, ≥7 fase, erh≤20 km; B: RMS≤2 s, ≥5 fase; C: lainnya',
        'zona': 'Alor: ≤60 km dari mainshock; selain itu regional', 'periode_rinci': 'sebelum foreshock / foreshock s.d. mainshock / mainshock / sesudah mainshock', 'katalog_ref ... selisih_episenter_km': 'Pasangan di ISC/GEOFON/USGS/GA (|Δt|≤10 s, jarak≤120 km)'}
for i, (a, b) in enumerate(desc.items(), start=k0 + 1):
    ws.cell(i, 1, a).font = Font(name='Arial', size=10, bold=True); ws.cell(i, 2, b).font = bf
wb.save(f'{O}/Katalog_Event_Alor_2015.xlsx'); print('ok', len(AB), len(ALL), len(PK))
