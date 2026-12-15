"""Diagram alir v3 dengan gaya Gambar 4.1 (kotak grup putus-putus + label tahap di kanan, hitam-putih, Helvetica).
Menghasilkan file .drawio (dapat diedit) dan PNG (untuk PPT/laporan) dari definisi yang sama."""
import re, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, Ellipse
from xml.sax.saxutils import escape
C = {1: 80, 2: 220, 3: 370, 4: 520}                      # pusat kolom
GROUPS = [('Persiapan Data', 76, 112), ('Picking &amp; Asosiasi', 204, 240), ('Model Kecepatan &amp; Lokasi', 460, 240),
          ('Relokasi &amp; Magnitudo', 716, 112), ('Analisis &amp; Validasi', 844, 240), ('Pelaporan', 1100, 112)]
# id, jenis, kolom, y-baris, label (html drawio; <br> = baris baru)
N = [('start', 'ell', 3, 0, 'Mulai'),
     ('cat', 'data', 1, 90, 'Katalog ISC, GEOFON, USGS &amp; GA'),
     ('dl', 'proc', 3, 90, 'Unduh waveform &amp; StationXML (AusPass)'),
     ('raw', 'data', 4, 90, 'Waveform kontinu 10 stasiun, 14 hari'),
     ('qc', 'proc', 4, 218, 'QC <i>gap</i> &amp; <i>spectrogram</i>'),
     ('pn', 'proc', 3, 218, '<i>Picking</i> P &amp; S (<i>PhaseNet</i>)'),
     ('pk', 'data', 2, 218, 'Pick P &amp; S + probabilitas'),
     ('asc', 'proc', 2, 346, 'Asosiasi fase (<i>PyOcto</i>)'),
     ('d1', 'dia', 3, 346, '≥ 4 P dan ≥ 6 fase?'),
     ('drop', 'proc', 4, 346, 'Pick dibuang (noise / event kecil)'),
     ('wad', 'proc', 3, 474, 'V<sub>p</sub>/V<sub>s</sub> diagram Wadati'),
     ('vm', 'proc', 4, 474, 'Model 1D minimum (konsep VELEST)'),
     ('nll', 'proc', 4, 602, 'Lokasi <i>NonLinLoc</i> + koreksi stasiun'),
     ('d2', 'dia', 3, 602, 'Kelas A/B? (gap, σ<sub>h</sub>, σ<sub>z</sub>, RMS)'),
     ('cls', 'proc', 2, 602, 'Kelas C (disimpan)'),
     ('dd', 'proc', 3, 730, 'Relokasi <i>HypoDD</i>'),
     ('ml', 'proc', 4, 730, 'M<sub>L</sub>, M<sub>c</sub> &amp; nilai b'),
     ('kf', 'data', 4, 858, 'Katalog final (CSV &amp; Excel)'),
     ('cmp', 'proc', 2, 986, 'Perbandingan katalog global'),
     ('ba', 'proc', 3, 986, 'Sebelum–sesudah, <i>foreshock</i> &amp; Omori'),
     ('val', 'proc', 4, 986, 'Waktu tempuh &amp; polaritas P'),
     ('rep', 'proc', 3, 1114, 'Penyusunan laporan &amp; <i>notebook</i>'),
     ('pres', 'proc', 4, 1114, 'Presentasi hasil'),
     ('end', 'ell', 4, 1242, 'Selesai')]
SZ = {'proc': (84, 84), 'data': (98, 84), 'dia': (92, 92), 'ell': (68, 56)}
def geom(n):
    _, k, col, y, _ = n; w, h = SZ[k]
    return C[col] - w / 2, (y - 4 if k == 'dia' else y), w, h
G = {n[0]: geom(n) for n in N}; K = {n[0]: n[1] for n in N}
# edge: sumber, target, sisi keluar, sisi masuk, titik belok, label, putus-putus
E = [('start', 'dl', 'S', 'N', [], '', 0), ('start', 'cat', 'W', 'N', [(80, 28)], '', 0), ('dl', 'raw', 'E', 'W', [], '', 0),
     ('raw', 'qc', 'S', 'N', [], '', 0), ('qc', 'pn', 'W', 'E', [], '', 0), ('pn', 'pk', 'W', 'E', [], '', 0), ('pk', 'asc', 'S', 'N', [], '', 0),
     ('asc', 'd1', 'E', 'W', [], '', 0), ('d1', 'drop', 'E', 'W', [], 'Tidak', 0), ('d1', 'wad', 'S', 'N', [], 'Ya', 0),
     ('wad', 'vm', 'E', 'W', [], '', 0), ('vm', 'nll', 'S', 'N', [], '', 0), ('nll', 'd2', 'W', 'E', [], '', 0),
     ('d2', 'cls', 'W', 'E', [], 'Tidak', 0), ('d2', 'dd', 'S', 'N', [], 'Ya', 0), ('dd', 'ml', 'E', 'W', [], '', 0), ('ml', 'kf', 'S', 'N', [], '', 0),
     ('kf', 'val', 'S', 'N', [], '', 0), ('kf', 'ba', 'W', 'N', [(370, 900)], '', 0), ('kf', 'cmp', 'W', 'N', [(220, 900)], '', 0),
     ('cat', 'cmp', 'S', 'W', [(80, 1028)], '', 1),
     ('cmp', 'rep', 'S', 'W', [(220, 1156)], '', 0), ('ba', 'rep', 'S', 'N', [], '', 0), ('val', 'rep', 'S', 'N', [(520, 1092), (370, 1092)], '', 0),
     ('rep', 'pres', 'E', 'W', [], '', 0), ('pres', 'end', 'S', 'N', [], '', 0)]
SIDE = {'N': (0.5, 0), 'S': (0.5, 1), 'E': (1, 0.5), 'W': (0, 0.5)}
NODE_ST = {'proc': 'rounded=0;', 'data': 'shape=parallelogram;perimeter=parallelogramPerimeter;fixedSize=1;size=10;', 'dia': 'rhombus;', 'ell': 'ellipse;'}
TXT = 'fontFamily=Helvetica;fontSize=11;fontColor=#000000;'

def drawio(path):
    c = ['<mxCell id="0"/>', '<mxCell id="1" parent="0"/>']
    for k, (lab, y, h) in enumerate(GROUPS, 1):
        c.append(f'<mxCell id="G{k}" value="" style="rounded=0;whiteSpace=wrap;html=1;fillColor=none;strokeColor=#000000;dashed=1;dashPattern=1 3;strokeWidth=2;" vertex="1" parent="1"><mxGeometry x="20" y="{y}" width="570" height="{h}" as="geometry"/></mxCell>')
        c.append(f'<mxCell id="G{k}L" value="{escape(lab)}" style="rounded=0;whiteSpace=wrap;html=1;fillColor=#FFFFFF;strokeColor=#000000;fontFamily=Helvetica;fontSize=15;fontColor=#000000;" vertex="1" parent="1"><mxGeometry x="625" y="{y + h / 2 - 32}" width="110" height="64" as="geometry"/></mxCell>')
    for i, k, col, y, lab in N:
        x, y_, w, h = G[i]
        c.append(f'<mxCell id="{i}" value="{escape(lab)}" style="{NODE_ST[k]}whiteSpace=wrap;html=1;fillColor=#FFFFFF;strokeColor=#000000;{TXT}" vertex="1" parent="1"><mxGeometry x="{x:g}" y="{y_:g}" width="{w}" height="{h}" as="geometry"/></mxCell>')
    for n, (a, b, ex, en, pts, lab, dash) in enumerate(E, 1):
        (x1, y1), (x2, y2) = SIDE[ex], SIDE[en]
        arr = ''.join(f'<mxPoint x="{px}" y="{py}"/>' for px, py in pts)
        off = '<mxPoint x="12" y="0" as="offset"/>' if lab and ex == 'S' else ('<mxPoint x="0" y="-10" as="offset"/>' if lab else '')
        c.append(f'<mxCell id="e{n}" value="{lab}" style="edgeStyle=orthogonalEdgeStyle;rounded=0;orthogonalLoop=1;html=1;endArrow=block;endFill=1;strokeColor=#000000;strokeWidth=1;{TXT}labelBackgroundColor=#FFFFFF;{"dashed=1;" if dash else ""}exitX={x1};exitY={y1};exitDx=0;exitDy=0;entryX={x2};entryY={y2};entryDx=0;entryDy=0;" edge="1" parent="1" source="{a}" target="{b}"><mxGeometry relative="1" as="geometry">{"<Array as=\"points\">" + arr + "</Array>" if pts else ""}{off}</mxGeometry></mxCell>')
    xml = f'<mxfile host="drawio"><diagram name="Diagram Alir" id="alor-flow-v3"><mxGraphModel adaptiveColors="none" background="#FFFFFF" grid="0" page="0"><root>{"".join(c)}</root></mxGraphModel></diagram></mxfile>'
    open(path, 'w', encoding='utf-8').write(xml)

def to_mpl(lab):
    """html drawio -> teks matplotlib (mathtext untuk miring/subskrip)"""
    lab = lab.replace('&amp;', '&')
    def mt(s, cmd): return '$\\mathit{' + s.replace(' ', '\\ ') + '}$' if cmd == 'i' else s
    lab = re.sub(r'<i>(.*?)</i>', lambda m: '$\\mathit{' + m.group(1).replace(' ', '\\ ') + '}$', lab)
    lab = re.sub(r'(\S*?)<sub>(.*?)</sub>', lambda m: '$\\mathregular{' + m.group(1).replace('$', '') + '_{' + m.group(2) + '}}$', lab)
    return lab
def wrap(lab, width):
    """bungkus kata sederhana (dengan perkiraan lebar karakter Helvetica 11 px)"""
    words = re.split(r'(?<!\\) ', lab); lines = [''];
    vis = lambda s: len(re.sub(r'\$\\math\w+\{|\}\$|\\ |_\{|\}', '', s))
    for w in words:
        t = (lines[-1] + ' ' + w).strip()
        if vis(t) * 6.3 > width and lines[-1]: lines.append(w)
        else: lines[-1] = t
    return '\n'.join(lines)

def png(path, dpi=300):
    plt.rcParams.update({'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans', 'mathtext.it': 'Liberation Sans:italic', 'mathtext.bf': 'Liberation Sans:bold'})
    W, H = 750, 1310
    fig = plt.figure(figsize=(W / 100, H / 100)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(10, 10 + W); ax.set_ylim(H - 6, -6); ax.axis('off')
    F = dict(family='Liberation Sans', color='black')
    for lab, y, h in GROUPS:
        ax.add_patch(Rectangle((20, y), 570, h, fill=False, ec='black', lw=1.6, ls=(0, (0.6, 2.2)), zorder=1))
        ax.add_patch(Rectangle((625, y + h / 2 - 32), 110, 64, fc='white', ec='black', lw=0.9, zorder=2))
        ax.text(680, y + h / 2, wrap(lab.replace('&amp;', '&'), 86), ha='center', va='center', fontsize=10.2, linespacing=1.15, zorder=3, **F)
    for i, k, col, y, lab in N:
        x, y_, w, h = G[i]
        if k == 'proc': ax.add_patch(Rectangle((x, y_), w, h, fc='white', ec='black', lw=0.9, zorder=3))
        elif k == 'data': ax.add_patch(Polygon([(x + 10, y_), (x + w, y_), (x + w - 10, y_ + h), (x, y_ + h)], closed=True, fc='white', ec='black', lw=0.9, zorder=3))
        elif k == 'dia': ax.add_patch(Polygon([(x + w / 2, y_), (x + w, y_ + h / 2), (x + w / 2, y_ + h), (x, y_ + h / 2)], closed=True, fc='white', ec='black', lw=0.9, zorder=3))
        else: ax.add_patch(Ellipse((x + w / 2, y_ + h / 2), w, h, fc='white', ec='black', lw=0.9, zorder=3))
        tw = {'proc': 78, 'data': 74, 'dia': 60, 'ell': 60}[k]
        ax.text(x + w / 2, y_ + h / 2, wrap(to_mpl(lab), tw), ha='center', va='center', fontsize=7.9, linespacing=1.2, zorder=6, **F)
    def port(i, s):
        x, y, w, h = G[i]; fx, fy = SIDE[s]; px, py = x + fx * w, y + fy * h
        if K[i] == 'data' and s in 'EW': px += -5 if s == 'E' else 5
        return px, py
    for a, b, ex, en, pts, lab, dash in E:
        p0, p1 = port(a, ex), port(b, en); P = [p0] + list(pts) + [p1]
        Q = [P[0]]
        for q in P[1:]:
            if q[0] != Q[-1][0] and q[1] != Q[-1][1]:
                Q.append((Q[-1][0], q[1]) if ex in 'NS' and len(Q) == 1 else (q[0], Q[-1][1]))
            Q.append(q)
        xs, ys = zip(*Q)
        ax.plot(xs[:-1] + (xs[-1],), ys, c='black', lw=0.8, ls='--' if dash else '-', zorder=2, solid_joinstyle='miter')
        (xa, ya), (xb, yb) = Q[-2], Q[-1]; d = np.hypot(xb - xa, yb - ya); ux, uy = (xb - xa) / d, (yb - ya) / d
        ax.add_patch(Polygon([(xb, yb), (xb - 8 * ux - 3.5 * uy, yb - 8 * uy + 3.5 * ux), (xb - 8 * ux + 3.5 * uy, yb - 8 * uy - 3.5 * ux)], closed=True, fc='black', ec='black', lw=0.5, zorder=4))
        if lab:
            mx, my = ((xa + xb) / 2, (ya + yb) / 2)
            if ex == 'S': ax.text(mx + 14, my, lab, ha='center', va='center', fontsize=7.9, zorder=5, bbox=dict(fc='white', ec='none', pad=1), **F)
            else: ax.text(mx, my - 9, lab, ha='center', va='center', fontsize=7.9, zorder=5, bbox=dict(fc='white', ec='none', pad=1), **F)
    plt.savefig(path, dpi=dpi, facecolor='white'); plt.close()

if __name__ == '__main__':
    drawio('/home/claude/ws3/flow/Diagram_Alir_Deteksi_Event.drawio'); png('/home/claude/ws3/fig/flowchart_v3.png'); print('ok')
