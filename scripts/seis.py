"""Fungsi baca data + magnitudo lokal (dipakai p4b, p6 dan notebook)."""
import os, numpy as np
from collections import OrderedDict
from obspy import read, read_inventory, Stream, UTCDateTime as U
from obspy.core.inventory.response import Response
DATA = os.environ.get('DATA', '/home/claude/ws2/data')
PRE = (0.02, 0.04, 20, 24)
_orig = Response.get_evalresp_response; _RC = {}
def _cached(self, t_samp, nfft, output='VEL', start_stage=None, end_stage=None, **kw):
    k = (id(self), t_samp, nfft, output, start_stage, end_stage)          # respons instrumen di-cache: hasil sama, lebih cepat
    if k not in _RC: _RC[k] = _orig(self, t_samp, nfft, output=output, start_stage=start_stage, end_stage=end_stage, **kw)
    return _RC[k][0].copy(), _RC[k][1].copy()
Response.get_evalresp_response = _cached
_INV = None
def inv():
    global _INV
    if _INV is None: _INV = read_inventory(f'{DATA}/YS.xml')
    return _INV
_C = OrderedDict()
def _day(f):
    if f not in _C:
        _C[f] = read(f)
        while len(_C) > 24: _C.popitem(last=False)
    _C.move_to_end(f); return _C[f]
def read_raw(sta, t1, t2):
    t1, t2 = U(t1), U(t2); st = Stream(); d = U(t1.date)
    while d <= t2:
        f = f'{DATA}/YS.{sta}_{d.strftime("%Y-%m-%d")}.mseed'
        if os.path.exists(f): st += _day(f).slice(t1, t2).copy()
        d += 86400
    return st
def get3(sta, t1, t2, fmin=2, fmax=15, out='VEL', pad=60):
    t1, t2 = U(t1), U(t2)
    st = read_raw(sta, t1 - pad, t2 + pad); st.merge(method=1, fill_value=0)
    st.detrend('demean'); st.detrend('linear'); st.taper(0.05, max_length=pad / 2)
    st.remove_response(inventory=inv(), output=out, pre_filt=PRE)
    if fmin: st.filter('bandpass', freqmin=fmin, freqmax=fmax, corners=4, zerophase=True)
    st.trim(t1, t2); return st
# Wood-Anderson (1 zero): input kecepatan tanah -> perpindahan jarum WA (gain 2080)
PAZ_WA = {'poles': [-6.283 + 4.7124j, -6.283 - 4.7124j], 'zeros': [0j], 'gain': 1.0, 'sensitivity': 2080}
def ml_station(sta, tS, R):
    """ML Hutton & Boore (1987): A = amplitudo maksimum WA (mm), rata-rata 2 komponen horizontal"""
    st = get3(sta, U(tS) - 20, U(tS) + 60, fmin=None)
    st.filter('highpass', freq=0.5); st.simulate(paz_remove=None, paz_simulate=PAZ_WA)
    A = np.mean([np.abs(st.select(component=c)[0].slice(U(tS) - 2, U(tS) + 40).data).max() * 1000 for c in '12'])
    return float(np.log10(A) + 1.110 * np.log10(R / 100) + 0.00189 * (R - 100) + 3.0)
