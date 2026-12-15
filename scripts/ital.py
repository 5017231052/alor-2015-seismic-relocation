"""Cetak miring istilah bahasa Inggris (EYD V) dengan penanda *...*; bagian yang sudah bertanda tidak diubah."""
import re
TERMS = ['deep-learning picker', 'phase associator', 'grid search', 'origin time', 'azimuthal gap', 'station delay', 'record section', 'takeoff angle',
         'cross-correlation', 'transfer learning', 'probability density function', 'equal differential time', 'maximum likelihood', 'magnitude of completeness',
         'mainshock', 'aftershock', 'foreshock', 'waveform', 'picking', 'pick', 'event', 'noise', 'grid', 'misfit', 'broadband', 'clipping', 'microseism',
         'spectrogram', 'demean', 'resample', 'subset', 'dataset', 'cluster', 'notebook', 'background', 'pretrained', 'octree', 'oct-tree', 'gap', 'coda', 'library', 'centroid']
RX = re.compile(r'(?<![\w*/.-])(' + '|'.join(re.escape(t) for t in sorted(TERMS, key=len, reverse=True)) + r')(?![\w*])', re.I)
def ital(text):
    parts = text.split('*')
    for k in range(0, len(parts), 2):
        parts[k] = RX.sub(lambda m: '*' + m.group(1) + '*', parts[k])
    return '*'.join(parts)
