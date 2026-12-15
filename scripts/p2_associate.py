"""Asosiasi fase PyOcto: mengelompokkan pick PhaseNet dari 10 stasiun menjadi event."""
import os, json, numpy as np, pandas as pd, pyocto
from obspy import read_inventory, UTCDateTime as U
DATA = os.environ.get('DATA', '/home/claude/ws2/data'); OUT = os.environ.get('OUT', '/home/claude/ws3/out')
STAS = ['MTNG', 'ALRB', 'TL04', 'TL03', 'TL02', 'TL05', 'TL1B', 'MALK', 'NOMU', 'HADA']
inv = read_inventory(f'{DATA}/YS.xml')
sta = pd.DataFrame([dict(id=s.code, latitude=s.latitude, longitude=s.longitude, elevation=s.elevation) for s in inv[0] if s.code in STAS]).drop_duplicates('id')
picks = pd.read_csv(f'{OUT}/picks_phasenet.csv')
picks['time'] = picks['time'].apply(lambda t: U(t).timestamp)
# model awal: kerak iasp91 (dipakai hanya untuk asosiasi; lokasi final memakai model 1D minimum)
layers = pd.DataFrame({'depth': [0, 20, 35, 120], 'vp': [5.8, 6.5, 8.04, 8.05], 'vs': [3.36, 3.75, 4.47, 4.50]})
vpath = f'{OUT}/pyocto_iasp91.bin'
if not os.path.exists(vpath): pyocto.VelocityModel1D.create_model(layers, 1.0, 600, 300, vpath)
vel = pyocto.VelocityModel1D(vpath, tolerance=2.0, association_cutoff_distance=400)
asc = pyocto.OctoAssociator.from_area(lat=(-11.5, -6.0), lon=(121.5, 128.5), zlim=(0, 250), time_before=120, velocity_model=vel,
                                      n_picks=6, n_p_picks=4, n_s_picks=0, n_p_and_s_picks=0, n_threads=2)
asc.transform_stations(sta)
events, assign = asc.associate(picks, sta)
asc.transform_events(events)
events['time_utc'] = events['time'].apply(lambda t: str(U(t)))
picks['pick_idx'] = np.arange(len(picks))
a = assign.merge(picks[['pick_idx', 'station', 'phase', 'prob']], left_on='pick_idx', right_on='pick_idx', how='left', suffixes=('', '_p'))
events.to_csv(f'{OUT}/pyocto_events.csv', index=False); a.to_csv(f'{OUT}/pyocto_assign.csv', index=False)
print('pick', len(picks), 'terasosiasi', len(assign), 'event', len(events))
