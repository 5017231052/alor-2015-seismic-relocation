import numpy as np
from obspy.taup import TauPyModel
M=TauPyModel('iasp91')
D=np.arange(0,7.01,0.05); Z=np.arange(0,301,5.0)
TP=np.full((len(Z),len(D)),np.nan); TS=np.full_like(TP,np.nan)
for i,z in enumerate(Z):
    for j,d in enumerate(D):
        a=M.get_travel_times(source_depth_in_km=z,distance_in_degree=max(d,0.001),phase_list=['p','P','Pn','s','S','Sn'])
        p=[x.time for x in a if x.name.lower().startswith('p')]; s=[x.time for x in a if x.name.lower().startswith('s')]
        if p: TP[i,j]=min(p)
        if s: TS[i,j]=min(s)
    print(z,flush=True)
np.savez('out/tt_iasp91.npz',D=D,Z=Z,TP=TP,TS=TS); print(np.isnan(TP).sum(),np.isnan(TS).sum())
