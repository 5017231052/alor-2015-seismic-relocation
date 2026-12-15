# Seismic event detection and relocation with 10 stations: the 2015 Alor earthquake sequence (Mw 6.5)

A reproducible workflow that turns 14 days of continuous broadband waveforms into a relocated earthquake catalog, using machine-learning phase picking, phase association, a minimum 1D velocity model, probabilistic location and double-difference relocation.

**Data:** network YS (Banda Arc experiment, AusPass), stations MTNG, ALRB, TL04, TL03, TL02, TL05, TL1B, MALK, NOMU, HADA; 28 Oct 00:00 to 11 Nov 00:00 UTC 2015. The Mw 6.5 Alor mainshock (4 Nov 2015 03:44 UTC) lies inside the network.

## Workflow

| Step | Script | Method |
|---|---|---|
| 0 | notebook, first cells | Download waveforms and StationXML from the AusPass FDSN service; reference catalogs (ISC, GEOFON, USGS, GA) |
| 1 | `scripts/p1_phasenet.py` | P and S picking with PhaseNet (SeisBench, pretrained `instance` weights), threshold 0.3 |
| 2 | `scripts/p2_associate.py` | Phase association with PyOcto (≥ 6 picks, ≥ 4 P) |
| 3 | `scripts/p3_velmodel.py` | Vp/Vs from Wadati diagrams; minimum 1D model by grid search (VELEST concept) with NonLinLoc |
| 4 | `scripts/p4_locate.py`, `scripts/nll.py` | NonLinLoc location (oct-tree, EDT), 3 iterations of station delays; quality classes from azimuthal gap, σh, σz, RMS |
| 5 | `scripts/p4b_magnitude.py` | Local magnitude (Hutton & Boore, 1987) on simulated Wood-Anderson records |
| 6 | `scripts/p4c_mainshock_s.py` | Targeted S picking for the clipped mainshock (predicted S time, transverse component, AIC), then relocation |
| 7 | `scripts/p5_hypodd.py` | Double-difference relocation with HypoDD (catalog differential times) |
| 8 | `scripts/p6_catalog.py` | Final catalog, matching with global catalogs, Mc, b-value, Omori decay |
| 9 | `scripts/p7_figs.py`, `scripts/p8_export.py` | Figures and catalog export (CSV, Excel) |

`flowchart/` holds the workflow diagram (draw.io) and the script that draws it. `v2_alur_lama/` contains an earlier STA/LTA + grid-search workflow kept for comparison.

## Reproduce

1. Python 3.10 or newer: `pip install obspy seisbench pyocto pyrocko numpy pandas scipy matplotlib cartopy openpyxl`
2. Build NonLinLoc (https://github.com/alomax/NonLinLoc) and HypoDD 2.1b (https://github.com/fwaldhauser/HypoDD) with gfortran. For HypoDD set `MAXEVE` to 6500 in `hypoDD.inc` and `MEV` to 12000 in `ph2dt.inc`.
3. The waveforms are already in `data/` (140 day-long miniSEED files, about 2.3 GB, plus `YS.xml`). Open `outputs/Deteksi_Event_Alor_2015.ipynb`, keep `DOWNLOAD = False` and point `NLL_BIN` and `HYPODD_SRC` to your builds. Set `DOWNLOAD = True` only to fetch the data again from AusPass.
4. Run all cells with `JALANKAN_ULANG = True` to recompute every stage (PhaseNet takes about 40 minutes on 2 CPU cores). With `False`, the notebook reuses the results in `hasil/`.

The scripts can also be run in order from the command line (`python scripts/p1_phasenet.py` ...); the defaults point to `data/`, `hasil/` and `katalog_referensi/` in this repository; override them with the environment variables `DATA`, `OUT`, `WORK`, `NLLBIN`, `DDBIN` and `DDWORK`.

## Results (in `hasil/` and `outputs/`)

- 52,606 PhaseNet picks, 1,417 associated events, 1,411 located, 1,142 of quality A/B, 786 relocated with HypoDD
- Vp/Vs 1.738; best model Vp 5.6 / 6.3 km/s with Moho at 35 km (mean RMS 0.175 s with iasp91, 0.149 s with the minimum model)
- Mainshock at 13.9 km depth, quality A, 9 to 17 km from the GEOFON, USGS, ISC and GA epicentres
- Mc 2.8, b = 0.84, Omori p = 0.77 for events above Mc

The notebook and comments are in Indonesian.

## Data and references

- Miller, M. S. (2014). Transitions in the Banda Arc–Australia continental collision [Data set]. FDSN. https://doi.org/10.7914/SN/YS_2014
- Zhu & Beroza (2019) PhaseNet · Woollam et al. (2022) SeisBench · Münchmeyer (2024) PyOcto · Lomax et al. (2000) NonLinLoc · Waldhauser & Ellsworth (2000) HypoDD · Kissling et al. (1994) minimum 1D model · Nugroho et al. (2024) Rupture pattern of the 2015 Alor earthquake sequence, SRL 95(3)
