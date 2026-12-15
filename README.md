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

## Data

### Waveforms (`data/`)

Continuous broadband records from the temporary **YS** network (Banda Arc experiment), distributed by AusPass under DOI [10.7914/SN/YS_2014](https://doi.org/10.7914/SN/YS_2014).

| Item | Value |
|---|---|
| Period | 28 Oct 2015 00:00 to 11 Nov 2015 00:00 UTC (14 days) |
| Stations | 10 (table below) |
| Channels | `BHZ`, `BH1`, `BH2` (broadband, three components) |
| Sampling rate | 50 Hz |
| Format | miniSEED, one file per station per day: `data/YS.<STATION>_<YYYY-MM-DD>.mseed` |
| Metadata | `data/YS.xml` (StationXML with coordinates and instrument responses) |
| Size | 140 files, about 2.3 GB |

| Station | Latitude | Longitude | Elevation (m) |
|---|---|---|---|
| ALRB | -8.2194 | 124.4115 | 69 |
| HADA | -8.3722 | 123.5454 | 29 |
| MALK | -9.5794 | 124.8743 | 50 |
| MTNG | -8.2969 | 125.1025 | 108 |
| NOMU | -9.5565 | 124.5051 | 361 |
| TL02 | -8.9884 | 125.2080 | 271 |
| TL03 | -8.6043 | 125.5572 | 692 |
| TL04 | -8.2213 | 125.6065 | 12 |
| TL05 | -8.9853 | 125.6598 | 502 |
| TL1B | -9.2422 | 124.3567 | 77 |

The Mw 6.5 Alor mainshock (4 Nov 2015 03:44 UTC) lies inside this network. The 4 Nov files contain it; on the horizontal channels of the nearest stations the record is clipped (about 1.6e7 counts), which is why the mainshock needs the targeted S-picking step (`scripts/p4c_mainshock_s.py`).

To download the data again, use the AusPass FDSN service (`https://auspass.edu.au`, network `YS`) or set `DOWNLOAD = True` in the notebook.

### Reference catalogs (`katalog_referensi/`)

Used only for validation (epicentre and depth comparison, hit rate), never as input to detection or location. Search region: 11.5 to 6.0 °S, 121.5 to 128.5 °E, same time window as the waveforms.

| File | Source | Format |
|---|---|---|
| `isc.txt` | International Seismological Centre, on-line bulletin | text |
| `geofon.txt` | GEOFON, GFZ Potsdam | text |
| `usgs.csv` | USGS ComCat (FDSN event service) | CSV |
| `ga.txt` | Geoscience Australia | text |

### Results (`hasil/`, `outputs/`)

| File | Content |
|---|---|
| `outputs/*.xlsx` | Final catalog (relocated events with quality class, magnitude, matching), all located events, picks |
| `outputs/*.zip` | Same tables as CSV |
| `hasil/*.json`, `hasil/*.csv` | Intermediate results of every stage (picks, associated events, NonLinLoc locations, magnitudes, HypoDD) |
| `outputs/Deteksi_Event_Alor_2015.ipynb` | Executed notebook with all figures |

## Citation and data use

Waveforms are open data from AusPass; if you reuse them, cite the network DOI below. The code in this repository is released under the MIT License (see `LICENSE`).

## References

**Data**

- Miller, M. S. (2014). *Transitions in the Banda Arc-Australia continental collision* [Data set]. International Federation of Digital Seismograph Networks. https://doi.org/10.7914/SN/YS_2014
- Miller, M. S., O'Driscoll, L. J., Roosmawati, N., Harris, C. W., Porritt, R. W., Widiyantoro, S., da Costa, L. T., Soares, E., Becker, T. W., & West, A. J. (2016). Banda arc experiment: transitions in the Banda arc-Australian continental collision. *Seismological Research Letters*, 87(6), 1417-1423.
- International Seismological Centre. (2026). *On-line Bulletin*. https://doi.org/10.31905/D808B830
- USGS. (2015). *M 6.5 - Alor, Indonesia, 2015-11-04 03:44:15 UTC: moment tensor (Mww)*. https://earthquake.usgs.gov/earthquakes/eventpage/us200041ty

**Methods and software**

- Zhu, W., & Beroza, G. C. (2019). PhaseNet: a deep-neural-network-based seismic arrival-time picking method. *Geophysical Journal International*, 216(1), 261-273.
- Woollam, J., Muenchmeyer, J., Tilmann, F., Rietbrock, A., Lange, D., Bornstein, T., Diehl, T., Giunchi, C., Haslinger, F., Jozinovic, D., Michelini, A., Saul, J., & Soto, H. (2022). SeisBench: a toolbox for machine learning in seismology. *Seismological Research Letters*, 93(3), 1695-1709.
- Michelini, A., Cianetti, S., Gaviano, S., Giunchi, C., Jozinovic, D., & Lauciani, V. (2021). INSTANCE, the Italian seismic dataset for machine learning. *Earth System Science Data*, 13, 5509-5544.
- Muenchmeyer, J. (2024). PyOcto: a high-throughput seismic phase associator. *Seismica*, 3(1).
- Wadati, K. (1933). On the travel time of earthquake waves. Part II. *Geophysical Magazine*, 7, 101-111.
- Kissling, E., Ellsworth, W. L., Eberhart-Phillips, D., & Kradolfer, U. (1994). Initial reference models in local earthquake tomography. *Journal of Geophysical Research*, 99(B10), 19635-19646.
- Lomax, A., Virieux, J., Volant, P., & Berge-Thierry, C. (2000). Probabilistic earthquake location in 3D and layered models. In C. H. Thurber & N. Rabinowitz (Eds.), *Advances in Seismic Event Location* (pp. 101-134). Kluwer.
- Waldhauser, F., & Ellsworth, W. L. (2000). A double-difference earthquake location algorithm: method and application to the northern Hayward fault, California. *Bulletin of the Seismological Society of America*, 90(6), 1353-1368.
- Waldhauser, F. (2001). hypoDD: a program to compute double-difference hypocenter locations. *U.S. Geological Survey Open-File Report 01-113*.
- Hutton, L. K., & Boore, D. M. (1987). The ML scale in Southern California. *Bulletin of the Seismological Society of America*, 77(6), 2074-2094.
- Krischer, L., Megies, T., Barsch, R., Beyreuther, M., Lecocq, T., Caudron, C., & Wassermann, J. (2015). ObsPy: a bridge for seismology into the scientific Python ecosystem. *Computational Science & Discovery*, 8, 014003.

**Catalog statistics**

- Wiemer, S., & Wyss, M. (2000). Minimum magnitude of completeness in earthquake catalogs: examples from Alaska, the western United States, and Japan. *Bulletin of the Seismological Society of America*, 90(4), 859-869.
- Aki, K. (1965). Maximum likelihood estimate of b in the formula log N = a - bM and its confidence limits. *Bulletin of the Earthquake Research Institute*, 43, 237-239.
- Ogata, Y. (1983). Estimation of the parameters in the modified Omori formula for aftershock frequencies by the maximum likelihood procedure. *Journal of Physics of the Earth*, 31, 115-124.
- Utsu, T., Ogata, Y., & Matsu'ura, R. S. (1995). The centenary of the Omori formula for a decay law of aftershock activity. *Journal of Physics of the Earth*, 43, 1-33.

**The Alor sequence**

- Nugroho, H. A., Hejrani, B., Mousavi, S., & Miller, M. S. (2024). Rupture pattern of the 2015 Alor earthquake sequence, Indonesia. *Seismological Research Letters*, 95(3), 1632-1645. https://doi.org/10.1785/0220230185
