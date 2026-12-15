Data waveform kontinu jaringan YS (AusPass), 28 Oktober 00:00 – 11 November 00:00 UTC 2015
Stasiun (10): MTNG, ALRB, TL04, TL03, TL02, TL05, TL1B, MALK, NOMU, HADA
Kanal: BHZ, BH1, BH2 (50 Hz). Satu file miniSEED per stasiun per hari: YS.<STASIUN>_<YYYY-MM-DD>.mseed
YS.xml = StationXML (koordinat + instrument response).
katalog_referensi/ = katalog ISC, GEOFON, USGS, Geoscience Australia (wilayah 11,5–6° LS, 121,5–128,5° BT).
Sumber: https://auspass.edu.au (FDSN dataselect/station/event). DOI jaringan: 10.7914/SN/YS_2014

Cara pakai: ekstrak semua ZIP ke satu folder sehingga terbentuk
  folder/data/*.mseed + data/YS.xml
  folder/katalog_referensi/
lalu letakkan Deteksi_Event_Alor_2015.ipynb di folder yang sama.
