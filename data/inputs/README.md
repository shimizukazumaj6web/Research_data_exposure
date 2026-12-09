# Input tables

Derived, non-individual tables used by the scripts (copied to the working directory by `setup_workdir.R`).

| File | Content | Made by / source |
|---|---|---|
| `kansho_stations_1971_2016.csv` | JMA manned stations: number, name, latitude, longitude, start, end | JMA station information |
| `amedas_stations_1971_2016.csv` | AMeDAS stations: number, name, latitude, longitude, altitude (m), start, end | JMA station information |
| `kansho_altitude.csv` | altitude of the manned stations | JMA / co-located AMeDAS |
| `jma_station_map.csv` | station number ↔ series in the downloaded JMA table | made while matching the downloaded tables |
| `pref_capital_station.csv` | E1: the station of each prefectural capital (47 rows; Kumagaya for Saitama, Hikone for Shiga) | by the authors |
| `muni_pop_centroid.csv` | population centroid and population-weighted altitude of each municipality | `make_pop_centroid.R` |
| `muni_station_candidates.csv` | candidate stations of each municipality, reference point = area centroid | earlier Python version of `build_candidates.R` |
| `muni_station_candidates_noSummit.csv` | the same without the seven mountain-top stations (E2, E3) | derived from the above |
| `muni_station_candidates_pop.csv` | candidate stations, reference point = population centroid (E4, E5) | `build_candidates.R` |
| `muni_to_area_2015.csv` | municipality (2015) → secondary medical area (344) | MLIT A38 |
| `old_code_to_area2015.csv` | municipality code in the death records → secondary medical area (2015) | by the authors |

Not included: the daily temperature series (`temp_muni_daily_*.rds`, `area_temp_daily.rds`; see the paper's Data availability), individual death records, and the municipal polygon file needed for the maps.
