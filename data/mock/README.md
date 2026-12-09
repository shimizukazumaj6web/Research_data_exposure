# Synthetic death records (mock data)

The individual death records of the paper cannot be shared. `mock_death_records.csv` is a **synthetic** file with the same column layout, so that the scripts that read the death records can be run and tested without them.

| | |
|---|---|
| File | `mock_death_records.csv` (≈ 95,000 rows, 4.5 MB) |
| Generator | `make_mock_death_records.py` (Python 3, standard library only; fixed seed 20260101 → the file is reproducible) |
| Content | random records for 15 municipality codes, 1972–2015. They are **not real data** and have no relation to any real person, place or year, nor to the temperature series. Do not use them for any scientific result. |

## Columns

| Column | Content |
|---|---|
| `date` | date of death, `YYYY-MM-DD` (leap days included) |
| `code_city` | 5-digit municipality code (old codes of `data/inputs/old_code_to_area2015.csv`; one code, `99999`, is deliberately not in the table; `14130` is a city-level code of Kawasaki) |
| `dat_year` | year of death |
| `dt_age` | age in years (about 80 % are 65 or older) |
| `cause_cat` | `Circulatory` / `Respiratory` / `Other` (there is no label for cancer, as in the real file) |
| `dt_cs1` | raw ICD code |
| `code_3digit_num` | 3-digit numeric ICD code (ICD-8/9); empty from 1995 (ICD-10 codes are alphanumeric) |
| `clean_code` | cleaned ICD code |

The cancer records follow the pattern for which `check_deaths.R` is written: 1972–78 solid cancers removed, leukaemia/lymphoid (ICD-8 200–208) remain; 1979–94 cancer included (ICD-9 140–208); 1995– ICD-10 without C codes. The non-cancer deaths follow one process in all years, so that the total after the exclusion connects smoothly at 1978/79 and 1994/95, as it should in the real data.

## How to use

`setup_workdir.R` copies the file to `work/death_data_mock.csv`. In `check_cancer.R` and `check_deaths.R` set

```r
DEATH_FILE <- "death_data_mock.csv"
```

and run them. They then run to the end and write `deaths_by_oldcode_day_age.csv` (municipality × day × age group), the input of `make_area_daily.R`.

What the mock data cannot do: `make_area_daily.R` and everything after it also need the daily temperature series of all 1,897 municipalities (`temp_muni_daily_*.rds`; see *Data availability* of the paper), and a stable estimate of the DLNM needs the full set of 344 areas and 40 years of real deaths. The mock file covers 15 municipality codes only, so the analysis scripts of steps D and E are not meant to be run on it.
