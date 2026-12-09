#!/usr/bin/env python3
"""Generate SYNTHETIC individual death records with the column layout that
scripts/check_cancer.R and scripts/check_deaths.R expect.

The records are random.  They are NOT real data and carry no information about
any real person, municipality or year: the only purpose is to let the scripts
(and the exclusion rule for cancer) run end to end without the restricted
death records.  Fixed seed -> the output file is reproducible.

    python3 make_mock_death_records.py            # writes mock_death_records.csv

Columns (as read by the scripts)
    date             date of death, YYYY-MM-DD (the leap day is included)
    code_city        5-digit municipality code of the place of death (old codes of old_code_to_area2015.csv)
    dat_year         year of death
    dt_age           age in years
    cause_cat        Circulatory / Respiratory / Other (no label for cancer, as in the real file)
    dt_cs1           raw ICD code
    code_3digit_num  3-digit numeric ICD code (ICD-8/9); NA from 1995 (ICD-10 codes are alphanumeric)
    clean_code       cleaned ICD code

Structure of cancer in the mock file (the same pattern that check_deaths.R is written for;
    the non-cancer deaths follow one process in all years, so the total after the exclusion is smooth)
    1972-1978  solid cancers removed; leukaemia / lymphoid (ICD-8 200-208) remain
    1979-1994  cancer included (ICD-9 140-208)
    1995-2015  ICD-10; C codes removed; code_3digit_num is NA
"""
import csv, datetime as dt, math, random

SEED = 20260101
YEARS = range(1972, 2016)
# old municipality code -> mean number of deaths per day (small numbers, to keep the file small)
MUNI = {
    "01100": 0.10,   # Sapporo (city-level code: deaths that cannot be assigned to a ward)
    "01101": 0.45,   # Sapporo, Chuo ward
    "01202": 0.40,   # Hakodate
    "04100": 0.05,   # Sendai (city-level code)
    "04101": 0.35,   # Sendai, Aoba ward
    "13101": 0.25,   # Chiyoda ward
    "13103": 0.30,   # Minato ward
    "13201": 0.60,   # Hachioji
    "14101": 0.35,   # Yokohama, Tsurumi ward
    "14131": 0.35,   # Kawasaki ward
    "14133": 0.30,   # Kawasaki ward
    "14130": 0.02,   # Kawasaki (city-level code; a few records, to exercise that branch)
    "27102": 0.30,   # Osaka, Miyakojima ward
    "47201": 0.40,   # Naha
    "99999": 0.004,  # a code that is not in the correspondence table (exercises the unmatched-code report)
}

def poisson(rng, lam):
    L = math.exp(-lam); k = 0; p = 1.0
    while True:
        p *= rng.random()
        if p <= L: return k
        k += 1

def pick(rng, items):
    r = rng.random() * sum(w for _, w in items); c = 0
    for v, w in items:
        c += w
        if r <= c: return v
    return items[-1][0]

def icd(rng, year, kind="noncancer"):
    """return (cause_cat, dt_cs1, code_3digit_num, clean_code).
    kind = "noncancer" | "cancer" (ICD-9 140-208, 1979-94 only) | "leuk" (ICD-8 200-208, 1972-78 only)"""
    if year <= 1994:                       # ICD-8 (1972-78) / ICD-9 (1979-94): numeric codes
        if kind == "cancer":
            c3 = rng.choice(list(range(150, 200)) + list(range(200, 209)))
        elif kind == "leuk":
            c3 = rng.randint(200, 208)
        else:
            grp = pick(rng, [("circ", .40), ("resp", .12), ("other", .48)])
            c3 = rng.randint(390, 459) if grp == "circ" else rng.randint(460, 519) if grp == "resp" \
                 else rng.choice(list(range(1, 139)) + list(range(520, 799)))
        cause = "Circulatory" if 390 <= c3 <= 459 else "Respiratory" if 460 <= c3 <= 519 else "Other"
        raw = f"{c3:03d}{rng.randint(0, 9)}"
        return cause, raw, c3, raw
    grp = pick(rng, [("I", .33), ("J", .16), ("other", .51)])          # ICD-10, without C codes
    letter = "I" if grp == "I" else "J" if grp == "J" else rng.choice("ABEFGKLMNRSV")
    raw = f"{letter}{rng.randint(0, 99):02d}{rng.randint(0, 9)}"
    cause = "Circulatory" if letter == "I" else "Respiratory" if letter == "J" else "Other"
    return cause, raw, "", raw

def age(rng, year):
    if rng.random() < 0.70 + 0.004 * (year - 1972):                   # share of ages 65+ rises over time
        return int(min(105, max(65, rng.gauss(79 + 0.1 * (year - 1972), 8))))
    return int(min(64, max(0, rng.gauss(52, 14) if rng.random() < 0.85 else rng.uniform(0, 20))))

def main(path="mock_death_records.csv"):
    rng = random.Random(SEED)
    n = 0
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["date", "code_city", "dat_year", "dt_age", "cause_cat", "dt_cs1", "code_3digit_num", "clean_code"])
        for y in YEARS:
            d = dt.date(y, 1, 1)
            trend = 1.0 + 0.012 * (y - 1972)
            while d.year == y:
                season = 1.0 + 0.22 * math.cos(2 * math.pi * (d.timetuple().tm_yday - 25) / 365.25)   # winter peak
                for code, base in MUNI.items():
                    lam = base * trend * season
                    # non-cancer deaths: the same process in every year, so the total after the exclusion of cancer is smooth
                    draws = [("noncancer", poisson(rng, lam))]
                    if 1979 <= y <= 1994: draws.append(("cancer", poisson(rng, lam * 0.32)))   # cancer included in these years
                    if y <= 1978: draws.append(("leuk", poisson(rng, lam * 0.012)))            # only leukaemia / lymphoid remain
                    for kind, k in draws:
                        for _ in range(k):
                            cause, raw, c3, clean = icd(rng, y, kind)
                            w.writerow([d.isoformat(), code, y, age(rng, y), cause, raw, c3, clean]); n += 1
                d += dt.timedelta(days=1)
    print(n, "records written to", path)

if __name__ == "__main__":
    main()
