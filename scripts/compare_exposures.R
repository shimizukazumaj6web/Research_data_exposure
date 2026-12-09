# Build the comparison tables of E1-E5 (from the temperatures by municipality x day)
#
# Prerequisites (place in the working directory):
#   temp_muni_daily_K1.rds  (E2: nearest station, area centroid)
#   temp_muni_daily_K3.rds  (E3: up to 3 nearest stations, area centroid)
#   temp_muni_daily_E4.rds  (E4: the reference point of E3 changed to the population centroid)
#   temp_muni_daily_E5.rds  (E5: E4 + altitude correction)
#   pref_capital_station.csv  (E1: manned station of the prefectural capital. 47 rows. See the note below)
#   muni_pop_centroid.csv, muni_station_candidates.csv, muni_station_candidates_pop.csv,
#   muni_station_candidates_noSummit.csv, kansho_stations_1971_2016.csv
#   jma: daily mean temperature of all prefectures (prec_no, station, date, temp, mark). Needed only to build E1. Load it beforehand.
#   Without E1: type USE_E1 <- FALSE first and then source() (the setting below is checked with exists so that it is not overwritten)
#
# Output:
#   comparison_E1_E5_steps.csv     differences by step (E2-E1, E3-E2, E4-E3, E5-E4, E5-E1)
#   comparison_E1_E5_exposures.csv characteristics by exposure (number of stations, share of reserves, distance to the nearest station)
#   comparison_E1_E5_by_period.csv differences by step, by decade
#   muni_summary_for_qgis.csv      mean difference E4-E3 and E5-E4 by municipality (to be mapped in QGIS)
#
# Note: the station of E1 is the manned station in the prefectural capital of each prefecture. Kumagaya for Saitama and Hikone for Shiga (there is no manned station in Saitama or Otsu).
#     To change it, edit jma_key in pref_capital_station.csv.
library(data.table); library(readr)

if (!exists("USE_E1")) USE_E1 <- TRUE    # If FALSE, E1 (manned station of the prefectural capital) is not used and only E2-E5 are compared (pref_capital_station.csv and jma are not needed)
DATES <- seq(as.Date("1976-01-01"), as.Date("2015-12-31"), by = "day")
FILES <- c(E2 = "temp_muni_daily_K1.rds", E3 = "temp_muni_daily_K3.rds",
           E4 = "temp_muni_daily_E4.rds", E5 = "temp_muni_daily_E5.rds")
CAND  <- c(E2 = "muni_station_candidates.csv", E3 = "muni_station_candidates.csv",
           E4 = "muni_station_candidates_pop.csv", E5 = "muni_station_candidates_pop.csv")

pop <- fread("muni_pop_centroid.csv", select = c("code", "pop_2015"), colClasses = list(character = "code"))
pop[is.na(pop_2015), pop_2015 := 0]
codes <- pop$code

if (USE_E1) {
  # ---------- E1: the temperature of the manned station of the prefectural capital is applied to all municipalities of the prefecture ----------
  # Manned stations of the prefectural capitals (the table is embedded here so that the script also runs without the file). To change a station, edit jma_key.
  # NOTE: the Japanese prefecture and station names below are identifiers of the JMA data (the jma_key "prec_no|station" is matched against the JMA table), so they are kept in Japanese on purpose.
  cap <- if (file.exists("pref_capital_station.csv")) {
    fread("pref_capital_station.csv", encoding = "UTF-8", colClasses = list(character = c("pref", "station_no", "jma_key")))
  } else {
    cap <- as.data.table(matrix(c(
      "01", "北海道", "札幌", "412", "14|札幌",
      "02", "青森県", "青森", "575", "31|青森",
      "03", "岩手県", "盛岡", "584", "33|盛岡",
      "04", "宮城県", "仙台", "590", "34|仙台",
      "05", "秋田県", "秋田", "582", "32|秋田",
      "06", "山形県", "山形", "588", "35|山形",
      "07", "福島県", "福島", "595", "36|福島",
      "08", "茨城県", "水戸", "629", "40|水戸",
      "09", "栃木県", "宇都宮", "615", "41|宇都宮",
      "10", "群馬県", "前橋", "624", "42|前橋",
      "11", "埼玉県", "熊谷", "626", "43|熊谷",
      "12", "千葉県", "千葉", "682", "45|千葉",
      "13", "東京都", "東京", "662", "44|東京",
      "14", "神奈川県", "横浜", "670", "46|横浜",
      "15", "新潟県", "新潟", "604", "54|新潟",
      "16", "富山県", "富山", "607", "55|富山",
      "17", "石川県", "金沢", "605", "56|金沢",
      "18", "福井県", "福井", "616", "57|福井",
      "19", "山梨県", "甲府", "638", "49|甲府",
      "20", "長野県", "長野", "610", "48|長野",
      "21", "岐阜県", "岐阜", "632", "52|岐阜",
      "22", "静岡県", "静岡", "656", "50|静岡",
      "23", "愛知県", "名古屋", "636", "51|名古屋",
      "24", "三重県", "津", "651", "53|津",
      "25", "滋賀県", "彦根", "761", "60|彦根",
      "26", "京都府", "京都", "759", "61|京都",
      "27", "大阪府", "大阪", "772", "62|大阪",
      "28", "兵庫県", "神戸", "770", "63|神戸",
      "29", "奈良県", "奈良", "780", "64|奈良",
      "30", "和歌山県", "和歌山", "777", "65|和歌山",
      "31", "鳥取県", "鳥取", "746", "69|鳥取",
      "32", "島根県", "松江", "741", "68|松江",
      "33", "岡山県", "岡山", "768", "66|岡山",
      "34", "広島県", "広島", "765", "67|広島",
      "35", "山口県", "山口", "784", "81|山口",
      "36", "徳島県", "徳島", "895", "71|徳島",
      "37", "香川県", "高松", "891", "72|高松",
      "38", "愛媛県", "松山", "887", "73|松山",
      "39", "高知県", "高知", "893", "74|高知",
      "40", "福岡県", "福岡", "807", "82|福岡",
      "41", "佐賀県", "佐賀", "813", "85|佐賀",
      "42", "長崎県", "長崎", "817", "84|長崎",
      "43", "熊本県", "熊本", "819", "86|熊本",
      "44", "大分県", "大分", "815", "83|大分",
      "45", "宮崎県", "宮崎", "830", "87|宮崎",
      "46", "鹿児島県", "鹿児島", "827", "88|鹿児島",
      "47", "沖縄県", "那覇", "936", "91|那覇"
    ), ncol = 5, byrow = TRUE, dimnames = list(NULL, c("pref", "pref_name", "capital_station", "station_no", "jma_key"))))
  }
  stopifnot(nrow(cap) == 47, !anyDuplicated(cap$pref))

  if (!inherits(jma$date, "Date")) {
    jma$date <- if (all(grepl("^[0-9]{8}$", head(na.omit(as.character(jma$date)), 100)))) as.Date(as.character(jma$date), "%Y%m%d") else as.Date(jma$date)
  }
  j1 <- as.data.table(jma)[, jma_key := paste(prec_no, station, sep = "|")]
  j1 <- j1[jma_key %in% cap$jma_key & date >= min(DATES) & date <= max(DATES)]
  j1[, temp := as.numeric(temp)]
  j1[mark %in% "]", temp := NA_real_]           # "]" is treated as missing (as for the other exposures)
  stopifnot(!anyDuplicated(j1[, .(jma_key, date)]))

  cap_ts <- merge(CJ(pref = cap$pref, date = DATES), cap[, .(pref, jma_key)], by = "pref")
  cap_ts <- merge(cap_ts, j1[, .(jma_key, date, temp)], by = c("jma_key", "date"), all.x = TRUE)
  na_pref <- cap_ts[, .(na_days = sum(is.na(temp))), by = pref][na_days > 0]
  if (nrow(na_pref)) { message("Prefectures with missing values for E1:"); print(merge(na_pref, cap[, .(pref, pref_name, capital_station)], by = "pref")) }
}

load_exp <- function(e) {
  if (e == "E1") {
    x <- CJ(code = codes, date = DATES)
    x[, pref := substr(code, 1, 2)]
    x <- merge(x, cap_ts[, .(pref, date, temp)], by = c("pref", "date"), all.x = TRUE)
    x[, `:=`(n_used = 1L, fallback = FALSE)]
    x <- x[, .(code, date, temp, n_used, fallback)]
    saveRDS(x, "temp_muni_daily_E1.rds")        # Used by the aggregation (make_area_daily.R)
    x
  } else {
    readRDS(FILES[[e]])[, .(code, date, temp, n_used, fallback)]
  }
}

# ---------- Distance to the nearest station (by municipality) ----------
hav <- function(lon1, lat1, lon2, lat2) {
  r <- pi / 180
  a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * 6371.0088 * asin(sqrt(pmin(a, 1)))
}
nearest_km <- function(e) {
  if (e == "E1") {
    area <- fread("muni_station_candidates_noSummit.csv", select = c("code", "muni_lon", "muni_lat"),
                  colClasses = list(character = "code"))[, .SD[1], by = code]
    ks <- read_csv("kansho_stations_1971_2016.csv", col_types = cols(.default = "c"), show_col_types = FALSE)
    cap1 <- copy(cap)[, st1 := sub(";.*", "", station_no)]
    ks <- as.data.table(ks)[order(station_no, start)][, .SD[.N], by = station_no]     # For a station that was moved, only the latest row is used
    cap1 <- merge(cap1, ks[, .(st1 = station_no, st_lon = as.numeric(lon), st_lat = as.numeric(lat))],
                  by = "st1", all.x = TRUE)
    stopifnot(nrow(cap1) == 47, !anyDuplicated(cap1$pref))
    area[, pref := substr(code, 1, 2)]
    area <- merge(area, cap1[, .(pref, st_lon, st_lat)], by = "pref", all.x = TRUE)
    area[, .(code, km = hav(muni_lon, muni_lat, st_lon, st_lat))]
  } else {
    fread(CAND[[e]], select = c("code", "dist_km"), colClasses = list(character = "code"))[, .(km = min(dist_km)), by = code]
  }
}

# ---------- Differences by step ----------
season_of <- function(d) fifelse(month(d) %in% c(12, 1, 2), "winter", fifelse(month(d) %in% 6:8, "summer", "other"))

diff_table <- function(a, b, label) {
  d <- merge(a[, .(code, date, t0 = temp)], b[, .(code, date, t1 = temp)], by = c("code", "date"))
  d[, diff := t1 - t0]
  d <- merge(d, pop, by = "code", all.x = TRUE)
  d[, `:=`(ad = abs(diff), season = season_of(date), yr = year(date))]
  tot <- d[!is.na(diff), .(step = label, n = .N, mean = mean(diff), sd = sd(diff),
            mean_abs = mean(ad), mean_abs_popw = weighted.mean(ad, pop_2015),
            p99_abs = quantile(ad, 0.99), max_abs = max(ad),
            share_gt1 = mean(ad > 1), share_gt3 = mean(ad > 3),
            mean_winter = mean(diff[season == "winter"]), mean_summer = mean(diff[season == "summer"]))]
  per <- d[!is.na(diff), .(step = label, mean = mean(diff), sd = sd(diff), mean_abs = mean(ad), share_gt3 = mean(ad > 3)),
           by = .(period = paste0(floor(yr / 10) * 10, "s"))]
  bym <- d[!is.na(diff), .(mean = mean(diff), mean_abs = mean(ad), days_gt3 = sum(ad > 3)), by = code]
  list(tot = tot, per = per, bym = bym)
}

exp_table <- function(x, e) {
  nk <- nearest_km(e)
  x[, .(exposure = e, mean_temp = mean(temp, na.rm = TRUE), na_days = sum(is.na(temp)),
        mean_n_stations = mean(n_used), fallback_pct = 100 * mean(fallback))][
    , `:=`(nearest_km_median = median(nk$km, na.rm = TRUE), nearest_km_mean = mean(nk$km, na.rm = TRUE))]
}

E <- if (USE_E1) c("E1", "E2", "E3", "E4", "E5") else c("E2", "E3", "E4", "E5")
steps <- list(); exps <- list(); pers <- list(); bym_list <- list()
first <- load_exp(E[1])
prev <- first
exps[[E[1]]] <- exp_table(first, E[1])
for (i in seq_along(E)[-1]) {
  cur <- load_exp(E[i])
  exps[[E[i]]] <- exp_table(cur, E[i])
  lab <- paste0(E[i], "-", E[i - 1])
  r <- diff_table(prev, cur, lab)
  steps[[lab]] <- r$tot; pers[[lab]] <- r$per; bym_list[[lab]] <- r$bym
  if (E[i] == "E5") {                       # Overall difference (E5 minus the first step)
    lab2 <- paste0("E5-", E[1])
    r2 <- diff_table(first, cur, lab2)
    steps[[lab2]] <- r2$tot; pers[[lab2]] <- r2$per
  }
  prev <- cur; gc()
}
steps_tab <- rbindlist(steps); exps_tab <- rbindlist(exps); per_tab <- rbindlist(pers)

num <- function(x) { x <- as.data.frame(x); x[] <- lapply(x, function(v) if (is.numeric(v)) round(v, 3) else v); x }
write_csv(num(steps_tab), "comparison_E1_E5_steps.csv")
write_csv(num(exps_tab),  "comparison_E1_E5_exposures.csv")
write_csv(num(per_tab),   "comparison_E1_E5_by_period.csv")

# ---------- For QGIS: mean difference by municipality ----------
m43 <- bym_list[["E4-E3"]][, .(code, mean_E4_E3 = mean, mean_abs_E4_E3 = mean_abs, days_gt3_E4_E3 = days_gt3)]
m54 <- bym_list[["E5-E4"]][, .(code, mean_E5_E4 = mean, mean_abs_E5_E4 = mean_abs, days_gt3_E5_E4 = days_gt3)]
m32 <- bym_list[["E3-E2"]][, .(code, mean_E3_E2 = mean, mean_abs_E3_E2 = mean_abs)]
parts <- list(m32, m43, m54)
if (USE_E1) parts <- c(list(bym_list[["E2-E1"]][, .(code, mean_E2_E1 = mean, mean_abs_E2_E1 = mean_abs)]), parts)
mm <- Reduce(function(a, b) merge(a, b, by = "code", all = TRUE), parts)
write_csv(num(mm), "muni_summary_for_qgis.csv")

cat("\n## Characteristics by exposure\n"); print(num(exps_tab))
cat("\n## Differences by step (daily difference in temperature when the exposure is changed by one step)\n"); print(num(steps_tab))
cat("\n## By decade\n"); print(num(per_tab))
