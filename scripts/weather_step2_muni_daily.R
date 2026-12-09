# Daily mean temperature by municipality x day (up to 3 stations, weighted by the inverse of the distance)
# Input: candidate table (stations within the distance limit + reserve stations beyond the limit), jma_station_map.csv (station number <-> temperature series)
#       jma: daily mean temperature of all prefectures (jma_pref/*.csv combined. Columns prec_no, station, date, temp, mark)
# Usage: load jma first. Put the names of the exposures to build in EXPOSURES and source the script.
#   E2 = nearest station (area centroid of the municipality)                -> temp_muni_daily_K1.rds   (not needed if already made)
#   E3 = inverse-distance weights of up to 3 nearest stations (area centroid) -> temp_muni_daily_K3.rds   (not needed if already made)
#   E4 = the same method as E3 with the reference point at the population centroid  -> temp_muni_daily_E4.rds
#   E5 = E4 plus the correction for the altitude difference (lapse rate 0.0065 deg C/m) -> temp_muni_daily_E5.rds
library(data.table); library(readr); library(dplyr); library(tidyr); library(tibble)

if (!exists("EXPOSURES")) EXPOSURES <- c("E4", "E5")
MIN_KM <- 0.5       # Lower limit of the distance (prevents infinite weights at 0 km)
LAPSE  <- 0.0065    # Lapse rate (deg C/m)

CFG <- list(
  E2 = list(file = "muni_station_candidates.csv",     K = 1L, adj = FALSE, out = "temp_muni_daily_K1.rds"),
  E3 = list(file = "muni_station_candidates.csv",     K = 3L, adj = FALSE, out = "temp_muni_daily_K3.rds"),
  E4 = list(file = "muni_station_candidates_pop.csv", K = 3L, adj = FALSE, out = "temp_muni_daily_E4.rds"),
  E5 = list(file = "muni_station_candidates_pop.csv", K = 3L, adj = TRUE,  out = "temp_muni_daily_E5.rds")
)

load_cand <- function(path) {
  cand <- fread(path, encoding = "UTF-8", colClasses = list(character = c("code", "station_id")))
  cand[, start := as.Date(as.character(start), "%Y%m%d")]
  cand[, end   := as.Date(ifelse(is.na(end), "20991231", as.character(end)), "%Y%m%d")]
  cand
}

dates <- seq(as.Date("1976-01-01"), as.Date("2015-12-31"), by = "day")  # The analysis starts in 1976 (the first 21 days are missing because of the cross-basis of the lags)

# Correspondence table of the stations (temperature series jma_key = region number|station name)
smap <- read_csv("jma_station_map.csv", col_types = cols(.default = "c")) |>
  select(kind, station_id, jma_key) |> as.data.table()

prep_cand <- function(path) {
  cand <- load_cand(path)
  cand <- merge(cand, smap, by = c("kind", "station_id"), all.x = TRUE, sort = FALSE)
  cand <- cand[order(code, -as.integer(within_cutoff), dist_km)]
  cand[!is.na(jma_key)]                 # Stations that could not be matched to a temperature series are not used
}
cand_all <- rbindlist(lapply(unique(vapply(CFG[EXPOSURES], `[[`, "", "file")), function(f) prep_cand(f)[, src := f]), fill = TRUE)

# --- Prepare Tm: from jma (the temperatures of all prefectures combined), build a date x series matrix ---
# jma must have the columns (prec_no, station, date, temp, mark).
# JMA marks: ")" quasi-normal value (some missing data. Used), "]" insufficient data (much missing data. Not reliable, so not used),
#               "///" missing (no value), "x" missing.
# Values with "]" are set to missing (e.g. Ebina 1982-10-20 6.7 deg C, Ohira 2011-03-14 -1.4 deg C, Zao 2011-03-13 15.5 deg C)
print(table(jma$mark, useNA = "ifany"))
# Make it work also if date is read as a string (both "1976-01-01" and "19760101" are handled)
if (!inherits(jma$date, "Date")) {
  jma$date <- if (all(grepl("^[0-9]{8}$", head(na.omit(as.character(jma$date)), 100)))) as.Date(as.character(jma$date), "%Y%m%d") else as.Date(jma$date)
}
jma <- jma |> mutate(temp = as.numeric(temp), temp = ifelse(mark %in% "]", NA_real_, temp))
jma_w <- jma |>
  mutate(jma_key = paste(prec_no, station, sep = "|")) |>
  filter(jma_key %in% unique(cand_all$jma_key), date >= as.Date("1976-01-01"), date <= as.Date("2015-12-31")) |>
  select(jma_key, date, temp)
stopifnot(!anyDuplicated(jma_w[c("jma_key", "date")]))
Tm <- tibble(date = dates) |>
  left_join(tidyr::pivot_wider(jma_w, names_from = jma_key, values_from = temp), by = "date") |>
  select(-date) |> as.matrix()
stopifnot(nrow(Tm) == length(dates))
miss <- setdiff(unique(cand_all$jma_key), colnames(Tm))
if (length(miss)) message("Stations without temperature: ", length(miss), " (removed from the candidates)")

# For one municipality, look at the records from the nearest and average the K nearest stations with an observation on that day
accumulate <- function(cd, K, base_cnt = NULL) {
  n   <- length(dates)
  num <- numeric(n); den <- numeric(n); cnt <- integer(n)
  for (r in seq_len(nrow(cd))) {
    id <- cd$jma_key[r]
    if (!id %in% colnames(Tm)) next
    v  <- Tm[, id]
    if (ADJ && !is.na(cd$muni_elev_m[r]) && !is.na(cd$altitude_m[r]))
      v <- v - LAPSE * (cd$muni_elev_m[r] - cd$altitude_m[r])   # Adjust to the altitude of the municipality (the higher, the lower the temperature)
    ok <- !is.na(v) & dates >= cd$start[r] & dates <= cd$end[r] & cnt < K
    if (!is.null(base_cnt)) ok <- ok & base_cnt == 0L      # Reserves only on days when there is no station within the limit
    w  <- 1 / pmax(cd$dist_km[r], MIN_KM)
    num[ok] <- num[ok] + w * v[ok]; den[ok] <- den[ok] + w; cnt[ok] <- cnt[ok] + 1L
  }
  list(num = num, den = den, cnt = cnt)
}

one_muni <- function(cd, K) {
  a  <- accumulate(cd[within_cutoff == TRUE], K)
  fb <- accumulate(cd[within_cutoff == FALSE], 1L, base_cnt = a$cnt)   # Only one reserve station
  num <- a$num + fb$num; den <- a$den + fb$den
  data.table(date = dates,
             temp = ifelse(den > 0, num / den, NA_real_),
             n_used = a$cnt + fb$cnt,
             fallback = fb$cnt > 0L)
}

run <- function(cand, K) {
  codes <- unique(cand$code)
  out <- vector("list", length(codes))
  for (i in seq_along(codes)) {
    cd <- cand[code == codes[i]]
    out[[i]] <- one_muni(cd, K)[, code := codes[i]]
    if (i %% 200 == 0) message(i, " / ", length(codes))
  }
  rbindlist(out)
}

res <- list()
for (e in EXPOSURES) {
  cf <- CFG[[e]]; ADJ <- cf$adj
  message("== ", e, " (", cf$file, ", K=", cf$K, ", altitude correction=", ADJ, ")")
  res[[e]] <- run(cand_all[src == cf$file], cf$K)
  saveRDS(res[[e]], cf$out)
}

# --- Checks ---
for (e in names(res)) {
  x <- copy(res[[e]]); x[, yr := year(date)]
  cat("\n##", e, "\n")
  print(x[, .(na_days = mean(is.na(temp)), mean_n = mean(n_used), fallback = mean(fallback)), by = yr][yr %in% c(1976, 1980, 1990, 2015)])
  print(x[is.na(temp), .N, by = code][order(-N)][1:10])
}
if (all(c("E4", "E5") %in% names(res))) {      # Effect of the altitude correction (E5 - E4)
  d <- merge(res$E4[, .(code, date, t4 = temp)], res$E5[, .(code, date, t5 = temp)], by = c("code", "date"))
  d[, diff := t5 - t4]
  print(summary(d$diff)); print(d[, .(sd = sd(diff, na.rm = TRUE), mean = mean(diff, na.rm = TRUE)), by = .(yr = year(date))][yr %in% c(1976, 1990, 2015)])
}
