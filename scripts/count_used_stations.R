# count_used_stations.R
# Count the stations that were actually used to build the temperature series (E2, E3, E4/E5).
# "Used" = the value of the station entered the mean on some municipality-day between 1976-01-01 and 2015-12-31.
#   E2 = area centroid, nearest station            (muni_station_candidates_noSummit.csv, K = 1)
#   E3 = area centroid, up to 3 stations           (muni_station_candidates_noSummit.csv, K = 3)
#   E4/E5 = population centroid, up to 3 stations  (muni_station_candidates_pop.csv,      K = 3)
#   (E5 uses the same stations as E4. E1 uses the 47 manned stations of the prefectural capitals and is counted separately.)
# The stations are chosen in the same way as in the code that built the temperatures (accumulate / one_muni).
# Required: in the working directory, jma.csv (prec_no, station, date, temp, mark), the candidate tables above and jma_station_map.csv.
# Output: used_stations.csv (municipalities and days in which each station was used); on the screen, the counts and the share of quality marks of the stations used.
# !! This code was written in an environment without R and has not been run before. If it stops, report the line of the first error.

library(data.table)

MIN_KM <- 0.5
dates  <- seq(as.Date("1976-01-01"), as.Date("2015-12-31"), by = "day")

# ---- JMA daily mean temperature ----
jma <- fread("jma.csv", encoding = "UTF-8", colClasses = list(character = c("prec_no", "station", "mark")))
jma[, date := as.Date(date)]
jma[, temp := as.numeric(temp)]
jma[, jma_key := paste(as.integer(prec_no), station, sep = "|")]
jma[is.na(mark), mark := ""]
jma_mark <- copy(jma)                                   # Unmodified copy, to count the share of the marks
jma[mark == "]", temp := NA_real_]                      # As in the paper, "]" is treated as missing

smap <- fread("jma_station_map.csv", encoding = "UTF-8", colClasses = "character")[, .(kind, station_id, jma_key, my_name)]

prep <- function(file) {
  cand <- fread(file, encoding = "UTF-8", colClasses = list(character = c("code", "station_id")))
  cand[, start := as.Date(as.character(start), "%Y%m%d")]
  cand[, end   := as.Date(ifelse(is.na(end), "20991231", as.character(end)), "%Y%m%d")]
  cand <- merge(cand, smap[, .(kind, station_id, jma_key)], by = c("kind", "station_id"), all.x = TRUE, sort = FALSE)
  cand <- cand[!is.na(jma_key)]
  cand[order(code, -as.integer(within_cutoff), dist_km)]
}
cands <- list(area = prep("muni_station_candidates_noSummit.csv"),
              pop  = prep("muni_station_candidates_pop.csv"))

keys <- unique(c(cands$area$jma_key, cands$pop$jma_key))
w <- dcast(jma[jma_key %in% keys & date >= dates[1] & date <= dates[length(dates)], .(jma_key, date, temp)],
           date ~ jma_key, value.var = "temp", fun.aggregate = function(x) x[1])
Tm <- as.matrix(merge(data.table(date = dates), w, by = "date", all.x = TRUE)[, -1])
stopifnot(nrow(Tm) == length(dates))

# ---- One municipality: look at the stations from the nearest and take the K nearest with a value on that day (reserves only on days with no station within the limit) ----
used_by_muni <- function(cd, K) {
  acc <- function(cd, K, base_cnt = NULL) {
    cnt <- integer(length(dates))
    for (r in seq_len(nrow(cd))) {
      id <- cd$jma_key[r]
      if (!id %in% colnames(Tm)) next
      ok <- !is.na(Tm[, id]) & dates >= cd$start[r] & dates <= cd$end[r] & cnt < K
      if (!is.null(base_cnt)) ok <- ok & base_cnt == 0L
      TAL[id] <<- TAL[id] + sum(ok)
      cnt[ok] <- cnt[ok] + 1L
    }
    cnt
  }
  a <- acc(cd[within_cutoff == TRUE], K)
  acc(cd[within_cutoff == FALSE], 1L, base_cnt = a)
  invisible(NULL)
}

count_set <- function(cand, K) {
  TAL <<- setNames(numeric(ncol(Tm)), colnames(Tm))
  for (cd in split(cand, by = "code")) used_by_muni(cd, K)
  TAL
}

res <- list(E2 = count_set(cands$area, 1L),
            E3 = count_set(cands$area, 3L),
            E4 = count_set(cands$pop,  3L))

st <- unique(rbind(cands$area[, .(kind, station_id, jma_key)], cands$pop[, .(kind, station_id, jma_key)]))
st <- merge(st, smap[, .(kind, station_id, my_name)], by = c("kind", "station_id"), all.x = TRUE)
for (e in names(res)) set(st, j = paste0("muni_days_", e), value = unname(res[[e]][st$jma_key]))
st[, used_any := muni_days_E2 > 0 | muni_days_E3 > 0 | muni_days_E4 > 0]
fwrite(st, "used_stations.csv", bom = TRUE)

cat("\n== Number of stations used (used at least once) ==\n")
for (e in names(res)) {
  u <- st[get(paste0("muni_days_", e)) > 0]
  cat(sprintf("%s: %d stations (manned %d, AMeDAS %d)\n", e, nrow(u), sum(u$kind == "kansho"), sum(u$kind == "amedas")))
}
u <- st[used_any == TRUE]
cat(sprintf("Used in any of E2-E5: %d stations (manned %d, AMeDAS %d)\n", nrow(u), sum(u$kind == "kansho"), sum(u$kind == "amedas")))
cat(sprintf("Among the candidates (mountain-top stations excluded): %d stations. Not used: %d stations\n", nrow(st), nrow(st) - nrow(u)))

# ---- Share of quality marks of the daily mean temperature of the stations used (share of the rows of the JMA table, 1976-2015) ----
m <- jma_mark[jma_key %in% u$jma_key & date >= dates[1] & date <= dates[length(dates)]]
cat(sprintf("\nStation-days of the stations used (rows of the JMA table): %s rows. Mark ')' %.2f%%, mark ']' %.2f%%, empty temperature %.2f%%\n",
            format(nrow(m), big.mark = ","), 100 * mean(m$mark == ")"), 100 * mean(m$mark == "]"), 100 * mean(is.na(m$temp))))
