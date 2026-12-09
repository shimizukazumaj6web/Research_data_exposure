# Validation of the temperature itself (leave-one-out)
#   Each AMeDAS station is left out, and the temperature of the site is predicted from the surrounding stations with the same methods as E2, E3 and E5 and compared with the observation.
#     K1       = nearest station                                (method of E2)
#     K3       = inverse-distance weights of up to 3 nearest stations (method of E3)
#     K3+alt   = K3 with a correction for the altitude difference (0.0065 deg C/m)  (method of E5. The correction is to the altitude of the site left out)
#   No death data are used. The validation answers "which assignment reproduces the temperature most accurately", "does the altitude correction help" and "which lapse rate is best".
# Notes:
#   * What can be validated is the choice of stations, the averaging and the altitude correction. The effect of the population centroid (E4) cannot be validated this way because there is no station at the centroid.
#   * Around a site left out, the stations are sparser than around a municipality (farther than the median distance from a municipality to the nearest station, 7.6 km), so the errors come out somewhat larger.
#   * A station that was moved has several records (position, altitude, period). Each record is evaluated only for its own period, and all records of the same series are left out of the prediction
#     (otherwise the observation of the site itself would enter the prediction and the error would be too small). Other series within 1 km of the site left out are also not used.
# Usage: as for weather_step2_muni_daily.R, first load jma (daily mean temperature of all prefectures; columns prec_no, station, date, temp, mark).
# Input: muni_station_candidates_pop.csv (position and altitude of the stations), jma_station_map.csv (station number <-> temperature series)
# Output: loo_by_station.csv, loo_summary.csv, loo_gamma.csv
library(data.table); library(readr); library(dplyr); library(tidyr); library(tibble)

TEST_N        <- 0            # ★ If larger than 0, only the first n sites (for a test run)
MIN_OBS_DAYS  <- 1095         # Only AMeDAS records with observations for at least 3 years (1095 days) in their period are left out
EXCL_NEAR_KM  <- 1.0          # Stations within 1 km of the site left out are also not used for the prediction
MIN_KM        <- 0.5          # Lower limit of the distance (as in E2-E5)
LAPSE         <- 0.0065       # Lapse rate of E5 (deg C/m)
GAMMA_GRID    <- seq(0, 0.010, by = 0.001)
CUT           <- c(amedas = 30, kansho = 60)   # Upper limit of the distance (km) (as in E2-E5)
dates <- seq(as.Date("1976-01-01"), as.Date("2015-12-31"), by = "day")
mon <- as.integer(format(dates, "%m"))
season <- c("DJF", "DJF", "MAM", "MAM", "MAM", "JJA", "JJA", "JJA", "SON", "SON", "SON", "DJF")[mon]

# ---------------- Matrix of the stations and temperatures (built in the same way as in weather_step2_muni_daily.R) ----------------
cand <- fread("muni_station_candidates_pop.csv", encoding = "UTF-8", colClasses = list(character = c("code", "station_id")))
stn  <- unique(cand[, .(kind, station_id, station_name, st_lat, st_lon, altitude_m, start, end)])
stn[, start := as.Date(as.character(start), "%Y%m%d")]
stn[, end := as.Date(ifelse(is.na(end), "20991231", as.character(end)), "%Y%m%d")]
smap <- read_csv("jma_station_map.csv", col_types = cols(.default = "c")) |> select(kind, station_id, jma_key) |> as.data.table()
stn  <- merge(stn, smap, by = c("kind", "station_id"), all.x = TRUE, sort = FALSE)[!is.na(jma_key) & !is.na(altitude_m)]

if (!inherits(jma$date, "Date")) {
  jma$date <- if (all(grepl("^[0-9]{8}$", head(na.omit(as.character(jma$date)), 100)))) as.Date(as.character(jma$date), "%Y%m%d") else as.Date(jma$date)
}
jma <- jma |> mutate(temp = as.numeric(temp), temp = ifelse(mark %in% "]", NA_real_, temp))   # "]" is treated as missing
jma_w <- jma |> mutate(jma_key = paste(prec_no, station, sep = "|")) |>
  filter(jma_key %in% unique(stn$jma_key), date >= as.Date("1976-01-01"), date <= as.Date("2015-12-31")) |>
  select(jma_key, date, temp)
stopifnot(!anyDuplicated(jma_w[c("jma_key", "date")]))
Tm <- tibble(date = dates) |> left_join(tidyr::pivot_wider(jma_w, names_from = jma_key, values_from = temp), by = "date") |>
  select(-date) |> as.matrix()
stn <- stn[jma_key %in% colnames(Tm)]
cat("Stations:", nrow(stn), "(AMeDAS", sum(stn$kind == "amedas"), ", manned", sum(stn$kind == "kansho"), ")\n")

hav_mat <- function(lo1, la1, lo2, la2) {
  R <- 6371.0088; r <- pi / 180
  lo1 <- lo1 * r; la1 <- la1 * r; lo2 <- lo2 * r; la2 <- la2 * r
  a <- sin(outer(la1, la2, function(a, b) (b - a) / 2))^2 + outer(cos(la1), cos(la2)) * sin(outer(lo1, lo2, function(a, b) (b - a) / 2))^2
  2 * R * asin(sqrt(pmin(a, 1)))
}
D <- hav_mat(stn$st_lon, stn$st_lat, stn$st_lon, stn$st_lat)

# Look at the stations of idx from the nearest and add up, with inverse-distance weights, the K nearest with an observation on that day. dz = altitude of the site left out - altitude of the station
accumulate <- function(idx, K, d, zt, base_cnt = NULL) {
  n <- length(dates); num <- numeric(n); numdz <- numeric(n); den <- numeric(n); cnt <- integer(n)
  for (j in idx) {
    v <- Tm[, stn$jma_key[j]]
    ok <- !is.na(v) & dates >= stn$start[j] & dates <= stn$end[j] & cnt < K      # Use only the operating period of the record
    if (!is.null(base_cnt)) ok <- ok & base_cnt == 0L
    w <- 1 / pmax(d[j], MIN_KM)
    num[ok] <- num[ok] + w * v[ok]; numdz[ok] <- numdz[ok] + w * (zt - stn$altitude_m[j]); den[ok] <- den[ok] + w; cnt[ok] <- cnt[ok] + 1L
  }
  list(num = num, numdz = numdz, den = den, cnt = cnt)
}
predict_k <- function(inside, far, K, d, zt) {
  a <- accumulate(inside, K, d, zt); fb <- accumulate(far, 1L, d, zt, base_cnt = a$cnt)
  list(num = a$num + fb$num, numdz = a$numdz + fb$numdz, den = a$den + fb$den)
}

eval_target <- function(ti) {
  y <- Tm[, stn$jma_key[ti]]
  y[!(dates >= stn$start[ti] & dates <= stn$end[ti])] <- NA_real_              # Evaluate only the period of this record
  if (sum(!is.na(y)) < MIN_OBS_DAYS) return(NULL)
  d <- D[ti, ]; d[ti] <- Inf; d[d < EXCL_NEAR_KM] <- Inf
  d[stn$jma_key == stn$jma_key[ti]] <- Inf                                    # Other records of the same series are not used
  cut <- CUT[stn$kind]
  inside <- which(d <= cut); inside <- inside[order(d[inside])]
  outside <- which(d > cut & is.finite(d)); outside <- outside[order(d[outside])]
  far <- c(head(outside[stn$kind[outside] == "amedas"], 5), head(outside[stn$kind[outside] == "kansho"], 3)); far <- far[order(d[far])]
  zt <- stn$altitude_m[ti]
  p1 <- predict_k(inside, far, 1L, d, zt); p3 <- predict_k(inside, far, 3L, d, zt)
  e1 <- ifelse(p1$den > 0, p1$num / p1$den, NA_real_) - y
  e3 <- ifelse(p3$den > 0, p3$num / p3$den, NA_real_) - y
  dzb <- ifelse(p3$den > 0, p3$numdz / p3$den, NA_real_)        # Mean altitude difference (site left out - surrounding stations)
  e3L <- e3 - LAPSE * dzb
  m <- !is.na(y) & !is.na(e1) & !is.na(e3)                       # Compare the three methods on the same days only
  if (sum(m) < 365) return(NULL)
  sse_g <- sapply(GAMMA_GRID, function(g) tapply((e3[m] - g * dzb[m])^2, season[m], sum)[c("DJF", "MAM", "JJA", "SON")])
  n_s   <- tapply(rep(1, sum(m)), season[m], sum)[c("DJF", "MAM", "JJA", "SON")]
  list(row = data.table(jma_key = stn$jma_key[ti], name = stn$station_name[ti], alt = zt, n = sum(m),
                        nearest_km = min(d), mean_dz = mean(dzb[m]),
                        sse_k1 = sum(e1[m]^2), sse_k3 = sum(e3[m]^2), sse_k3L = sum(e3L[m]^2),
                        bias_k1 = mean(e1[m]), bias_k3 = mean(e3[m]), bias_k3L = mean(e3L[m]),
                        mae_k1 = mean(abs(e1[m])), mae_k3 = mean(abs(e3[m])), mae_k3L = mean(abs(e3L[m]))),
       gamma = sse_g, n_s = n_s)
}

cat("Records (position, altitude, period):", nrow(stn), ", series:", uniqueN(stn$jma_key), "\n")
targets <- which(stn$kind == "amedas")
if (TEST_N > 0) targets <- head(targets, TEST_N)
out <- vector("list", length(targets))
for (i in seq_along(targets)) {
  out[[i]] <- eval_target(targets[i])
  if (i %% 100 == 0) message(i, " / ", length(targets))
}
out <- out[!vapply(out, is.null, logical(1))]
st <- rbindlist(lapply(out, `[[`, "row"))
st[, `:=`(rmse_k1 = sqrt(sse_k1 / n), rmse_k3 = sqrt(sse_k3 / n), rmse_k3L = sqrt(sse_k3L / n))]
fwrite(st, "loo_by_station.csv")

# ---------------- Results ----------------
stk <- st[, .(n = sum(n), sse_k1 = sum(sse_k1), sse_k3 = sum(sse_k3), sse_k3L = sum(sse_k3L)), by = jma_key]
stk[, `:=`(rmse_k1 = sqrt(sse_k1 / n), rmse_k3 = sqrt(sse_k3 / n), rmse_k3L = sqrt(sse_k3L / n))]
cat("\nRecords left out:", nrow(st), ", series (stations):", nrow(stk), ", site-days:", format(sum(st$n), big.mark = ","), "\n")
cat("\n## RMSE (deg C): value pooled over all sites and days, and the mean of the RMSE of the sites\n")
sm <- rbindlist(lapply(c("k1", "k3", "k3L"), function(k) data.table(
  method = c(k1 = "K1 (E2)", k3 = "K3 (E3)", k3L = "K3+altitude correction (E5)")[[k]],
  rmse_pooled = sqrt(sum(st[[paste0("sse_", k)]]) / sum(st$n)),
  rmse_station_mean = mean(stk[[paste0("rmse_", k)]]), rmse_station_median = median(stk[[paste0("rmse_", k)]]),
  mae_pooled = sum(st[[paste0("mae_", k)]] * st$n) / sum(st$n), bias_pooled = sum(st[[paste0("bias_", k)]] * st$n) / sum(st$n))))
print(sm[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
cat("\n## Comparison by site (share of sites with the smaller RMSE)\n")
cat("K3 smaller than K1:", round(100 * mean(stk$rmse_k3 < stk$rmse_k1), 1), "%\n")
cat("K3+altitude correction smaller than K3:", round(100 * mean(stk$rmse_k3L < stk$rmse_k3), 1), "%\n")

cls <- cut(abs(st$mean_dz), c(0, 50, 100, 200, 400, Inf), right = FALSE, labels = c("<50", "50-100", "100-200", "200-400", ">=400"))
bydz <- st[, .(stations = .N, days = sum(n), rmse_k1 = sqrt(sum(sse_k1) / sum(n)), rmse_k3 = sqrt(sum(sse_k3) / sum(n)), rmse_k3L = sqrt(sum(sse_k3L) / sum(n)),
               bias_k3 = sum(bias_k3 * n) / sum(n), bias_k3L = sum(bias_k3L * n) / sum(n)), by = .(abs_dz_class = cls)][order(abs_dz_class)]
cat("\n## RMSE by class of the altitude difference (absolute value of the difference between the site left out and the mean of the surrounding stations, m)\n")
print(bydz[, lapply(.SD, function(z) if (is.numeric(z) && !is.integer(z)) round(z, 3) else z)])

G <- Reduce(`+`, lapply(out, `[[`, "gamma")); N <- Reduce(`+`, lapply(out, `[[`, "n_s"))
gm <- data.table(gamma = GAMMA_GRID, all = sqrt(colSums(G) / sum(N)))
for (s in c("DJF", "MAM", "JJA", "SON")) gm[[s]] <- sqrt(G[s, ] / N[[s]])
fwrite(gm, "loo_gamma.csv")
cat("\n## RMSE by lapse rate (deg C/m) (prediction of K3. Overall and by season)\n"); print(gm[, lapply(.SD, round, 4)])
cat("Lapse rate with the smallest RMSE: overall", gm$gamma[which.min(gm$all)], ",",
    paste(sapply(c("DJF", "MAM", "JJA", "SON"), function(s) paste0(s, " ", gm$gamma[which.min(gm[[s]])])), collapse = ","), "\n")
fwrite(rbind(sm[, .(table = "overall", key = method, rmse_pooled, rmse_station_mean, rmse_station_median, mae_pooled, bias_pooled)],
             bydz[, .(table = "by_abs_dz", key = as.character(abs_dz_class), rmse_pooled = rmse_k3L, rmse_station_mean = rmse_k3, rmse_station_median = rmse_k1,
                      mae_pooled = NA_real_, bias_pooled = NA_real_)], fill = TRUE), "loo_summary.csv")
