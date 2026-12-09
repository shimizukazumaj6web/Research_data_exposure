# Add E1 (one station of the prefectural capital) to loo_validation.R
#   Each AMeDAS record is left out and predicted with the temperature of "the station of the prefectural capital of the prefecture to which the site belongs",
#   and the errors are compared with E2 (K1), E3 (K3) and E5 (K3 + altitude correction) on the same days and at the same sites.
# Usage: run it as it is in the same R session in which loo_validation.R was run to the end
#   (stn, Tm, D, dates, season, hav_mat, accumulate, predict_k, cand and the settings must still exist)
# Input: pref_capital_station.csv (columns: pref, pref_name, capital_station, station_no, jma_key)
# Output: loo_by_station_E1.csv, loo_E1_by_pref.csv, loo_E1_summary.csv
# Notes:
#   * Sites within 1 km of the station of the prefectural capital are left out for all methods, because E1 would almost be the site itself (the methods are compared on a common sample).
#   * The prefecture of a site is determined from the first two digits of the municipality code of the nearest municipality (representative point). Near prefectural borders it can rarely be the neighbouring prefecture.
#   * No altitude correction is applied to E1 (as for E1 in the main text).
library(data.table)

# ---------------- Station of the prefectural capital ----------------
cap <- fread("pref_capital_station.csv", encoding = "UTF-8", colClasses = list(character = c("pref", "jma_key")))
cap[, pref := sprintf("%02d", as.integer(pref))]
miss <- setdiff(cap$jma_key, colnames(Tm))
if (length(miss)) { cat("Stations of the prefectural capitals that are not in the temperature matrix:", miss, "\n"); cap <- cap[!jma_key %in% miss] }
capstn <- stn[jma_key %in% cap$jma_key][order(jma_key, end)][, .SD[.N], by = jma_key][, .(jma_key, cap_alt = altitude_m)]
cap <- merge(cap, capstn, by = "jma_key", all.x = TRUE)

# ---------------- Prefecture of each site (first two digits of the code of the nearest municipality) ----------------
mu <- unique(cand[, .(code, muni_lon, muni_lat)])
mu[, pref := substr(code, 1, 2)]
Dm <- hav_mat(stn$st_lon, stn$st_lat, mu$muni_lon, mu$muni_lat)
stn[, pref := mu$pref[max.col(-Dm, ties.method = "first")]]
rm(Dm)

# ---------------- Leave one site out and compare E1, E2, E3 and E5 on the same days ----------------
eval_target_E1 <- function(ti) {
  capkey <- cap$jma_key[match(stn$pref[ti], cap$pref)]
  if (is.na(capkey)) return(NULL)
  d_cap <- min(D[ti, stn$jma_key == capkey])
  if (d_cap < EXCL_NEAR_KM) return(NULL)                                       # Same place as the station of the prefectural capital
  y <- Tm[, stn$jma_key[ti]]
  y[!(dates >= stn$start[ti] & dates <= stn$end[ti])] <- NA_real_
  if (sum(!is.na(y)) < MIN_OBS_DAYS) return(NULL)
  d <- D[ti, ]; d[ti] <- Inf; d[d < EXCL_NEAR_KM] <- Inf
  d[stn$jma_key == stn$jma_key[ti]] <- Inf
  cut <- CUT[stn$kind]
  inside <- which(d <= cut); inside <- inside[order(d[inside])]
  outside <- which(d > cut & is.finite(d)); outside <- outside[order(d[outside])]
  far <- c(head(outside[stn$kind[outside] == "amedas"], 5), head(outside[stn$kind[outside] == "kansho"], 3)); far <- far[order(d[far])]
  zt <- stn$altitude_m[ti]
  p1 <- predict_k(inside, far, 1L, d, zt); p3 <- predict_k(inside, far, 3L, d, zt)
  e0  <- Tm[, capkey] - y                                                      # E1
  e1  <- ifelse(p1$den > 0, p1$num / p1$den, NA_real_) - y                     # E2
  e3  <- ifelse(p3$den > 0, p3$num / p3$den, NA_real_) - y                     # E3
  dzb <- ifelse(p3$den > 0, p3$numdz / p3$den, NA_real_)
  e3L <- e3 - LAPSE * dzb                                                      # E5
  m <- !is.na(y) & !is.na(e0) & !is.na(e1) & !is.na(e3)
  if (sum(m) < 365) return(NULL)
  data.table(jma_key = stn$jma_key[ti], pref = stn$pref[ti], alt = zt, n = sum(m),
             cap_km = d_cap, dz_cap = zt - cap$cap_alt[match(capkey, cap$jma_key)], mean_dz = mean(dzb[m]),
             sse_k0 = sum(e0[m]^2), sse_k1 = sum(e1[m]^2), sse_k3 = sum(e3[m]^2), sse_k3L = sum(e3L[m]^2),
             bias_k0 = mean(e0[m]), bias_k1 = mean(e1[m]), bias_k3 = mean(e3[m]), bias_k3L = mean(e3L[m]))
}

targets <- which(stn$kind == "amedas")
if (TEST_N > 0) targets <- head(targets, TEST_N)
out1 <- vector("list", length(targets))
for (i in seq_along(targets)) {
  out1[[i]] <- eval_target_E1(targets[i])
  if (i %% 100 == 0) message(i, " / ", length(targets))
}
s1 <- rbindlist(out1[!vapply(out1, is.null, logical(1))])
fwrite(s1, "loo_by_station_E1.csv")
cat("\nRecords left out:", nrow(s1), "(without those removed within 1 km of the station of the prefectural capital), site-days:", format(sum(s1$n), big.mark = ","), "\n")

# ---------------- Results ----------------
M <- c(k0 = "E1 (one station of the prefectural capital)", k1 = "E2 (nearest station)", k3 = "E3 (3 nearest stations, IDW)", k3L = "E5 (E3 + altitude correction)")
rm_pool <- function(x) sapply(names(M), function(k) sqrt(sum(x[[paste0("sse_", k)]]) / sum(x$n)))
bias_pool <- function(x) sapply(names(M), function(k) sum(x[[paste0("bias_", k)]] * x$n) / sum(x$n))
ov <- data.table(method = unname(M), rmse_pooled = rm_pool(s1), bias_pooled = bias_pool(s1))
cat("\n## Overall (the same sites and days for E1-E5)\n"); print(ov[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])

# By class of the distance from the station of the prefectural capital
s1[, cap_cls := cut(cap_km, c(0, 30, 60, 100, 200, Inf), right = FALSE, labels = c("<30", "30-60", "60-100", "100-200", ">=200"))]
bycap <- s1[, c(list(records = .N, days = sum(n)), as.list(setNames(rm_pool(.SD), names(M)))), by = cap_cls][order(cap_cls)]
cat("\n## RMSE (deg C) by class of the distance (km) from the station of the prefectural capital\n"); print(bycap[, lapply(.SD, function(z) if (is.numeric(z) && !is.integer(z)) round(z, 3) else z)])

# By class of the altitude difference between the site left out and the station of the prefectural capital
s1[, dzc_cls := cut(abs(dz_cap), c(0, 50, 100, 200, 400, Inf), right = FALSE, labels = c("<50", "50-100", "100-200", "200-400", ">=400"))]
bydzc <- s1[, c(list(records = .N, days = sum(n)), as.list(setNames(rm_pool(.SD), names(M)))), by = dzc_cls][order(dzc_cls)]
cat("\n## RMSE (deg C) by class of the altitude difference (m) from the station of the prefectural capital\n"); print(bydzc[, lapply(.SD, function(z) if (is.numeric(z) && !is.integer(z)) round(z, 3) else z)])

# By prefecture (to place it beside the change in the fit of the areas)
byp <- s1[, c(list(records = .N, days = sum(n)), as.list(setNames(rm_pool(.SD), names(M)))), by = pref][order(pref)]
byp <- merge(byp, unique(cap[, .(pref, pref_name)]), by = "pref", all.x = TRUE)
fwrite(byp, "loo_E1_by_pref.csv")
cat("\n## By prefecture (top 5: prefectures with the largest RMSE of E1)\n"); print(head(byp[order(-`k0`)][, .(pref_name, records, E1 = round(k0, 2), E2 = round(k1, 2), E3 = round(k3, 2), E5 = round(k3L, 2))], 5))

# How different the site left out is from the station of the prefectural capital: share of sites in which E2 has a smaller RMSE than E1, by site
stk1 <- s1[, .(n = sum(n), sse_k0 = sum(sse_k0), sse_k1 = sum(sse_k1)), by = jma_key]
cat("\nShare of sites (series) in which the RMSE of E2 is smaller than that of E1:", round(100 * mean(stk1$sse_k1 < stk1$sse_k0), 1), "%\n")

fwrite(rbind(ov[, .(table = "overall", key = method, rmse = rmse_pooled, bias = bias_pooled)],
             melt(bycap[, c("cap_cls", names(M)), with = FALSE], id.vars = "cap_cls", variable.name = "key", value.name = "rmse")[, .(table = "by_cap_km", key = paste(cap_cls, key), rmse = rmse, bias = NA_real_)],
             melt(bydzc[, c("dzc_cls", names(M)), with = FALSE], id.vars = "dzc_cls", variable.name = "key", value.name = "rmse")[, .(table = "by_dz_cap", key = paste(dzc_cls, key), rmse = rmse, bias = NA_real_)]),
       "loo_E1_summary.csv")
