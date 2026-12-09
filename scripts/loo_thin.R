# Validation with thinned stations: only a random part of the stations that can be used for the prediction is kept, and the errors of E1, E2, E3 and E5 are compared
#   Which assignment gets worse first when the stations become sparse (assuming a country with a network sparser than the AMeDAS network of Japan).
#   The sites left out and measured (about N_T records) are the same at all densities. Only the stations used for the prediction (manned stations included) are kept, with the share p.
#   E1 (one station of the prefectural capital) does not depend on the number of stations, so it serves as the reference line.
# Usage: run it as it is in the same R session in which loo_validation.R and loo_add_E1.R were run
#   (stn, Tm, D, dates, accumulate, predict_k, cap and the settings must still exist)
# First check with N_T <- 20, REPS <- 1, then run with the real values (the real run takes about 2-3 times as long as the validation of all sites)
# Output: loo_thin_runs.csv (each run), loo_thin_summary.csv (mean, minimum and maximum by density)
library(data.table)
set.seed(20261204)
N_T      <- 300                     # Number of records left out and measured (random sample. The same at all densities)
P_LEVELS <- c(1, 0.5, 0.25, 0.1)    # Share of the stations that can be used for the prediction
REPS     <- 3                       # Number of repetitions of the thinning when p < 1 (once for p = 1)

targets_all <- which(stn$kind == "amedas")
targets <- sort(sample(targets_all, min(N_T, length(targets_all))))
series  <- unique(stn$jma_key)

eval_thin <- function(ti, keep) {
  capkey <- cap$jma_key[match(stn$pref[ti], cap$pref)]
  if (is.na(capkey)) return(NULL)
  d_cap <- min(D[ti, stn$jma_key == capkey])
  if (d_cap < EXCL_NEAR_KM) return(NULL)
  y <- Tm[, stn$jma_key[ti]]
  y[!(dates >= stn$start[ti] & dates <= stn$end[ti])] <- NA_real_
  if (sum(!is.na(y)) < MIN_OBS_DAYS) return(NULL)
  d <- D[ti, ]; d[ti] <- Inf; d[d < EXCL_NEAR_KM] <- Inf
  d[stn$jma_key == stn$jma_key[ti]] <- Inf
  d[!keep] <- Inf                                                           # Thinned stations are not used
  if (!any(is.finite(d))) return(NULL)
  cut <- CUT[stn$kind]
  inside <- which(d <= cut); inside <- inside[order(d[inside])]
  outside <- which(d > cut & is.finite(d)); outside <- outside[order(d[outside])]
  far <- c(head(outside[stn$kind[outside] == "amedas"], 5), head(outside[stn$kind[outside] == "kansho"], 3)); far <- far[order(d[far])]
  zt <- stn$altitude_m[ti]
  p1 <- predict_k(inside, far, 1L, d, zt); p3 <- predict_k(inside, far, 3L, d, zt)
  e0  <- Tm[, capkey] - y
  e1  <- ifelse(p1$den > 0, p1$num / p1$den, NA_real_) - y
  e3  <- ifelse(p3$den > 0, p3$num / p3$den, NA_real_) - y
  dzb <- ifelse(p3$den > 0, p3$numdz / p3$den, NA_real_)
  e3L <- e3 - LAPSE * dzb
  m <- !is.na(y) & !is.na(e0) & !is.na(e1) & !is.na(e3)
  if (sum(m) < 365) return(NULL)
  data.table(n = sum(m), nearest_km = min(d), n_in = length(inside),
             sse_k0 = sum(e0[m]^2), sse_k1 = sum(e1[m]^2), sse_k3 = sum(e3[m]^2), sse_k3L = sum(e3L[m]^2),
             bias_k0 = mean(e0[m]), bias_k1 = mean(e1[m]), bias_k3 = mean(e3[m]), bias_k3L = mean(e3L[m]))
}

runs <- list()
for (p in P_LEVELS) {
  for (r in seq_len(if (p < 1) REPS else 1L)) {
    kept <- if (p < 1) sample(series, max(1L, round(p * length(series)))) else series
    keep <- stn$jma_key %in% kept
    rows <- vector("list", length(targets))
    for (i in seq_along(targets)) rows[[i]] <- eval_thin(targets[i], keep)
    s <- rbindlist(rows[!vapply(rows, is.null, logical(1))])
    runs[[length(runs) + 1]] <- data.table(
      p = p, rep = r, records = nrow(s), days = sum(s$n),
      median_nearest_km = median(s$nearest_km), median_stations_in_limit = median(s$n_in),
      rmse_E1 = sqrt(sum(s$sse_k0) / sum(s$n)), rmse_E2 = sqrt(sum(s$sse_k1) / sum(s$n)),
      rmse_E3 = sqrt(sum(s$sse_k3) / sum(s$n)), rmse_E5 = sqrt(sum(s$sse_k3L) / sum(s$n)),
      bias_E1 = sum(s$bias_k0 * s$n) / sum(s$n), bias_E2 = sum(s$bias_k1 * s$n) / sum(s$n),
      bias_E3 = sum(s$bias_k3 * s$n) / sum(s$n), bias_E5 = sum(s$bias_k3L * s$n) / sum(s$n))
    message("p = ", p, "  rep = ", r, "  records = ", nrow(s), "  RMSE E1/E2/E3/E5 = ",
            paste(round(unlist(runs[[length(runs)]][, .(rmse_E1, rmse_E2, rmse_E3, rmse_E5)]), 2), collapse = " / "))
  }
}
runs <- rbindlist(runs)
fwrite(runs, "loo_thin_runs.csv")
summ <- runs[, .(reps = .N, records = round(mean(records)), median_nearest_km = mean(median_nearest_km), median_stations_in_limit = mean(median_stations_in_limit),
                 E1 = mean(rmse_E1), E2 = mean(rmse_E2), E3 = mean(rmse_E3), E5 = mean(rmse_E5),
                 E2_min = min(rmse_E2), E2_max = max(rmse_E2), E3_min = min(rmse_E3), E3_max = max(rmse_E3), E5_min = min(rmse_E5), E5_max = max(rmse_E5)), by = p]
summ[, `:=`(gain_E3_vs_E2_pct = 100 * (E2 - E3) / E2, gain_E5_vs_E3_pct = 100 * (E3 - E5) / E3)]
fwrite(summ, "loo_thin_summary.csv")
cat("\n## RMSE (deg C. Mean over the repeated thinnings) by share p of the stations that can be used for the prediction\n")
print(summ[, .(p, reps, records, median_nearest_km = round(median_nearest_km, 1), median_stations_in_limit,
               E1 = round(E1, 2), E2 = round(E2, 2), E3 = round(E3, 2), E5 = round(E5, 2),
               E5_range = paste0(round(E5_min, 2), "-", round(E5_max, 2)),
               gain_E3_vs_E2_pct = round(gain_E3_vs_E2_pct, 1), gain_E5_vs_E3_pct = round(gain_E5_vs_E3_pct, 1))])
cat("\nWritten: loo_thin_runs.csv, loo_thin_summary.csv\n")
