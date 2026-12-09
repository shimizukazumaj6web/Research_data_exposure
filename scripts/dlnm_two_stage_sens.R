# Two-stage DLNM analysis (first stage: fit by area -> second stage: BLUP)
#   First stage: a quasi-Poisson DLNM (temperature x lag 0-21 days) is fitted in each area and the cumulative exposure-response over all lags is reduced
#   Second stage: the reduced coefficients are pooled with mixmeta, and the MMT and the RR (cold: 1st percentile, heat: 99th percentile) are derived from the BLUP of each area
#
# For sensitivity analyses (SCEN switches between "dis" = earthquake periods included and "u65" = ages 0-64). The results of the main analysis are not overwritten (the age group and the TAG in the file names differ)
# Input: area_deaths_daily.rds, area_temp_daily.rds (output of make_area_daily.R)
# Output: dlnm_stage1_<exposure>_<age group><TAG>.rds (first stage), dlnm_rr_<exposure>_<age group><TAG>.csv (MMT and RR by area). TAG = "_nodis" when the earthquakes are excluded
# Packages: dlnm, splines, mixmeta, data.table, parallel
library(data.table); library(dlnm); library(splines); library(mixmeta); library(parallel)

# ---- Settings ----
SCEN <- "dis"   # ★ "dis": earthquake periods included (ages 65+) / "u65": ages 0-64 (earthquake periods excluded). Run the two in turn
AGE  <- if (SCEN == "u65") "0-64" else "65+"
EXCLUDE_DISASTER <- (SCEN != "dis")
EXPS       <- c("E1_death", "E2_death", "E3_death", "E4_death", "E5_death")   # Weights of the deaths (the same as the main analysis of the paper)
LAG        <- 21
VAR_PCT    <- c(10, 75, 90) / 100                     # Knots of the ns of the temperature (percentiles within each area)
DF_PER_YEAR <- 7                                      # Degrees of freedom of the long-term trend (per year). If it is too heavy, use 4 as a sensitivity analysis
NCORES     <- max(1, detectCores() - 1)
# The periods of the great earthquakes are removed from the fit by setting the deaths to missing (the same periods for all areas and exposures).
#   Great Hanshin-Awaji earthquake (1995-01-17), Great East Japan earthquake (2011-03-11). Deaths by tsunami and collapse raise the daily deaths regardless of the temperature.
DISASTER <- list(c("1995-01-17", "1995-02-28"), c("2011-03-11", "2011-04-30"))
TAG        <- if (EXCLUDE_DISASTER) "_nodis" else ""    # Suffix of the output file names
RESUME     <- TRUE                                    # TRUE: if a saved first stage (dlnm_stage1_*.rds) exists, read it and redo only the second stage
TEST_N     <- 0                                       # ★ If larger than 0, only the first n areas are used (for a test run). 0 for the real run
PTS        <- c(p01 = 0.01, p025 = 0.025, p975 = 0.975, p99 = 0.99)   # Percentiles of the temperature at which the RR is derived

ad <- readRDS("area_deaths_daily.rds")[age_group == AGE, .(area_code, date, deaths)]
Tw <- readRDS("area_temp_daily.rds")
areas <- sort(unique(ad$area_code)); if (TEST_N > 0) areas <- areas[seq_len(TEST_N)]

# ================= First stage =================
fit_one <- function(d, LAG, VAR_PCT, DF_PER_YEAR, PTS) {
  library(dlnm); library(splines)
  tryCatch({
    d <- as.data.frame(d); d <- d[order(d$date), ]
    d$time <- seq_len(nrow(d)); d$dow <- factor(format(d$date, "%u"))
    kn <- quantile(d$temp, VAR_PCT, na.rm = TRUE)
    cb <- crossbasis(d$temp, lag = LAG,
                     argvar = list(fun = "ns", knots = kn),
                     arglag = list(fun = "ns", knots = logknots(LAG, 3)))
    fit <- glm(deaths ~ cb + ns(time, df = round(DF_PER_YEAR * nrow(d) / 365)) + dow,
               family = quasipoisson(), data = d, na.action = na.exclude)
    red <- crossreduce(cb, fit, cen = median(d$temp))
    list(coef = coef(red), vcov = vcov(red), knots = kn, bound = range(d$temp),
         pct = setNames(as.numeric(quantile(d$temp, c(PTS, 0.5))), c(names(PTS), "p50")), mean_temp = mean(d$temp),
         deaths = sum(d$deaths, na.rm = TRUE), disp = summary(fit)$dispersion,
         ll = sum(dpois(fit$y, fit$fitted.values, log = TRUE)),     # Poisson log-likelihood (used to compare the exposures; comparable because the days and the formula are the same)
         dev = deviance(fit), k = fit$rank, nobs = length(fit$y), ok = TRUE)
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
}

for (ex in EXPS) {
  message("\n==== ", ex, " / ", AGE, " ====")
  L <- lapply(areas, function(a) {
    d <- merge(ad[area_code == a, .(date, deaths)], Tw[area_code == a, .(date, temp = get(ex))], by = "date")
    d <- d[!is.na(temp)]
    if (EXCLUDE_DISASTER) for (w in DISASTER) d[date >= as.Date(w[1]) & date <= as.Date(w[2]), deaths := NA_integer_]
    d
  })
  names(L) <- areas
  f1 <- sprintf("dlnm_stage1_%s_%s%s.rds", ex, AGE, TAG)
  use_saved <- RESUME && file.exists(f1) && TEST_N == 0
  if (use_saved) {
    res <- readRDS(f1)
    if (!all(vapply(res, function(r) !is.null(r$ll), logical(1)))) { message("The saved first stage has no ll, so it is recomputed: ", f1); use_saved <- FALSE }
  }
  if (use_saved) {
    message("Reading the saved first stage: ", f1)
  } else {
    t0 <- Sys.time()
    cl <- makeCluster(NCORES)
    res <- parLapplyLB(cl, L, fit_one, LAG = LAG, VAR_PCT = VAR_PCT, DF_PER_YEAR = DF_PER_YEAR, PTS = PTS)
    stopCluster(cl)
    message("First stage: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
    bad <- names(res)[!vapply(res, function(r) isTRUE(r$ok), logical(1))]
    if (length(bad)) { message("Areas in which the fit failed: ", paste(bad, collapse = " ")); print(unique(vapply(res[bad], `[[`, "", "msg"))) }
    res <- res[setdiff(names(res), bad)]
    saveRDS(res, f1)
  }
  # In results saved by an earlier version, the names of the temperature quantiles are "1%" etc. The names are harmonised here
  res <- lapply(res, function(r) { names(r$pct) <- c(names(PTS), "p50"); r })
  dsp <- sapply(res, `[[`, "disp")
  cat("Dispersion parameter (median / maximum):", round(median(dsp), 2), "/", round(max(dsp), 2), "\n")
  cat("Areas with the largest dispersion parameters (top 5):\n"); print(round(sort(dsp, decreasing = TRUE)[1:5], 2))

  # ================= Second stage =================
  coefs <- t(sapply(res, `[[`, "coef")); S <- lapply(res, `[[`, "vcov")
  mm <- mixmeta(coefs ~ 1, S = S, method = "reml")
  print(summary(mm))                                          # Output of I2 and the Q test
  bl <- blup(mm, vcov = TRUE)

  tab <- rbindlist(lapply(seq_along(res), function(i) {
    r <- res[[i]]; b <- bl[[i]]$blup; V <- bl[[i]]$vcov
    bs <- function(x) onebasis(x, fun = "ns", knots = r$knots, Boundary.knots = r$bound)
    grid <- seq(r$pct[["p01"]], r$pct[["p99"]], by = 0.1)       # The MMT is searched within the 1st-99th percentile range
    mmt <- grid[which.min(bs(grid) %*% b)]
    bm <- bs(mmt)[1, ]
    rr <- function(x) {
      dd <- sweep(bs(x), 2, bm)
      est <- drop(dd %*% b); se <- sqrt(diag(dd %*% V %*% t(dd)))
      cbind(rr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
    }
    o <- rr(unlist(r$pct[names(PTS)]))
    out <- data.table(area_code = names(res)[i], mmt = mmt, mmt_pct = 100 * mean(L[[names(res)[i]]]$temp <= mmt),
                      mean_temp = r$mean_temp, deaths = r$deaths)
    for (k in seq_along(PTS)) out[, (paste0(names(PTS)[k], c("_rr", "_lo", "_hi"))) := as.list(o[k, ])]
    out
  }))
  tab[, `:=`(exposure = ex, age_group = AGE)]
  fwrite(tab, sprintf("dlnm_rr_%s_%s%s.csv", ex, AGE, TAG))
  cat("\n## ", ex, ": summary of the RR by area (median)\n"); print(tab[, lapply(.SD, median), .SDcols = c("mmt", "mmt_pct", "p01_rr", "p99_rr")])
}
