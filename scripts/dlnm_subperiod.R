# Sensitivity analysis for sub-periods: redo the two-stage DLNM analysis of E1-E5 using only the years from 1980 and from 2000
#
# Purpose: to check whether the poor fit of E4 (weighted by the population of the 2015 census) arises because the weights follow the population distribution of 2015, which does not match the earlier years.
#       If E4 is less disadvantaged in the more recent periods (or if E4 comes level with E3), the mismatch of the periods is a likely cause.
# Method: with the same settings as dlnm_two_stage.R (ns knots at the 10/75/90th percentile, lag 0-21 days, 7 df per year, quasi-Poisson, mixmeta REML, BLUP),
#       the dates are restricted to START_YEARS onwards and the first and second stage are redone. The earthquake periods are set to missing (as in the main analysis; only the 2011 earthquake falls in the period from 2000).
#       The results of the main analysis are not overwritten. A TAG such as "_nodis_from1980" is appended to the output file names.
# Input: area_deaths_daily.rds, area_temp_daily.rds (same as the main analysis)
# Output (for each START_YEARS): dlnm_stage1_E?_death_65+_nodis_from<year>.rds, dlnm_rr_E?_death_65+_nodis_from<year>.csv
#       At the end, compare_dlnm_exposures.R, fit_phi_scaled.R and abs_temp_rr.R are called with the same TAG (if they are in the same folder).
# Time: relative to the time per exposure of the main analysis, about 0.9 times from 1980 and about 0.4 times from 2000 (proportional to the number of days). RESUME = TRUE, so it continues from where it stopped.
# Usage: in RStudio, set WORKDIR and Source. First a test run with TEST_N <- 5, then the real run with TEST_N <- 0.

# ---- Preparation (everything needed is loaded here so that the script also runs after R is restarted with an empty workspace) ----
WORKDIR <- ""        # ★ Folder with area_deaths_daily.rds etc. If empty, the current working directory. Example: "path/to/workdir"
if (nzchar(WORKDIR)) setwd(WORKDIR)
need <- c("data.table", "dlnm", "mixmeta")            # splines and parallel are part of base R
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(data.table); library(dlnm); library(splines); library(mixmeta); library(parallel)

# ---- Settings ----
START_YEARS <- c(1980, 2000)                          # ★ First year of the analysis (data from 1 January of this year are used)
AGE        <- "65+"
EXPS       <- paste0("E", 1:5, "_death")              # Column names of area_temp_daily.rds
LAG        <- 21
VAR_PCT    <- c(10, 75, 90) / 100
DF_PER_YEAR <- 7
NCORES     <- max(1, detectCores() - 1)
DISASTER   <- list(c("1995-01-17", "1995-02-28"), c("2011-03-11", "2011-04-30"))
RESUME     <- TRUE
TEST_N     <- 0                                       # ★ If larger than 0, only the first n areas are used (for a test run). The results of such a run are not saved
PTS        <- c(p01 = 0.01, p025 = 0.025, p975 = 0.975, p99 = 0.99)
RUN_COMPARE <- TRUE                                   # Call the scripts for the comparison at the end

ad <- readRDS("area_deaths_daily.rds")[age_group == AGE, .(area_code, date, deaths)]
Tw <- readRDS("area_temp_daily.rds")
areas <- sort(unique(ad$area_code)); if (TEST_N > 0) areas <- areas[seq_len(TEST_N)]

fit_one <- function(d, LAG, VAR_PCT, DF_PER_YEAR, PTS) {      # Same as dlnm_two_stage.R
  library(dlnm); library(splines)
  tryCatch({
    d <- as.data.frame(d); d <- d[order(d$date), ]
    d$time <- seq_len(nrow(d)); d$dow <- factor(format(d$date, "%u"))
    kn <- quantile(d$temp, VAR_PCT, na.rm = TRUE)
    cb <- crossbasis(d$temp, lag = LAG, argvar = list(fun = "ns", knots = kn), arglag = list(fun = "ns", knots = logknots(LAG, 3)))
    fit <- glm(deaths ~ cb + ns(time, df = round(DF_PER_YEAR * nrow(d) / 365)) + dow, family = quasipoisson(), data = d, na.action = na.exclude)
    red <- crossreduce(cb, fit, cen = median(d$temp))
    list(coef = coef(red), vcov = vcov(red), knots = kn, bound = range(d$temp),
         pct = setNames(as.numeric(quantile(d$temp, c(PTS, 0.5))), c(names(PTS), "p50")), mean_temp = mean(d$temp),
         deaths = sum(d$deaths, na.rm = TRUE), disp = summary(fit)$dispersion,
         ll = sum(dpois(fit$y, fit$fitted.values, log = TRUE)), dev = deviance(fit), k = fit$rank, nobs = length(fit$y), ok = TRUE)
  }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
}

for (sy in START_YEARS) {
  TAG <- sprintf("_nodis_from%d", sy)
  d0 <- as.Date(sprintf("%d-01-01", sy))
  for (ex in EXPS) {
    message("\n==== ", ex, " / ", AGE, " / ", sy, " onwards ====")
    L <- lapply(areas, function(a) {
      d <- merge(ad[area_code == a & date >= d0, .(date, deaths)], Tw[area_code == a & date >= d0, .(date, temp = get(ex))], by = "date")
      d <- d[!is.na(temp)]
      for (w in DISASTER) d[date >= as.Date(w[1]) & date <= as.Date(w[2]), deaths := NA_integer_]
      d
    })
    names(L) <- areas
    f1 <- sprintf("dlnm_stage1_%s_%s%s.rds", ex, AGE, TAG)
    use_saved <- RESUME && file.exists(f1) && TEST_N == 0
    if (use_saved) { message("Reading the saved first stage: ", f1); res <- readRDS(f1)
    } else {
      t0 <- Sys.time(); cl <- makeCluster(NCORES)
      res <- parLapplyLB(cl, L, fit_one, LAG = LAG, VAR_PCT = VAR_PCT, DF_PER_YEAR = DF_PER_YEAR, PTS = PTS)
      stopCluster(cl); message("First stage: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
      bad <- names(res)[!vapply(res, function(r) isTRUE(r$ok), logical(1))]
      if (length(bad)) { message("Areas in which the fit failed: ", paste(bad, collapse = " ")); print(unique(vapply(res[bad], `[[`, "", "msg"))) }
      res <- res[setdiff(names(res), bad)]
      if (TEST_N == 0) saveRDS(res, f1)
    }
    res <- lapply(res, function(r) { names(r$pct) <- c(names(PTS), "p50"); r })
    dsp <- sapply(res, `[[`, "disp"); cat("Dispersion parameter (median / maximum):", round(median(dsp), 2), "/", round(max(dsp), 2), "\n")

    coefs <- t(sapply(res, `[[`, "coef")); S <- lapply(res, `[[`, "vcov")
    mm <- mixmeta(coefs ~ 1, S = S, method = "reml"); bl <- blup(mm, vcov = TRUE)
    tab <- rbindlist(lapply(seq_along(res), function(i) {
      r <- res[[i]]; b <- bl[[i]]$blup; V <- bl[[i]]$vcov
      bs <- function(x) onebasis(x, fun = "ns", knots = r$knots, Boundary.knots = r$bound)
      grid <- seq(r$pct[["p01"]], r$pct[["p99"]], by = 0.1)
      mmt <- grid[which.min(bs(grid) %*% b)]; bm <- bs(mmt)[1, ]
      rr <- function(x) { dd <- sweep(bs(x), 2, bm); est <- drop(dd %*% b); se <- sqrt(diag(dd %*% V %*% t(dd))); cbind(rr = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se)) }
      o <- rr(unlist(r$pct[names(PTS)]))
      out <- data.table(area_code = names(res)[i], mmt = mmt, mmt_pct = 100 * mean(L[[names(res)[i]]]$temp <= mmt), mean_temp = r$mean_temp, deaths = r$deaths)
      for (k in seq_along(PTS)) out[, (paste0(names(PTS)[k], c("_rr", "_lo", "_hi"))) := as.list(o[k, ])]
      out
    }))
    tab[, `:=`(exposure = ex, age_group = AGE)]
    if (TEST_N == 0) fwrite(tab, sprintf("dlnm_rr_%s_%s%s.csv", ex, AGE, TAG))
    cat("\n## ", ex, " (", sy, " onwards): median over areas\n", sep = ""); print(tab[, lapply(.SD, median), .SDcols = c("mmt", "mmt_pct", "p01_rr", "p99_rr")])
  }
  if (RUN_COMPARE && TEST_N == 0) {
    TAG_OVERRIDE <- TAG
    # Run in a separate environment (new.env), so the variables here are not overwritten
    for (f in c("compare_dlnm_exposures.R", "fit_phi_scaled.R", "abs_temp_rr.R"))
      if (file.exists(f)) { message("\n######## ", f, " (", TAG, ") ########"); source(f, local = new.env(), encoding = "UTF-8") } else message("!! ", f, " not found (place it in the same folder)")
    rm(TAG_OVERRIDE)
  }
}
