# Check whether the temperature-attributable deaths (cold and heat) change with the exposure (E1-E5)
# Input: dlnm_stage1_<exposure>_death_<age group><TAG>.rds (first stage; output of dlnm_two_stage.R), area_deaths_daily.rds, area_temp_daily.rds
# Method (forward perspective, following the definition of Gasparrini & Leone 2014; the version that can be computed from the cumulative curve alone):
#       the cumulative exposure-response curve (sum over lags 0-21 days) of the BLUP of each area is applied to the temperature of day t and
#       assigned to the (mean) deaths of the days t to t+21 that it affects.
#       Attributable fraction AF_t = 1 - exp(-(basis(temperature_t) - basis(MMT)) %*% BLUP), attributable deaths AN_t = AF_t * (mean deaths of days t to t+LAG).
#       The mean of the deaths is taken over the days with observations, leaving out missing days such as the earthquake periods. Near the end of the data it is the mean of the available days.
#       The denominator of the attributable fraction (deaths) is, as before, the total number of deaths used in the fit.
#       Cold = days with temperature below the MMT, heat = days above it. Extreme = temperature at or below the 2.5th / at or above the 97.5th percentile.
#       The confidence interval of the national total comes from NSIM draws of the BLUP of each area from a multivariate normal distribution, summed over areas (areas assumed independent; the uncertainty of the overall mean of the second stage is not included).
# The outputs get the suffix _fwd so that the original outputs are not overwritten. At the end, the difference from the original national table is displayed.
# Change SCEN to "main", "pop", "dis" and "u65" and run the script four times (each with the same settings as the original script).
# Output: <PFX>_area_<exposure>_fwd.csv (by area), <PFX>_summary_fwd.csv (national, by exposure), <PFX>_compare_steps_fwd.csv (change by step). PFX is attrib for the main analysis
library(data.table); library(dlnm); library(splines); library(mixmeta)

SCEN <- "main"      # ★ "main": main analysis / "pop": population weights / "dis": earthquake periods included / "u65": ages 0-64. Run the four in turn
AGE  <- if (SCEN == "u65") "0-64" else "65+"
EXCLUDE_DISASTER <- (SCEN != "dis")
TAG  <- if (EXCLUDE_DISASTER) "_nodis" else ""
WT   <- if (SCEN == "pop") "pop" else "death"; LAG <- 21
PFX  <- switch(SCEN, main = "attrib", pop = "attrib_pop", dis = "attrib_dis", u65 = "attrib_u65")
OLD  <- if (SCEN == "main") "attrib_summary.csv" else paste0(PFX, "_summary.csv")    # Original national table (attributed to the deaths of the same day)
EXPS <- c("E1", "E2", "E3", "E4", "E5")
NSIM <- 500          # ★ Use 50 to try the script. For the final run use 500-1000 (1000 doubles the time)
TEST_N <- 0          # ★ If larger than 0, only the first n areas are used (for a test run)
DISASTER <- list(c("1995-01-17", "1995-02-28"), c("2011-03-11", "2011-04-30"))
set.seed(20260101)

ad <- readRDS("area_deaths_daily.rds")[age_group == AGE, .(area_code, date, deaths)]
Tw <- readRDS("area_temp_daily.rds")

# Mean of the deaths of the days t to t+L (days with NA excluded). NA if there is no day with an observation in the window
fwd_mean <- function(y, L) {
  n <- length(y); ok <- !is.na(y); y0 <- ifelse(ok, y, 0)
  cs <- c(0, cumsum(y0)); cn <- c(0, cumsum(ok))
  i <- seq_len(n); j <- pmin(i + L, n)
  s <- cs[j + 1] - cs[i]; k <- cn[j + 1] - cn[i]
  ifelse(k > 0, s / k, NA_real_)
}

burden_one <- function(ex) {
  message("\n==== ", ex, " ====")
  col <- paste0(ex, "_", WT)
  res <- readRDS(sprintf("dlnm_stage1_%s_%s_%s%s.rds", ex, WT, AGE, TAG))
  res <- lapply(res, function(r) { names(r$pct) <- c("p01", "p025", "p975", "p99", "p50"); r })
  if (TEST_N > 0) res <- res[seq_len(min(TEST_N, length(res)))]
  coefs <- t(sapply(res, `[[`, "coef")); S <- lapply(res, `[[`, "vcov")
  mm <- mixmeta(coefs ~ 1, S = S, method = "reml")
  bl <- blup(mm, vcov = TRUE)

  out <- lapply(seq_along(res), function(i) {
    a <- names(res)[i]; r <- res[[i]]; b <- bl[[i]]$blup; V <- bl[[i]]$vcov
    d <- merge(ad[area_code == a, .(date, deaths)], Tw[area_code == a, .(date, temp = get(col))], by = "date")
    d <- d[!is.na(temp)]; setorder(d, date)
    d <- merge(data.table(date = seq(min(d$date), max(d$date), by = "day")), d, by = "date", all.x = TRUE)   # Fill the gaps in the dates with NA
    if (EXCLUDE_DISASTER) for (w in DISASTER) d[date >= as.Date(w[1]) & date <= as.Date(w[2]), deaths := NA_integer_]
    d[, fw := fwd_mean(deaths, LAG)]                       # Mean of the deaths from that day to LAG days ahead
    Dtot <- d[seq_len(.N) > LAG & !is.na(deaths), sum(deaths)]   # Denominator: the deaths used in the fit (as before)
    d <- d[-seq_len(LAG)]                                  # The first LAG days were not used in the fit, so they are not included as exposure days either (as before)
    d <- d[!is.na(temp) & !is.na(fw)]
    bs <- function(x) onebasis(x, fun = "ns", knots = r$knots, Boundary.knots = r$bound)
    grid <- seq(r$pct[["p01"]], r$pct[["p99"]], by = 0.1)
    mmt <- grid[which.min(bs(grid) %*% b)]
    X <- sweep(bs(d$temp), 2, bs(mmt)[1, ])
    cold <- d$temp < mmt; hot <- !cold
    ec <- d$temp <= r$pct[["p025"]]; eh <- d$temp >= r$pct[["p975"]]
    an <- (1 - exp(-drop(X %*% b))) * d$fw
    cs <- MASS::mvrnorm(NSIM, b, V)                         # NSIM x k
    AN <- (1 - exp(-(X %*% t(cs)))) * d$fw                   # days x NSIM
    list(row = data.table(area_code = a, exposure = ex, mmt = mmt, deaths = Dtot,
                          an_cold = sum(an[cold]), an_heat = sum(an[hot]),
                          an_xcold = sum(an[ec]), an_xheat = sum(an[eh])),
         sim = rbind(cold = colSums(AN * cold), heat = colSums(AN * hot), xcold = colSums(AN * ec), xheat = colSums(AN * eh)))
  })
  tab <- rbindlist(lapply(out, `[[`, "row"))
  tab[, `:=`(af_cold = 100 * an_cold / deaths, af_heat = 100 * an_heat / deaths,
             af_xcold = 100 * an_xcold / deaths, af_xheat = 100 * an_xheat / deaths)]
  fwrite(tab, sprintf("%s_area_%s_fwd.csv", PFX, ex))
  sim <- Reduce(`+`, lapply(out, `[[`, "sim"))               # 4 x NSIM (national)
  list(tab = tab, sim = sim)
}

R <- lapply(setNames(EXPS, EXPS), burden_one)

# ---------------- National totals (by exposure) ----------------
qs <- function(v) as.numeric(quantile(v, c(.025, .975)))
summ <- rbindlist(lapply(EXPS, function(ex) {
  tb <- R[[ex]]$tab; sm <- R[[ex]]$sim; D <- sum(tb$deaths)
  rbindlist(lapply(c("cold", "heat", "xcold", "xheat"), function(k) {
    est <- sum(tb[[paste0("an_", k)]]); ci <- qs(sm[k, ])
    data.table(exposure = ex, component = k, AN = est, AN_lo = ci[1], AN_hi = ci[2],
               AF_pct = 100 * est / D, AF_lo = 100 * ci[1] / D, AF_hi = 100 * ci[2] / D, deaths = D)
  }))
}))
summ <- rbind(summ, summ[component %in% c("cold", "heat"), .(component = "total", AN = sum(AN), AN_lo = NA_real_, AN_hi = NA_real_,
              AF_pct = sum(AF_pct), AF_lo = NA_real_, AF_hi = NA_real_, deaths = deaths[1]), by = exposure], use.names = TRUE)
fwrite(summ, paste0(PFX, "_summary_fwd.csv"))
cat("\n## National attributable deaths (AN) and attributable fraction (AF, %). The 95% intervals come from the simulation\n")
print(summ[component != "total", .(exposure, component, AN = round(AN), AN_lo = round(AN_lo), AN_hi = round(AN_hi),
                                  AF_pct = round(AF_pct, 2), AF_lo = round(AF_lo, 2), AF_hi = round(AF_hi, 2))][order(component, exposure)])

# ---------------- Change by step ----------------
PAIRS <- list(c("E1", "E2"), c("E2", "E3"), c("E3", "E4"), c("E4", "E5"), c("E1", "E3"), c("E1", "E5"))
cmp <- rbindlist(lapply(PAIRS, function(p) {
  a <- R[[p[1]]]$tab; b <- R[[p[2]]]$tab; m <- merge(a, b, by = "area_code", suffixes = c("_a", "_b"))
  rbindlist(lapply(c("cold", "heat"), function(k) {
    x <- m[[paste0("af_", k, "_a")]]; y <- m[[paste0("af_", k, "_b")]]; d <- y - x
    data.table(step = paste(p[2], "-", p[1]), component = k,
               AN_change = sum(m[[paste0("an_", k, "_b")]]) - sum(m[[paste0("an_", k, "_a")]]),
               AN_change_pct = 100 * (sum(m[[paste0("an_", k, "_b")]]) / sum(m[[paste0("an_", k, "_a")]]) - 1),
               AF_diff_mean_pp = mean(d), AF_diff_mean_abs_pp = mean(abs(d)), AF_diff_p95_abs_pp = as.numeric(quantile(abs(d), .95)),
               cor_AF = cor(x, y), areas_abs_diff_gt_1pp = sum(abs(d) > 1))
  }))
}))
fwrite(cmp, paste0(PFX, "_compare_steps_fwd.csv"))
cat("\n## Change when the exposure is changed (later exposure minus earlier exposure). AN_change is the change in national attributable deaths, AF is the attributable fraction of the areas (percentage points)\n")
print(cmp[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])


# ---------------- Difference from the original calculation (temperature of the day x deaths of the day) ----------------
if (file.exists(OLD)) {
  old <- fread(OLD)[component %in% c("cold", "heat", "xcold", "xheat"), .(exposure, component, AN_old = AN)]
  new <- summ[component %in% c("cold", "heat", "xcold", "xheat"), .(exposure, component, AN_fwd = AN)]
  dd <- merge(old, new, by = c("exposure", "component"))[, ratio_pct := round(100 * (AN_fwd / AN_old - 1), 2)]
  cat("\n## National attributable deaths: forward (new) and the original calculation attributed to the deaths of the same day (old)\n"); print(dd[order(component, exposure)])
}
