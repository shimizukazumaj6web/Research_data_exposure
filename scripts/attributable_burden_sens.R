# Check whether the temperature-attributable deaths (cold and heat) change with the exposure (E1-E5)
# Input: dlnm_stage1_<exposure>_death_<age group><TAG>.rds (first stage; output of dlnm_two_stage.R), area_deaths_daily.rds, area_temp_daily.rds
# Method: the cumulative exposure-response curve (sum over lags 0-21 days) of the BLUP of each area is applied to the temperature of the day (backward perspective: the deaths of the day are attributed to past temperatures).
#       Attributable fraction AF_t = 1 - exp(-(basis(temperature_t) - basis(MMT)) %*% BLUP), attributable deaths AN_t = AF_t * deaths_t.
#       Cold = days with temperature below the MMT, heat = days above it. Extreme = temperature at or below the 2.5th / at or above the 97.5th percentile.
#       The confidence interval of the national total comes from NSIM draws of the BLUP of each area from a multivariate normal distribution, summed over areas (areas assumed independent; the uncertainty of the overall mean of the second stage is not included).
# Note: an approximation that applies the cumulative RR to the temperature of the day without using the lag distribution. It is the same approximation for all exposures, so it can be used for the comparison.
# Output: attrib_area_<exposure>.csv (by area), attrib_summary.csv (national, by exposure), attrib_compare_steps.csv (change by step)
library(data.table); library(dlnm); library(splines); library(mixmeta)

SCEN <- "dis"   # ★ "dis": earthquake periods included (ages 65+) / "u65": ages 0-64 (earthquake periods excluded). Run the two in turn
AGE  <- if (SCEN == "u65") "0-64" else "65+"
EXCLUDE_DISASTER <- (SCEN != "dis")
TAG  <- if (EXCLUDE_DISASTER) "_nodis" else ""
WT <- "death"; LAG <- 21; SFX <- paste0("_", SCEN)
EXPS <- c("E1", "E2", "E3", "E4", "E5")
NSIM <- 500          # ★ Use 50 to try the script. For the final run use 500-1000 (1000 doubles the time)
TEST_N <- 0          # ★ If larger than 0, only the first n areas are used (for a test run)
DISASTER <- list(c("1995-01-17", "1995-02-28"), c("2011-03-11", "2011-04-30"))
set.seed(20260101)

ad <- readRDS("area_deaths_daily.rds")[age_group == AGE, .(area_code, date, deaths)]
Tw <- readRDS("area_temp_daily.rds")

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
    if (EXCLUDE_DISASTER) for (w in DISASTER) d[date >= as.Date(w[1]) & date <= as.Date(w[2]), deaths := NA_integer_]
    d <- d[-seq_len(LAG)]                                  # The first LAG days were not used in the fit because the lagged temperatures are missing
    d <- d[!is.na(deaths)]
    bs <- function(x) onebasis(x, fun = "ns", knots = r$knots, Boundary.knots = r$bound)
    grid <- seq(r$pct[["p01"]], r$pct[["p99"]], by = 0.1)
    mmt <- grid[which.min(bs(grid) %*% b)]
    X <- sweep(bs(d$temp), 2, bs(mmt)[1, ])
    cold <- d$temp < mmt; hot <- !cold
    ec <- d$temp <= r$pct[["p025"]]; eh <- d$temp >= r$pct[["p975"]]
    an <- (1 - exp(-drop(X %*% b))) * d$deaths
    cs <- MASS::mvrnorm(NSIM, b, V)                         # NSIM x k
    AN <- (1 - exp(-(X %*% t(cs)))) * d$deaths              # days x NSIM
    list(row = data.table(area_code = a, exposure = ex, mmt = mmt, deaths = sum(d$deaths),
                          an_cold = sum(an[cold]), an_heat = sum(an[hot]),
                          an_xcold = sum(an[ec]), an_xheat = sum(an[eh])),
         sim = rbind(cold = colSums(AN * cold), heat = colSums(AN * hot), xcold = colSums(AN * ec), xheat = colSums(AN * eh)))
  })
  tab <- rbindlist(lapply(out, `[[`, "row"))
  tab[, `:=`(af_cold = 100 * an_cold / deaths, af_heat = 100 * an_heat / deaths,
             af_xcold = 100 * an_xcold / deaths, af_xheat = 100 * an_xheat / deaths)]
  fwrite(tab, sprintf("attrib%s_area_%s.csv", SFX, ex))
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
fwrite(summ, paste0("attrib", SFX, "_summary.csv"))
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
fwrite(cmp, paste0("attrib", SFX, "_compare_steps.csv"))
cat("\n## Change when the exposure is changed (later exposure minus earlier exposure). AN_change is the change in national attributable deaths, AF is the attributable fraction of the areas (percentage points)\n")
print(cmp[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
