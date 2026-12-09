# Comparison of RR at absolute (the same) temperatures: read the exposure-response curves of E1-E5 at the same temperature in degrees Celsius
#
# Background: RR read at percentiles is invariant to a uniform shift of the temperature (a parallel shift caused by the exposure), so the
#       RR of E1-E5 come close. In studies that use fixed temperatures (e.g. "days above 30 C" or projections), however,
#       the difference between exposures translates directly into a difference in RR. Here that difference is quantified.
#
# Method: for each area, the temperatures (in degrees C) at the 1st (cold) and 99th (heat) percentile of E5 are taken as the fixed temperatures T_cold and T_heat.
#       The RR at these same temperatures is read from the BLUP curve of each exposure E1-E5 (referenced to the MMT of that exposure).
#       For comparison, the RR at the 1st and 99th percentile of each exposure itself (the same definition as Table 4 of the paper) is placed in the same table.
#
# Input: dlnm_stage1_<E1-E5>_death_<age group><TAG>.rds (output of dlnm_two_stage.R; coef, vcov, knots, bound and pct are used)
# Output: abs_rr_area.csv (by area), abs_rr_levels.csv (median by exposure), abs_rr_steps.csv (distribution of the differences between exposures; basis = absolute / percentile)
# Usage: in RStudio, set WORKDIR and Source the script. For results of a sub-period, first run TAG_OVERRIDE <- "_nodis_from2000", then Source.
#         From the command line: Rscript abs_temp_rr.R (main analysis: TAG = "_nodis"), Rscript abs_temp_rr.R _nodis_from2000 (the TAG is also appended to the output file names)
# Note: the second stage (mixmeta) is repeated for each exposure, with the same settings as dlnm_two_stage.R (REML, intercept only).
# ---- Preparation (everything needed is loaded here so that the script also runs after R is restarted with an empty workspace) ----
WORKDIR <- ""        # ★ Folder with the result files (dlnm_stage1_*.rds etc.). If empty, the current working directory. Example: "path/to/workdir"
if (nzchar(WORKDIR)) setwd(WORKDIR)
need <- c("data.table", "dlnm", "mixmeta")            # splines is part of base R
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
library(data.table); library(dlnm); library(splines); library(mixmeta)

args <- commandArgs(trailingOnly = TRUE)
AGE <- "65+"; WT <- "death"
TAG <- if (exists("TAG_OVERRIDE")) TAG_OVERRIDE else if (length(args) >= 1) args[1] else "_nodis"
EXPS <- c("E1", "E2", "E3", "E4", "E5")
REF  <- "E5"                                   # Exposure that defines the fixed temperatures (its 1st and 99th percentile)
PAIRS <- list(c("E1", "E2"), c("E2", "E3"), c("E3", "E4"), c("E4", "E5"), c("E1", "E3"), c("E1", "E5"))
PCT_NAMES <- c("p01", "p025", "p975", "p99", "p50")    # Same order as PTS in dlnm_two_stage.R

load_stage1 <- function(ex) {
  f <- sprintf("dlnm_stage1_%s_%s_%s%s.rds", ex, WT, AGE, TAG)
  stopifnot(file.exists(f))
  res <- readRDS(f)
  lapply(res, function(r) { names(r$pct) <- PCT_NAMES; r })
}
S1 <- lapply(setNames(EXPS, EXPS), load_stage1)
areas <- Reduce(intersect, lapply(S1, names))
cat("Number of areas:", length(areas), "(number per exposure:", paste(sapply(S1, length), collapse = ", "), ")\n")
if (length(areas) < max(sapply(S1, length))) message("!! The number of areas differs between exposures. Only the common areas are used")

rows <- lapply(EXPS, function(ex) {
  res <- S1[[ex]][areas]
  coefs <- t(sapply(res, `[[`, "coef")); S <- lapply(res, `[[`, "vcov")
  mm <- mixmeta(coefs ~ 1, S = S, method = "reml")
  bl <- blup(mm, vcov = TRUE)
  rbindlist(lapply(seq_along(areas), function(i) {
    r <- res[[i]]; b <- bl[[i]]$blup; V <- bl[[i]]$vcov
    bs <- function(x) suppressWarnings(onebasis(x, fun = "ns", knots = r$knots, Boundary.knots = r$bound))
    grid <- seq(r$pct[["p01"]], r$pct[["p99"]], by = 0.1)     # The MMT is searched within the 1st-99th percentile range (as in the main analysis)
    mmt <- grid[which.min(bs(grid) %*% b)]
    bm <- bs(mmt)[1, ]
    rr <- function(x) {                                        # x: vector of temperatures. Returns the log RR and its standard error
      dd <- sweep(bs(x), 2, bm)
      list(est = drop(dd %*% b), se = sqrt(diag(dd %*% V %*% t(dd))))
    }
    ref <- S1[[REF]][[areas[i]]]$pct
    ta  <- c(ref[["p01"]], ref[["p99"]])                       # Fixed temperatures (1st and 99th percentile of E5)
    tp  <- c(r$pct[["p01"]], r$pct[["p99"]])                   # 1st and 99th percentile of this exposure itself
    a <- rr(ta); p <- rr(tp)
    data.table(area_code = areas[i], exposure = ex, mmt = mmt,
               T_cold = ta[1], T_heat = ta[2], own_p01 = tp[1], own_p99 = tp[2],
               bound_lo = r$bound[1], bound_hi = r$bound[2],      # Lowest and highest temperature observed for this exposure (boundary knots of the spline)
               cold_absolute = a$est[1], cold_absolute_se = a$se[1], heat_absolute = a$est[2], heat_absolute_se = a$se[2],
               cold_percentile = p$est[1], cold_percentile_se = p$se[1], heat_percentile = p$est[2], heat_percentile_se = p$se[2])
  }))
})
AR <- rbindlist(rows)
fwrite(AR, sprintf("abs_rr_area%s.csv", TAG))

q <- function(x, p) as.numeric(quantile(x, p))

# ---- Level by exposure (median over areas) ----
lev <- AR[, .(MMT = median(mmt),
              cold_RR_absolute = exp(median(cold_absolute)), cold_RR_absolute_p10 = exp(q(cold_absolute, .1)), cold_RR_absolute_p90 = exp(q(cold_absolute, .9)),
              heat_RR_absolute = exp(median(heat_absolute)), heat_RR_absolute_p10 = exp(q(heat_absolute, .1)), heat_RR_absolute_p90 = exp(q(heat_absolute, .9)),
              cold_RR_percentile = exp(median(cold_percentile)), heat_RR_percentile = exp(median(heat_percentile)),
              median_own_p01 = median(own_p01), median_own_p99 = median(own_p99)), by = exposure]
cat("\n## RR by exposure (median over areas). absolute = RR at the temperatures of the 1st and 99th percentile of E5, percentile = at the 1st and 99th percentile of each exposure itself\n")
print(lev, digits = 4)
fwrite(lev, sprintf("abs_rr_levels%s.csv", TAG))

# ---- Check of extrapolation: number of areas in which the fixed temperature lies outside the observed range of the exposure ----
#   cold_below_own_p01 : the fixed cold temperature is below the 1st percentile of the exposure itself (inside the observed range, but at its edge)
#   cold_below_min     : the fixed cold temperature is below the lowest temperature observed for the exposure (extrapolation)
#   heat_above_own_p99 / heat_above_max : the same counts for the heat side
ex <- AR[, .(n_areas = .N,
             cold_below_own_p01 = sum(T_cold < own_p01), cold_below_min = sum(T_cold < bound_lo),
             heat_above_own_p99 = sum(T_heat > own_p99), heat_above_max = sum(T_heat > bound_hi)), by = exposure]
cat("\n## Number of areas in which the fixed temperature is outside the observed range of each exposure (should be 0 for E5)\n"); print(ex)
fwrite(ex, sprintf("abs_rr_extrap%s.csv", TAG))

# ---- Distribution of the differences between exposures (log RR of the later minus the earlier exposure) ----
cmp <- function(basis) rbindlist(lapply(PAIRS, function(p) {
  a <- AR[exposure == p[1]][order(area_code)]; b <- AR[exposure == p[2]][order(area_code)]
  stopifnot(identical(a$area_code, b$area_code))
  rbindlist(lapply(c("cold", "heat"), function(k) {
    x <- a[[paste0(k, "_", basis)]]; y <- b[[paste0(k, "_", basis)]]
    se <- a[[paste0(k, "_", basis, "_se")]]; d <- y - x
    data.table(basis = basis, step = paste(p[2], "-", p[1]), component = k,
               median = median(d), mean = mean(d), mean_abs = mean(abs(d)), p95_abs = q(abs(d), .95), max_abs = max(abs(d)),
               pct_RR_change_gt_10pct = 100 * mean(abs(d) > log(1.1)),   # Share of areas in which the RR changed by more than 10%
               pct_beyond_CI = 100 * mean(abs(d) > 1.96 * se),           # Share of areas in which the difference exceeded the half-width of the 95% confidence interval of the earlier exposure
               cor = cor(x, y))
  }))
}))
steps <- rbind(cmp("absolute"), cmp("percentile"))
cat("\n## Distribution of the differences between exposures (log RR). Compare absolute and percentile (the larger mean_abs, the more the exposure matters for the RR)\n")
print(steps[order(component, step, basis)], digits = 3)
fwrite(steps, sprintf("abs_rr_steps%s.csv", TAG))

# ---- Shift of the temperature itself (fixed temperature minus the temperature at the percentile of each exposure) ----
sh <- AR[, .(mean_shift_cold = mean(own_p01 - T_cold), mean_abs_shift_cold = mean(abs(own_p01 - T_cold)),
             mean_shift_heat = mean(own_p99 - T_heat), mean_abs_shift_heat = mean(abs(own_p99 - T_heat))), by = exposure]
cat("\n## Difference (deg C) between the temperature at the 1st and 99th percentile of each exposure and that of E5. Zero for E5\n"); print(sh, digits = 3)
cat("\nWritten: abs_rr_area", TAG, ".csv, abs_rr_levels", TAG, ".csv, abs_rr_steps", TAG, ".csv, abs_rr_extrap", TAG, ".csv\n", sep = "")
