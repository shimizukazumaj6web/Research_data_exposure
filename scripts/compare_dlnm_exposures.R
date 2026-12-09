# Compare the DLNM results by exposure (E1-E5)
#   1) Fit: Poisson log-likelihood by area (same days and same formula, so only the exposure differs)
#   2) Distribution of the differences in the RR by area (cold = 1st percentile, heat = 99th percentile) and in the MMT
# Input: output of dlnm_two_stage.R (dlnm_rr_*.csv, dlnm_stage1_*.rds). The first stage must be the version that contains ll (rerun with the newer version)
# Output: dlnm_compare_fit.csv, dlnm_compare_steps.csv, dlnm_compare_area.csv
# ---- Preparation (everything needed is loaded here so that the script also runs after R is restarted with an empty workspace) ----
WORKDIR <- ""        # ★ Folder with dlnm_rr_*.csv and dlnm_stage1_*.rds. If empty, the current working directory
if (nzchar(WORKDIR)) setwd(WORKDIR)
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
library(data.table)
AGE <- "65+"; WT <- "death"
TAG <- if (exists("TAG_OVERRIDE")) TAG_OVERRIDE else "_nodis"     # For results of a sub-period, first run TAG_OVERRIDE <- "_nodis_from2000"
OUT <- if (TAG == "_nodis") "" else TAG                            # The output file names of the main analysis are unchanged
EXPS <- c("E1", "E2", "E3", "E4", "E5")
PAIRS <- list(c("E1", "E2"), c("E2", "E3"), c("E3", "E4"), c("E4", "E5"), c("E1", "E3"), c("E1", "E5"))

# ---------------- RR and MMT by area ----------------
rr <- rbindlist(lapply(EXPS, function(e) {
  x <- fread(sprintf("dlnm_rr_%s_%s_%s%s.csv", e, WT, AGE, TAG), colClasses = list(character = "area_code"))
  x[, .(exposure = e, area_code, mmt, mmt_pct, mean_temp, deaths,
        cold = log(p01_rr), cold_se = (log(p01_hi) - log(p01_lo)) / 3.92,
        heat = log(p99_rr), heat_se = (log(p99_hi) - log(p99_lo)) / 3.92)]
}))
cat("\n## Median over areas by exposure (the RR is the median over areas)\n")
print(rr[, .(mmt = median(mmt), mmt_pct = median(mmt_pct), cold_RR = exp(median(cold)), heat_RR = exp(median(heat)),
             cold_RR_p10 = exp(quantile(cold, .1)), cold_RR_p90 = exp(quantile(cold, .9))), by = exposure])

# ---------------- Fit ----------------
fit <- rbindlist(lapply(EXPS, function(e) {
  r <- readRDS(sprintf("dlnm_stage1_%s_%s_%s%s.rds", e, WT, AGE, TAG))
  stopifnot(all(vapply(r, function(z) !is.null(z$ll), logical(1))))
  data.table(exposure = e, area_code = names(r), ll = sapply(r, `[[`, "ll"), dev = sapply(r, `[[`, "dev"),
             disp = sapply(r, `[[`, "disp"), k = sapply(r, `[[`, "k"), nobs = sapply(r, `[[`, "nobs"))
}))
# Check that the same number of days is compared (with different numbers, the log-likelihoods cannot be compared)
nb <- dcast(fit, area_code ~ exposure, value.var = "nobs")
bad <- nb[apply(nb[, ..EXPS], 1, function(z) length(unique(z)) > 1)]
if (nrow(bad)) {
  cat("\n!! Areas in which the number of days used in the fit differs between exposures:", nrow(bad), "areas\n")
  print(nb[, lapply(.SD, function(z) sum(z != max(z))), .SDcols = EXPS])      # For each exposure, the number of areas with fewer days than the maximum
  print(head(bad, 8))
  stop("Make the number of days the same (rebuild with make_area_daily.R, which interpolates missing temperatures, and redo the first stage of the exposures with a different number of days)")
}
fw <- dcast(fit, area_code ~ exposure, value.var = "ll")
fit_tab <- rbindlist(lapply(PAIRS, function(p) {
  d <- fw[[p[2]]] - fw[[p[1]]]                                             # If > 0, the later exposure fits better
  data.table(step = paste0(p[2], " - ", p[1]), total_dLL = sum(d), median_dLL = median(d),
             n_better = sum(d > 0), n_worse = sum(d < 0), pct_better = 100 * mean(d > 0))
}))
cat("\n## Difference in fit (log-likelihood. The later exposure is better the more positive the total and the larger n_better)\n"); print(fit_tab)
cat("\n## Total log-likelihood by exposure (larger is better)\n"); print(fit[, .(total_ll = sum(ll), total_dev = sum(dev)), by = exposure])
fwrite(fit_tab, sprintf("dlnm_compare_fit%s.csv", OUT))

# ---------------- Distribution of the differences by area ----------------
st <- function(d, ref_se = NULL) {
  c(median = median(d), mean = mean(d), mean_abs = mean(abs(d)), p95_abs = unname(quantile(abs(d), .95)),
    pct_beyond_CI = if (is.null(ref_se)) NA_real_ else 100 * mean(abs(d) > 1.96 * ref_se))
}
steps <- rbindlist(lapply(PAIRS, function(p) {
  x <- merge(rr[exposure == p[1]], rr[exposure == p[2]], by = "area_code", suffixes = c("_a", "_b"))
  rbindlist(list(
    data.table(step = paste0(p[2], " - ", p[1]), metric = "log RR cold", t(st(x$cold_b - x$cold_a, x$cold_se_a)), cor = cor(x$cold_a, x$cold_b)),
    data.table(step = paste0(p[2], " - ", p[1]), metric = "log RR heat", t(st(x$heat_b - x$heat_a, x$heat_se_a)), cor = cor(x$heat_a, x$heat_b)),
    data.table(step = paste0(p[2], " - ", p[1]), metric = "MMT (degC)",  t(st(x$mmt_b - x$mmt_a)),                 cor = cor(x$mmt_a, x$mmt_b))
  ))
}))
cat("\n## Distribution of the differences by area (pct_beyond_CI: % of areas in which the difference exceeded the half-width of the 95% confidence interval of the area itself)\n")
print(steps, digits = 3)
fwrite(steps, sprintf("dlnm_compare_steps%s.csv", OUT))

# Table by area (for maps and for checking the variation)
ar <- dcast(rr, area_code ~ exposure, value.var = c("cold", "heat", "mmt"))
ar <- merge(ar, fw, by = "area_code", suffixes = c("", "_ll"))
setnames(ar, c("E1", "E2", "E3", "E4", "E5"), paste0("ll_", c("E1", "E2", "E3", "E4", "E5")))
fwrite(ar, sprintf("dlnm_compare_area%s.csv", OUT))
cat("\nWritten: dlnm_compare_fit", OUT, ".csv, dlnm_compare_steps", OUT, ".csv, dlnm_compare_area", OUT, ".csv\n", sep = "")
