# Compare the difference in fit (delta log L) after dividing it by the overdispersion parameter phi (quasi-AIC: the idea of the QAIC)
#
# Background: the total of the Poisson log-likelihood is easily dominated by areas with many deaths and a large overdispersion (e.g. metropolitan areas, or areas with outliers such as Kamaishi).
#       In a quasi-Poisson model, the difference in log-likelihood divided by phi (delta log L / phi) is a quantity that allows the areas to be compared on the same scale.
#       phi differs between areas, so the contribution of areas with a large phi becomes smaller.
# Method: by default, phi_i of area i is "the mean of phi of the five exposures" (a common scale for the exposures). As a sensitivity analysis, phi by exposure (phi of the later exposure) is also given.
#       Difference in QAIC = -2 * delta log L / phi_i + 2 * delta k (k is the same, so effectively -2 delta log L / phi_i). If negative, the later exposure fits better.
# Input: dlnm_stage1_<E1-E5>_death_<age group><TAG>.rds (ll, disp, k and nobs are used)
# Output: phi_fit_steps<TAG>.csv (total, median and share by interval), phi_fit_area<TAG>.csv (by area), phi_fit_top<TAG>.csv (areas that contributed most to the total)
# Usage: in RStudio, set WORKDIR and Source. For results of a sub-period, first run TAG_OVERRIDE <- "_nodis_from2000", then Source.

# ---- Preparation (everything needed is loaded here so that the script also runs after R is restarted with an empty workspace) ----
WORKDIR <- ""        # ★ Folder with dlnm_stage1_*.rds. If empty, the current working directory
if (nzchar(WORKDIR)) setwd(WORKDIR)
if (!requireNamespace("data.table", quietly = TRUE)) install.packages("data.table")
library(data.table)

args <- commandArgs(trailingOnly = TRUE)
AGE <- "65+"; WT <- "death"
TAG <- if (exists("TAG_OVERRIDE")) TAG_OVERRIDE else if (length(args) >= 1) args[1] else "_nodis"
EXPS <- c("E1", "E2", "E3", "E4", "E5")
PAIRS <- list(c("E1", "E2"), c("E2", "E3"), c("E3", "E4"), c("E4", "E5"), c("E1", "E3"), c("E1", "E5"))

fit <- rbindlist(lapply(EXPS, function(e) {
  r <- readRDS(sprintf("dlnm_stage1_%s_%s_%s%s.rds", e, WT, AGE, TAG))
  stopifnot(all(vapply(r, function(z) !is.null(z$ll), logical(1))))
  data.table(exposure = e, area_code = names(r), ll = sapply(r, `[[`, "ll"), disp = sapply(r, `[[`, "disp"),
             k = sapply(r, `[[`, "k"), nobs = sapply(r, `[[`, "nobs"), deaths = sapply(r, `[[`, "deaths"))
}))
nb <- dcast(fit, area_code ~ exposure, value.var = "nobs")
if (any(apply(nb[, ..EXPS], 1, function(z) length(unique(z)) > 1 || anyNA(z)))) stop("There are areas in which the number of days used in the fit differs between exposures. Check with compare_dlnm_exposures.R")
LL <- dcast(fit, area_code ~ exposure, value.var = "ll")
PH <- dcast(fit, area_code ~ exposure, value.var = "disp")
KK <- dcast(fit, area_code ~ exposure, value.var = "k")
DT <- fit[exposure == "E5", .(area_code, deaths)]
areas <- LL$area_code; stopifnot(identical(areas, PH$area_code), identical(areas, KK$area_code))
phi_common <- rowMeans(as.matrix(PH[, ..EXPS]))                      # Common phi by area
cat("Distribution of phi (common value of the areas): median", round(median(phi_common), 2), " / P90", round(quantile(phi_common, .9), 2), " / maximum", round(max(phi_common), 2), "\n")

q <- function(x, p) as.numeric(quantile(x, p))
one <- function(p, scale) {                                           # scale: "raw" / "common" / "own"
  a <- LL[[p[1]]]; b <- LL[[p[2]]]; d <- b - a
  phi <- switch(scale, raw = rep(1, length(d)), common = phi_common, own = PH[[p[2]]])
  ds <- d / phi
  dk <- KK[[p[2]]] - KK[[p[1]]]
  dq <- -2 * ds + 2 * dk                                               # Difference in QAIC (negative = the later exposure is better)
  top <- order(-abs(ds))[1:5]
  list(row = data.table(step = paste0(p[2], " - ", p[1]), scale = scale,
                        total_dLL = sum(ds), median_dLL = median(ds), p25 = q(ds, .25), p75 = q(ds, .75),
                        n_better = sum(ds > 0), n_worse = sum(ds < 0), pct_better = 100 * mean(ds > 0),
                        sign_test_p = binom.test(sum(ds > 0), sum(ds != 0), 0.5)$p.value,        # Sign test of whether half of the areas improve
                        wilcoxon_p = suppressWarnings(wilcox.test(ds)$p.value),
                        top5_share_of_abs_total = 100 * sum(abs(ds)[top]) / sum(abs(ds)),       # Share (%) of the five areas with the largest contribution in the total of the absolute values
                        total_dQAIC = sum(dq)),
       area = data.table(area_code = areas, step = paste0(p[2], " - ", p[1]), scale = scale, dLL_scaled = ds, phi = phi, dQAIC = dq))
}
res <- lapply(c("raw", "common", "own"), function(sc) lapply(PAIRS, one, scale = sc))
steps <- rbindlist(lapply(unlist(res, recursive = FALSE), `[[`, "row"))
area  <- rbindlist(lapply(unlist(res, recursive = FALSE), `[[`, "area"))

cat("\n## Difference in fit (positive = the later exposure is better). raw = not divided by phi (as before), common = divided by the common phi, own = divided by phi of the later exposure\n")
print(steps[, .(step, scale, total_dLL = round(total_dLL, 1), median_dLL = round(median_dLL, 2), pct_better = round(pct_better, 1),
                sign_test_p = signif(sign_test_p, 2), top5_share = round(top5_share_of_abs_total, 1))], nrows = 100)
cat("\n## Total by exposure (log-likelihood divided by phi. Larger is better)\n")
print(rbindlist(lapply(EXPS, function(e) data.table(exposure = e, total_ll_raw = sum(LL[[e]]), total_ll_scaled = sum(LL[[e]] / phi_common)))))

# Areas that contributed most to the total (comparison of the former raw and the phi-corrected values)
top <- area[step == "E4 - E3" & scale %in% c("raw", "common")][, .(area_code, scale, dLL_scaled)]
top <- dcast(top, area_code ~ scale, value.var = "dLL_scaled")
top <- merge(top, DT, by = "area_code")
top <- top[order(-abs(raw))][1:10]
cat("\n## Areas that contributed most to the difference E3 -> E4 (top 10. raw = as before, common = phi-corrected)\n"); print(top)
fwrite(steps, sprintf("phi_fit_steps%s.csv", TAG)); fwrite(area, sprintf("phi_fit_area%s.csv", TAG)); fwrite(top, sprintf("phi_fit_top%s.csv", TAG))
cat("\nWritten: phi_fit_steps", TAG, ".csv, phi_fit_area", TAG, ".csv, phi_fit_top", TAG, ".csv\n", sep = "")
