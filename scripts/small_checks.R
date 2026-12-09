# Checks to fill in the small \tbd items of the paper (combined into one script. The sections run independently from the top; if one fails, the next section still runs)
#   1. Number of stations (by year) and the discrepancy in the number of stations (799 / 957 / 1,020)
#   2. Table of the "difference in temperature by step" by area (area version of the table steps) and the names of the areas with large differences
#   3. Areas with the largest differences in RR, MMT and temperature between E1 and E3 (the \tbd of the result "where does it matter")
#   4. Number of deaths and width of the confidence interval of the areas with an extremely large RR of cold (1.8 or more)
#   5. Heterogeneity I2 (E1-E5). The value of E1 after the interpolation
# Files to place in the working directory (all are outputs of the earlier analyses):
#   muni_station_candidates_pop.csv, muni_to_area_2015.csv
#   area_temp_daily.rds, area_weights.csv
#   dlnm_compare_area.csv, dlnm_rr_E1..E5_death_65+_nodis.csv, dlnm_stage1_E1..E5_death_65+_nodis.rds
# Output: check_station_counts_by_year.csv, check_area_steps.csv, check_area_top_steps.csv,
#       check_E1_vs_E3_areas.csv, check_extreme_cold.csv, check_I2.csv
# NOTE: this script has not been run on the authors' machine in this form; if an error occurs, please report it.
library(data.table)
AGE <- "65+"; TAG <- "_nodis"; WT <- "death"; EXPS <- paste0("E", 1:5)
run <- function(title, expr) {
  cat("\n\n==================== ", title, " ====================\n", sep = "")
  tryCatch(expr, error = function(e) cat("!! This section failed:", conditionMessage(e), "\n"))
}

# Area names (area_code of the tables of deaths and temperature corresponds to either area_code_use or area_code of muni_to_area_2015.csv)
a2 <- fread("muni_to_area_2015.csv", encoding = "UTF-8", colClasses = list(character = c("code", "area_code", "area_code_use", "pref")))
nm <- unique(rbind(a2[, .(area_code = area_code_use, area_name = area_name_use, pref)],
                   a2[, .(area_code = area_code, area_name = area_name, pref)]))
nm <- nm[!is.na(area_code) & area_code != "" & !duplicated(area_code)]
name_of <- function(x) paste0(nm$area_name[match(x, nm$area_code)], "(", nm$pref[match(x, nm$area_code)], ")")

# ================= 1. Number of stations =================
run("1. Number of stations (by year)", {
  cand <- fread("muni_station_candidates_pop.csv", encoding = "UTF-8", colClasses = list(character = c("code", "station_id")))
  st <- unique(cand[, .(kind, station_id, start, end)])
  st[, start := as.Date(as.character(start), "%Y%m%d")]
  st[, end := as.Date(ifelse(is.na(end), "20991231", as.character(end)), "%Y%m%d")]
  cat("Stations in the candidate table (type x number):", nrow(st), "  AMeDAS", st[kind == "amedas", .N], "  manned", st[kind == "kansho", .N], "\n")
  cat("(records with different position, altitude or period may be on separate rows. Here they are counted by type x number x period)\n")
  cat("Stations counted by type x number only:", uniqueN(st[, .(kind, station_id)]), "\n")
  yrs <- 1976:2015
  by_year <- rbindlist(lapply(yrs, function(y) {
    a <- as.Date(sprintf("%d-01-01", y)); b <- as.Date(sprintf("%d-12-31", y))
    s <- st[start <= b & end >= a]
    data.table(year = y, amedas = uniqueN(s[kind == "amedas", station_id]), kansho = uniqueN(s[kind == "kansho", station_id]))
  }))
  by_year[, total := amedas + kansho]
  print(by_year[year %in% c(1976, 1980, 1985, 1990, 1995, 2000, 2005, 2010, 2015)])
  fwrite(by_year, "check_station_counts_by_year.csv")
  cat("\n-> To see the discrepancy between the 1,020 stations of the paper and the 799 stations (957 series) of the LOO, compare the numbers above with the lines 'Stations: ...' and 'Records: ..., series: ...' printed by loo_validation.R.\n")
})

# ================= 2. Difference in temperature by step, by area =================
Tw <- NULL
run("2. Table by area (area version of the table steps)", {
  Tw <<- readRDS("area_temp_daily.rds"); setDT(Tw); Tw[, area_code := as.character(area_code)]
  STEPS <- list(c("E1", "E2"), c("E2", "E3"), c("E3", "E4"), c("E4", "E5"), c("E1", "E3"), c("E1", "E5"))
  one <- function(p, wt = "death") {
    a <- paste0(p[1], "_", wt); b <- paste0(p[2], "_", wt)
    d <- Tw[[b]] - Tw[[a]]
    data.table(step = paste0(p[2], " - ", p[1]), weight = wt, area_days = sum(!is.na(d)), mean = mean(d, na.rm = TRUE), SD = sd(d, na.rm = TRUE),
               mean_abs = mean(abs(d), na.rm = TRUE), p95_abs = unname(quantile(abs(d), .95, na.rm = TRUE)),
               pct_abs_gt1 = 100 * mean(abs(d) > 1, na.rm = TRUE))
  }
  tab <- rbindlist(lapply(STEPS, one))
  cat("## Later exposure minus earlier exposure over area x day (344 areas x days) (deg C. Area temperature with death weights)\n"); print(tab[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
  fwrite(tab, "check_area_steps.csv")
  # By area
  per <- rbindlist(lapply(STEPS, function(p) {
    a <- paste0(p[1], "_death"); b <- paste0(p[2], "_death")
    Tw[, .(mean_diff = mean(get(b) - get(a), na.rm = TRUE), rms = sqrt(mean((get(b) - get(a))^2, na.rm = TRUE))), by = area_code][, step := paste0(p[2], " - ", p[1])]
  }))
  per[, area_name := name_of(area_code)]
  cat("\n## Distribution of the mean difference (mean_diff) by area (deg C) and number of areas whose name could not be found\n")
  print(per[, .(areas = .N, median = round(median(mean_diff), 2), p05 = round(quantile(mean_diff, .05), 2), p95 = round(quantile(mean_diff, .95), 2),
                min = round(min(mean_diff), 2), max = round(max(mean_diff), 2), name_missing = sum(grepl("^NA", area_name))), by = step])
  top <- per[, {
    o1 <- order(-abs(mean_diff))[1:5]; o2 <- order(-rms)[1:5]
    rbind(data.table(by = "mean_diff", area_code = area_code[o1], area_name = area_name[o1], mean_diff = mean_diff[o1], rms = rms[o1]),
          data.table(by = "rms", area_code = area_code[o2], area_name = area_name[o2], mean_diff = mean_diff[o2], rms = rms[o2]))
  }, by = step]
  cat("\n## The 5 areas with the largest difference for each step (mean_diff: in descending order of the absolute mean difference / rms: in descending order of the RMS of the daily differences)\n")
  print(top[, `:=`(mean_diff = round(mean_diff, 2), rms = round(rms, 2))], nrows = 200)
  fwrite(top, "check_area_top_steps.csv")
  fwrite(per, "check_area_per_step.csv")
})

# ================= 3. Areas that differ most between E1 and E3 =================
run("3. Areas in which the RR and the MMT differ most between E1 and E3 (and E5)", {
  ar <- fread("dlnm_compare_area.csv", colClasses = list(character = "area_code"))
  dea <- fread(sprintf("dlnm_rr_E5_%s_%s%s.csv", WT, AGE, TAG), colClasses = list(character = "area_code"))[, .(area_code, deaths, mean_temp)]
  x <- merge(ar, dea, by = "area_code")
  x[, `:=`(d_cold = cold_E3 - cold_E1, d_heat = heat_E3 - heat_E1, d_mmt = mmt_E3 - mmt_E1, area_name = name_of(area_code))]
  x[, `:=`(RRcold_E1 = exp(cold_E1), RRcold_E3 = exp(cold_E3), RRheat_E1 = exp(heat_E1), RRheat_E3 = exp(heat_E3))]
  if (!is.null(Tw)) {
    r <- Tw[, .(rms_E1_E3_C = sqrt(mean((E3_death - E1_death)^2, na.rm = TRUE)), mean_E3_minus_E1_C = mean(E3_death - E1_death, na.rm = TRUE)), by = area_code]
    x <- merge(x, r, by = "area_code", all.x = TRUE)
  }
  cat("## 10 areas with the largest difference in the RR of cold (log, E3 - E1)\n")
  print(x[order(-abs(d_cold))][1:10, .(area_name, deaths, RRcold_E1 = round(RRcold_E1, 2), RRcold_E3 = round(RRcold_E3, 2), d_cold = round(d_cold, 3), mmt_E1 = round(mmt_E1, 1), mmt_E3 = round(mmt_E3, 1),
                                         rms_E1_E3_C = if (!is.null(Tw)) round(rms_E1_E3_C, 2))])
  cat("\n## 10 areas with the largest difference in the RR of heat (log, E3 - E1)\n")
  print(x[order(-abs(d_heat))][1:10, .(area_name, deaths, RRheat_E1 = round(RRheat_E1, 2), RRheat_E3 = round(RRheat_E3, 2), d_heat = round(d_heat, 3))])
  cat("\n## 10 areas with the largest difference in the MMT (E3 - E1, deg C)\n")
  print(x[order(-abs(d_mmt))][1:10, .(area_name, deaths, mmt_E1 = round(mmt_E1, 1), mmt_E3 = round(mmt_E3, 1), d_mmt = round(d_mmt, 1))])
  if (!is.null(Tw)) cat("\nRank correlation between the RMS of the difference in temperature (E3 - E1) and the absolute difference in the RR of cold:", round(cor(x$rms_E1_E3_C, abs(x$d_cold), method = "spearman", use = "complete.obs"), 2), "\n")
  fwrite(x, "check_E1_vs_E3_areas.csv")
})

# ================= 4. Areas with an extreme RR of cold =================
run("4. Areas with an RR of cold of 1.8 or more", {
  rr <- rbindlist(lapply(EXPS, function(e) {
    z <- fread(sprintf("dlnm_rr_%s_%s_%s%s.csv", e, WT, AGE, TAG), colClasses = list(character = "area_code"))
    z[, .(exposure = e, area_code, deaths, mean_temp, rr = p01_rr, lo = p01_lo, hi = p01_hi, ci_ratio = p01_hi / p01_lo)]
  }))
  rr[, deaths_per_day := deaths / (40 * 365.25)]
  cat("## Number of areas with an RR of cold >= 1.8, by exposure (of all 344 areas)\n"); print(rr[, .(areas = .N, n_ge_1.8 = sum(rr >= 1.8), n_ge_2 = sum(rr >= 2), max_rr = round(max(rr), 2)), by = exposure])
  cat("\n## All areas compared with the areas with an RR >= 1.8 (E5)\n")
  e5 <- rr[exposure == "E5"]
  print(e5[, .(group = ifelse(rr >= 1.8, "RR>=1.8", "RR<1.8"), deaths, deaths_per_day, ci_ratio)][, .(areas = .N, median_deaths = round(median(deaths)), median_deaths_per_day = round(median(deaths_per_day), 2),
        median_ci_ratio = round(median(ci_ratio), 2)), by = group])
  cat("\n## Rank correlation between the number of deaths and the width of the confidence interval (hi/lo) over all areas (E5):", round(cor(e5$deaths, e5$ci_ratio, method = "spearman"), 2), "\n")
  ex <- e5[rr >= 1.8][order(-rr)]; ex[, area_name := name_of(area_code)]
  cat("\n## Areas with an RR of cold >= 1.8 in E5 (deaths, deaths per day, RR and 95% confidence interval)\n")
  print(ex[, .(area_name, deaths, deaths_per_day = round(deaths_per_day, 2), RR = round(rr, 2), lo = round(lo, 2), hi = round(hi, 2), ci_ratio = round(ci_ratio, 2))])
  cat("\n## Are these areas also extreme with the other exposures? (RR of the same areas)\n")
  w <- dcast(rr[area_code %in% ex$area_code], area_code ~ exposure, value.var = "rr"); w[, area_name := name_of(area_code)]
  print(w[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
  fwrite(rr, "check_extreme_cold.csv")
})

# ================= 5. Heterogeneity I2 =================
run("5. Heterogeneity I2 (E1-E5)", {
  library(mixmeta)
  out <- rbindlist(lapply(EXPS, function(e) {
    r <- readRDS(sprintf("dlnm_stage1_%s_%s_%s%s.rds", e, WT, AGE, TAG))
    r <- r[vapply(r, function(z) isTRUE(z$ok), logical(1))]
    coefs <- t(sapply(r, `[[`, "coef")); S <- lapply(r, `[[`, "vcov")
    mm <- mixmeta(coefs ~ 1, S = S, method = "reml")
    s <- summary(mm)
    data.table(exposure = e, areas = length(r), I2_pct = round(s$i2stat[1], 1), Q = round(s$qstat$Q[1], 1), df = s$qstat$df[1], p = signif(s$qstat$pvalue[1], 2))
  }))
  print(out); fwrite(out, "check_I2.csv")
  cat("\nThe paper states I2 of E2-E5 as 32.4 / 32.2 / 32.1 / 32.3 %. If the E2-E5 above are the same, the value of E1 can be entered in the paper as it is.\n")
})
cat("\n\nDone. Output: check_*.csv\n")
