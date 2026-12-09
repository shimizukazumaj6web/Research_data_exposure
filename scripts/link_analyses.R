# Two analyses that link the validation of the temperature (LOO) with the death data
#   A. By class of the size of the altitude correction (E5 - E4), the share of deaths and of the population
#        -> "The altitude correction improves the accuracy where the altitude difference is 100 m or more. How many deaths are there at such sites?"
#   B. Place the "change in exposure" and the "change in fit (log-likelihood)" of each area side by side (one figure)
#        -> "Does the fit change more in the areas where the temperature changes more?"
# Files to place in the working directory (all are outputs of the earlier analyses):
#   temp_muni_daily_E4.rds, temp_muni_daily_E5.rds   (columns: code, date, temp)
#   area_weights.csv                                   (output of make_area_daily.R. Columns: code, area_code, pop_2015, n_deaths, w_pop, w_death)
#   area_temp_daily.rds                                (output of make_area_daily.R. Columns: area_code, date, E1_death ... E5_death)
#   dlnm_compare_area.csv                              (output of compare_dlnm_exposures.R. Includes the columns ll_E1 ... ll_E5)
#   dlnm_rr_E5_death_65+_nodis.csv                     (the number of deaths, deaths, is used)
# Output: share_deaths_by_dz.csv, area_dz.csv, exposure_vs_fit.csv, fig_exposure/exposure_vs_fit.png
# NOTE: this script has not been run on the authors' machine in this form; if an error occurs, please report it.
library(data.table); library(ggplot2)
LAPSE <- 0.0065
AGE <- "65+"; TAG <- "_nodis"

# ================= A. Size of the altitude correction x deaths =================
e4 <- readRDS("temp_muni_daily_E4.rds")[, .(code = as.character(code), date = as.Date(date), t4 = temp)]
e5 <- readRDS("temp_muni_daily_E5.rds")[, .(code = as.character(code), date = as.Date(date), t5 = temp)]
x  <- merge(e4, e5, by = c("code", "date"))
cr <- x[!is.na(t4) & !is.na(t5), .(corr = mean(t5 - t4)), by = code]          # Mean correction (deg C). E5 = E4 - 0.0065 * (altitude of the municipality - altitude of the station)
cr[, dz := -corr / LAPSE]                                                       # Altitude of the municipality (population centroid) minus altitude of the station (m)
rm(e4, e5, x); gc()
w <- fread("area_weights.csv", colClasses = list(character = c("code", "area_code")))
m <- merge(w, cr, by = "code", all.x = TRUE)
cat("\nMunicipalities without an altitude correction:", m[is.na(dz), .N], "(deaths", round(m[is.na(dz), sum(n_deaths)]), ")\n")
m <- m[!is.na(dz)]
m[, cls := cut(abs(dz), c(0, 50, 100, 200, 400, Inf), right = FALSE, labels = c("<50", "50-100", "100-200", "200-400", ">=400"))]
tab <- m[, .(municipalities = .N, deaths = sum(n_deaths), pop = sum(pop_2015), mean_abs_corr_C = mean(abs(corr))), by = cls][order(cls)]
tab[, `:=`(pct_municipalities = 100 * municipalities / sum(municipalities), pct_deaths = 100 * deaths / sum(deaths), pct_pop = 100 * pop / sum(pop))]
cat("\n## Number of municipalities and share (%) of deaths and of the population by class of the altitude difference between the municipality (population centroid) and the station\n")
print(tab[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
cat("\nMunicipalities with an altitude difference of 100 m or more: number of municipalities", round(tab[cls %in% c("100-200", "200-400", ">=400"), sum(pct_municipalities)], 1), "%, deaths",
    round(tab[cls %in% c("100-200", "200-400", ">=400"), sum(pct_deaths)], 1), "%, population", round(tab[cls %in% c("100-200", "200-400", ">=400"), sum(pct_pop)], 1), "%\n")
fwrite(tab, "share_deaths_by_dz.csv")

# By area: size of the altitude correction weighted by deaths, and share of the deaths of municipalities with an altitude difference of 100 m or more
adz <- m[, .(mean_abs_corr_C = weighted.mean(abs(corr), n_deaths + 1e-9), pct_deaths_dz100 = 100 * sum(n_deaths[abs(dz) >= 100]) / sum(n_deaths)), by = area_code]
fwrite(adz, "area_dz.csv")
cat("\n## Distribution over areas of the size (deg C) of the altitude correction weighted by deaths\n"); print(summary(adz$mean_abs_corr_C))
cat("Areas in which the deaths of municipalities with an altitude difference of 100 m or more exceed 20% of the deaths of the area:", adz[pct_deaths_dz100 > 20, .N], "/", nrow(adz), "\n")

# ================= B. Change in exposure x change in fit =================
Tw <- readRDS("area_temp_daily.rds"); setDT(Tw); Tw[, area_code := as.character(area_code)]
ar <- fread("dlnm_compare_area.csv", colClasses = list(character = "area_code"))
dea <- fread(sprintf("dlnm_rr_E5_death_%s%s.csv", AGE, TAG), colClasses = list(character = "area_code"))[, .(area_code, deaths)]
STEPS <- list(c("E1", "E2"), c("E2", "E3"), c("E3", "E4"), c("E4", "E5"))
res <- rbindlist(lapply(STEPS, function(p) {
  a <- paste0(p[1], "_death"); b <- paste0(p[2], "_death")
  d <- Tw[, .(rms = sqrt(mean((get(b) - get(a))^2, na.rm = TRUE)), bias = mean(get(b) - get(a), na.rm = TRUE)), by = area_code]
  d[, dLL := ar[[paste0("ll_", p[2])]][match(area_code, ar$area_code)] - ar[[paste0("ll_", p[1])]][match(area_code, ar$area_code)]]
  d[, deaths := dea$deaths[match(area_code, dea$area_code)]]
  d[, `:=`(dLL_per1000 = 1000 * dLL / deaths, step = paste(p[1], "->", p[2]))]
  d
}))
res[, step := factor(step, levels = unique(step))]
fwrite(res, "exposure_vs_fit.csv")
cat("\n## Rank correlation by area between the daily difference in temperature (RMS, deg C) and the change in log-likelihood (per 1,000 deaths)\n")
print(res[, .(areas = .N, median_rms_C = round(median(rms), 3), median_dLL_per1000 = round(median(dLL_per1000), 3),
              pct_better = round(100 * mean(dLL > 0), 1), spearman = round(cor(rms, dLL_per1000, method = "spearman", use = "complete.obs"), 2)), by = step])

dir.create("fig_exposure", showWarnings = FALSE)
g <- ggplot(res, aes(rms, dLL_per1000)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_point(size = 1, alpha = 0.6, colour = "#2a5a8a") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#c0392b", linewidth = 0.6) +
  facet_wrap(~ step, scales = "free_x", nrow = 1) +
  labs(x = "Daily difference in area temperature between the two exposures (RMS, °C)",
       y = "Change in log-likelihood\n(per 1,000 deaths)") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.background = element_blank())
ggsave("fig_exposure/exposure_vs_fit.png", g, width = 7.5, height = 2.6, dpi = 300)
cat("\nWritten: share_deaths_by_dz.csv, area_dz.csv, exposure_vs_fit.csv, fig_exposure/exposure_vs_fit.png\n")
