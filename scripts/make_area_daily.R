# Build the deaths and the temperature (E1-E5) by secondary medical area (344 areas) x day
#
# Input (place in the working directory):
#   deaths_by_oldcode_day_age.csv   output of check_deaths.R (deaths by old municipality code x day x age group. Cancer already excluded)
#   old_code_to_area2015.csv        old municipality code -> secondary medical area of 2015
#   muni_to_area_2015.csv           municipality of 2015 -> secondary medical area
#   muni_pop_centroid.csv           population of the municipalities (2015)
#   temp_muni_daily_E1.rds ... E5   temperature by municipality x day
#       E1 = temp_muni_daily_E1.rds (saved when compare_exposures.R is run)
#       E2 = temp_muni_daily_K1.rds, E3 = temp_muni_daily_K3.rds, E4 = ..._E4.rds, E5 = ..._E5.rds
# Output:
#   area_deaths_daily.rds   deaths by area_code x date x age_group (days with 0 deaths included)
#   area_temp_daily.rds     temperature by area_code x date. Columns E1_pop, E1_death, ..., E5_pop, E5_death
#   area_weights.csv        weights of the municipalities (population / deaths)
#
# Temperature of the municipalities -> temperature of the area: weighted mean. Two kinds of weights (a municipality with a missing value is left out only for that day and the weights are recomputed)
#   pop   : population of 2015 (fixed)
#   death : deaths over the whole period (by municipality)
library(data.table)

DEATH_CSV  <- "deaths_by_oldcode_day_age.csv"
WEIGHT_AGE <- NULL                       # ★ Age group used for the death weights. NULL = all ages. Example: "65+"
EXPOSURES  <- c(E1 = "temp_muni_daily_E1.rds", E2 = "temp_muni_daily_K1.rds", E3 = "temp_muni_daily_K3.rds",
                E4 = "temp_muni_daily_E4.rds", E5 = "temp_muni_daily_E5.rds")
DATES <- seq(as.Date("1976-01-01"), as.Date("2015-12-31"), by = "day")
DATES <- DATES[format(DATES, "%m-%d") != "02-29"]

muni <- fread("muni_to_area_2015.csv", colClasses = "character", encoding = "UTF-8")[, .(code, area_code)]
pop  <- fread("muni_pop_centroid.csv", select = c("code", "pop_2015"), colClasses = list(character = "code"))
pop[is.na(pop_2015), pop_2015 := 0]
map  <- fread("old_code_to_area2015.csv", colClasses = "character", encoding = "UTF-8")
stopifnot(muni[, uniqueN(area_code)] == 344)

# ================= 1. Deaths: old code -> area =================
dd <- fread(DEATH_CSV, colClasses = list(character = "old_code"))
dd[, date := as.Date(date)]
dd <- merge(dd, map[, .(old_code, unit_code, area_code = area_code_2015)], by = "old_code", all.x = TRUE)
cat("\n## Deaths with old codes that are not in the correspondence table:", dd[is.na(unit_code), sum(deaths)], "\n")
cat("## Deaths for which the area cannot be determined (should be only the city-level codes of Kawasaki. Should be 0):", dd[is.na(area_code), sum(deaths)], "\n")
dd <- dd[!is.na(area_code)]

ag <- sort(unique(dd$age_group))
grid <- CJ(area_code = sort(unique(muni$area_code)), date = DATES, age_group = ag)
ad <- dd[, .(deaths = sum(deaths)), by = .(area_code, date, age_group)]
ad <- merge(grid, ad, by = c("area_code", "date", "age_group"), all.x = TRUE)
ad[is.na(deaths), deaths := 0L]
cat("\n## Number of areas:", uniqueN(ad$area_code), " / days:", length(DATES), " / age group:", paste(ag, collapse = ", "), "\n")
cat("## Total deaths: input", format(sum(dd$deaths), big.mark = ","), " / area x day", format(sum(ad$deaths), big.mark = ","), "\n")
cat("## Mean deaths per day by area x age group (median / minimum / maximum):\n")
print(ad[, .(m = mean(deaths)), by = .(area_code, age_group)][, .(median = median(m), min = min(m), max = max(m)), by = age_group])
saveRDS(ad, "area_deaths_daily.rds")

# ================= 2. Weights of the municipalities =================
# Deaths are collected to the municipalities of 2015 (unit_code). Deaths with city-level codes (e.g. Sapporo) are distributed to the wards in proportion to the population.
du <- dd[if (is.null(WEIGHT_AGE)) TRUE else age_group %in% WEIGHT_AGE, .(n = sum(deaths)), by = unit_code]
city_units <- setdiff(unique(map$unit_code), muni$code)             # Cities that are not divided into wards (Sapporo, Sendai, ...)
cat("\n## City-level codes distributed to the wards:", paste(city_units, collapse = " "), "\n")
wards_of <- function(C) {
  p <- substr(C, 1, 2)
  nxt <- min(c(city_units[substr(city_units, 1, 2) == p & city_units > C], "99999"))
  muni$code[substr(muni$code, 1, 2) == p & muni$code > C & as.integer(muni$code) %% 1000 < 200 & muni$code < nxt]
}
alloc <- rbindlist(lapply(city_units, function(C) {
  n <- du[unit_code == C, sum(n)]
  w <- wards_of(C)
  if (!length(w) || n == 0) return(NULL)
  p <- pop[match(w, code), pop_2015]; p <- if (sum(p) > 0) p / sum(p) else rep(1 / length(w), length(w))
  data.table(unit_code = w, n = n * p)
}))
du <- rbind(du[unit_code %in% muni$code], alloc)[, .(n = sum(n)), by = unit_code]
cat("## Number of wards to which the deaths of the city-level codes were distributed:", nrow(alloc), "\n")

w <- merge(muni, pop, by = "code", all.x = TRUE)
w <- merge(w, du, by.x = "code", by.y = "unit_code", all.x = TRUE)
w[is.na(n), n := 0]
w[, `:=`(w_pop = pop_2015 / sum(pop_2015), w_death = n / sum(n)), by = area_code]
# If the population (deaths) of an area is 0, the municipalities get equal weights
w[is.na(w_pop),   w_pop   := 1 / .N, by = area_code]
w[is.na(w_death), w_death := w_pop,  by = area_code]
cat("## Areas in which the weights do not sum to 1 (should be 0):",
    w[, .(a = sum(w_pop), b = sum(w_death)), by = area_code][abs(a - 1) > 1e-9 | abs(b - 1) > 1e-9, .N], "\n")
cat("## Areas in which the death weights were replaced with population weights (no deaths. Preferably 0):", w[, .(z = sum(n) == 0), by = area_code][z == TRUE, .N], "\n")
fwrite(w[, .(code, area_code, pop_2015, n_deaths = n, w_pop, w_death)], "area_weights.csv")

# ================= 3. Temperature of the areas =================
areaT <- list()
for (e in names(EXPOSURES)) {
  f <- EXPOSURES[[e]]
  if (!file.exists(f)) { message("Skipped because it does not exist: ", f); next }
  message("== ", e)
  x <- readRDS(f)[, .(code, date, temp)]
  x[, date := as.Date(date)]
  x <- x[date %in% DATES]
  miss <- setdiff(w$code, unique(x$code))
  if (length(miss)) message("  Municipalities without temperature: ", length(miss), " municipalities")
  x <- merge(x, w[, .(code, area_code, w_pop, w_death)], by = "code")
  x[, ok := !is.na(temp)]
  x[, tz := fifelse(ok, temp, 0)]                       # Missing values are removed from the weights (to avoid NA x 0)
  r <- x[, .(pop = sum(w_pop * tz) / sum(w_pop * ok),
             death = sum(w_death * tz) / sum(w_death * ok)), by = .(area_code, date)]
  r[is.nan(pop), pop := NA_real_]; r[is.nan(death), death := NA_real_]
  setnames(r, c("pop", "death"), paste0(e, c("_pop", "_death")))
  areaT[[e]] <- r
  rm(x); gc()
}
Tw <- Reduce(function(a, b) merge(a, b, by = c("area_code", "date"), all = TRUE), areaT)
Tw <- merge(CJ(area_code = sort(unique(muni$area_code)), date = DATES), Tw, by = c("area_code", "date"), all.x = TRUE)
setorder(Tw, area_code, date)

# Short gaps (E1: missing days of the station of the prefectural capital. 0.011% of all) are linearly interpolated from the days before and after.
# The days used in the fit are then the same for every exposure (needed to compare the exposures). Gaps longer than INTERP_MAX_GAP days are not interpolated.
INTERP_MAX_GAP <- 7
fill_gaps <- function(v, maxgap = INTERP_MAX_GAP) {
  na <- is.na(v)
  if (!any(na) || all(na)) return(v)
  r <- rle(na); en <- cumsum(r$lengths); st <- en - r$lengths + 1
  for (i in which(r$values & r$lengths <= maxgap & st > 1 & en < length(v))) {
    a <- st[i] - 1; b <- en[i] + 1
    v[st[i]:en[i]] <- v[a] + (v[b] - v[a]) * seq_len(r$lengths[i]) / (r$lengths[i] + 1)
  }
  v
}
tcols <- setdiff(names(Tw), c("area_code", "date"))
na_before <- Tw[, lapply(.SD, function(z) sum(is.na(z))), .SDcols = tcols]
Tw[, (tcols) := lapply(.SD, fill_gaps), by = area_code, .SDcols = tcols]
na_after <- Tw[, lapply(.SD, function(z) sum(is.na(z))), .SDcols = tcols]
cat("\n## Number of missing days before and after the interpolation (area x day)\n"); print(rbind(before = na_before, after = na_after))
saveRDS(Tw, "area_temp_daily.rds")

cat("\n## Number of days with missing temperature (of the area x day)\n")
print(Tw[, lapply(.SD, function(z) sum(is.na(z))), .SDcols = setdiff(names(Tw), c("area_code", "date"))])
cat("\n## Mean temperature (all areas, whole period)\n")
print(Tw[, lapply(.SD, mean, na.rm = TRUE), .SDcols = setdiff(names(Tw), c("area_code", "date"))])
if (all(c("E4_pop", "E4_death") %in% names(Tw)))
  cat("\n## E4: difference when the weights are changed from population to deaths (mean, SD, maximum of the absolute value)\n",
      format(Tw[, .(mean = mean(E4_death - E4_pop, na.rm = TRUE), sd = sd(E4_death - E4_pop, na.rm = TRUE),
                    max_abs = max(abs(E4_death - E4_pop), na.rm = TRUE))]), "\n")
cat("\nWritten: area_deaths_daily.rds, area_temp_daily.rds, area_weights.csv\n")
