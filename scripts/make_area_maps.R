# Make the figures by secondary medical area (344)
#   Figure A: maps of the differences in temperature (E2-E1 etc.)  ... from area_temp_daily.rds
#   Figure B: maps of the RR of cold (P1) and heat (P99) ... from dlnm_rr_<exposure>_death_65+_nodis.csv
# The municipal polygons are merged (dissolved) into secondary medical areas with muni_to_area_2015.csv, the values are joined and drawn.
# A CSV that can be used in QGIS is also written (area_map_values.csv).
library(data.table); library(sf); library(ggplot2); library(dplyr)

# ---------------- Settings (change them to suit your environment) ----------------
MUNI_SHP  <- "muni_2015.shp"   # ★ Municipal polygons (the ones used in QGIS)
MUNI_COL  <- "N03_007"         # ★ Name of the column with the municipality code (5-digit string) of the polygons
AGE <- "65+"; TAG <- "_nodis"; WT <- "death"
REF <- "E5"                    # Exposure used for the map of the RR (final setting)
# --------------------------------------------------------------------

# ---- 1. Table of values (secondary medical areas) ----
x <- readRDS("area_temp_daily.rds")
x[, area_code := sprintf("%04d", as.integer(area_code))]
tm <- x[, .(E1 = mean(E1_pop, na.rm = TRUE), E2 = mean(E2_pop, na.rm = TRUE),
            E3 = mean(E3_death, na.rm = TRUE), E4 = mean(E4_death, na.rm = TRUE),
            E5 = mean(E5_death, na.rm = TRUE)), by = area_code]
tm[, `:=`(d21 = E2 - E1, d32 = E3 - E2, d43 = E4 - E3, d54 = E5 - E4)]

rr <- fread(sprintf("dlnm_rr_%s_%s_%s%s.csv", REF, WT, AGE, TAG), colClasses = list(character = "area_code"))
rr[, area_code := sprintf("%04d", as.integer(area_code))]
rr <- rr[, .(area_code, mmt, cold_rr = p01_rr, heat_rr = p99_rr)]

vals <- merge(tm, rr, by = "area_code", all = TRUE)
fwrite(vals, "area_map_values.csv")          # In QGIS, join by area_code (string)
cat("Secondary medical areas:", nrow(vals), "\n")

# ---- 2. Merge the polygons into secondary medical areas ----
m2a <- fread("muni_to_area_2015.csv", colClasses = "character", encoding = "UTF-8")
setnames(m2a, 1, "code")
m2a[, area_code := sprintf("%04d", as.integer(area_code))]   # 344 areas (not area_code_use)
poly <- st_read(MUNI_SHP, quiet = TRUE)
poly$code <- sprintf("%05d", as.integer(poly[[MUNI_COL]]))
poly <- merge(poly, m2a[, .(code, area_code)], by = "code", all.x = FALSE)
poly <- st_make_valid(poly)
area <- poly |> dplyr::group_by(area_code) |> dplyr::summarise(.groups = "drop")   # Merge the polygons of the same area
area <- merge(area, vals, by = "area_code")
cat("Polygons:", nrow(area), "areas\n")                           # Should be 344 (if not, check the join of the codes)

# ---- 3. Draw ----
th <- theme_void(base_size = 11) + theme(legend.position = c(.82, .30), legend.key.size = unit(.4, "cm"))

# Figure A: difference in temperature (blue = negative, red = positive). The legend has the same 1 deg C steps as the figure of the municipalities
brk <- c(-Inf, -2.5, -1.5, -.5, .5, 1.5, 2.5, Inf)
lab <- c("~ -2.5", "-2.5 ~ -1.5", "-1.5 ~ -0.5", "-0.5 ~ 0.5", "0.5 ~ 1.5", "1.5 ~ 2.5", "2.5 ~")
cols <- c("#2b2bff", "#7777ff", "#c0c0ff", "#f5f5fb", "#ff7f7f", "#ff2020", "#b00010")
pa <- function(v, ttl) {
  area$cls <- cut(area[[v]], brk, labels = lab)
  ggplot(area) + geom_sf(aes(fill = cls), colour = "grey25", linewidth = .1) +
    scale_fill_manual(values = setNames(cols, lab), drop = FALSE, na.value = "grey85", name = ttl) + th
}
ggsave("fig_map_temp_E2_E1.png", pa("d21", "E2 - E1 (°C)"), width = 6, height = 7, dpi = 300)
ggsave("fig_map_temp_E4_E3.png", pa("d43", "E4 - E3 (°C)"), width = 6, height = 7, dpi = 300)
ggsave("fig_map_temp_E5_E4.png", pa("d54", "E5 - E4 (°C)"), width = 6, height = 7, dpi = 300)

# Figure B: RR (cold = P1, heat = P99. RR relative to the MMT)
pr <- function(v, ttl, lo, hi) {
  ggplot(area) + geom_sf(aes(fill = .data[[v]]), colour = "grey25", linewidth = .1) +
    scale_fill_gradient(low = lo, high = hi, limits = c(1, NA), oob = scales::squish, name = ttl, na.value = "grey85") + th
}
ggsave("fig_map_rr_cold.png", pr("cold_rr", paste0("RR at P1 (", REF, ")"), "#f0f0ff", "#1010a0"), width = 6, height = 7, dpi = 300)
ggsave("fig_map_rr_heat.png", pr("heat_rr", paste0("RR at P99 (", REF, ")"), "#fff0f0", "#a01010"), width = 6, height = 7, dpi = 300)
cat("Written: fig_map_*.png, area_map_values.csv\n")
