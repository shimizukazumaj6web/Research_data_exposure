# make_pop_centroid.R
# From the 1-km mesh population (PTN_2015) and the (mean) altitude, build the "population centroid" and the "population-weighted mean altitude" of each municipality.
# Output: muni_pop_centroid.csv  (code, lon, lat, elev_m, pop_2015, n_mesh, no_pop, source)
# Assumes that the working directory contains:
#   mesh_pop/            CSV files of the population mesh (47 files)
#   elevation_pop/       altitude and slope 3rd mesh (shp)
#   muni_station_candidates.csv   (has the 1,897 codes of H26 and the area centroid muni_lon, muni_lat)
#   A38-20_1.shp (medical-area data by municipality. The path is POLY_PATH below)

library(sf); library(dplyr); library(readr); library(stringr); library(data.table); library(purrr)

POLY_PATH <- "A38-20_GML/A38-20_1.shp"   # A38 (medical areas, by municipality). The column A38a_001 is the municipality code
ELEV_COL  <- "G04a_002"          # Mean altitude (column chosen from the range of the values. Correct it if wrong)

# ---- 8-digit 3rd mesh -> latitude and longitude of the centre ----
mesh3_center <- function(code) {
  p <- as.integer(substr(code, 1, 2)); u <- as.integer(substr(code, 3, 4))
  q <- as.integer(substr(code, 5, 5)); v <- as.integer(substr(code, 6, 6))
  r <- as.integer(substr(code, 7, 7)); w <- as.integer(substr(code, 8, 8))
  tibble(lat = p * 2/3 + q / 12 + r / 120 + 1/240,
         lon = u + 100 + v / 8 + w / 80 + 1/160)
}
num <- function(x) suppressWarnings(as.numeric(x))

# ---- Municipality codes of H26 (2014) and the area centroid ----
cand <- fread("muni_station_candidates.csv", colClasses = list(character = c("code", "station_id")))
munis <- unique(cand[, .(code, muni_name, muni_lon, muni_lat)])
codes26 <- munis$code
stopifnot(length(codes26) == 1897)

# ---- Population ----
pf <- list.files("mesh_pop", pattern = "\\.csv$", full.names = TRUE)
mesh <- map_dfr(pf, \(f) read_csv(f, col_types = cols(.default = "c"))) |>
  transmute(mesh3 = MESH_ID, shicode = str_pad(SHICODE, 5, pad = "0"), pop = num(PTN_2015)) |>
  distinct(mesh3, shicode, .keep_all = TRUE) |>
  filter(!is.na(pop), pop > 0)
mesh <- bind_cols(mesh, mesh3_center(mesh$mesh3))
print(c(files = length(pf), rows = nrow(mesh), pop_total = sum(mesh$pop)))

# ---- Altitude ----
ef <- list.files("elevation_pop", pattern = "\\.(shp|geojson)$", full.names = TRUE, recursive = TRUE)
el <- map_dfr(ef, \(f) st_read(f, quiet = TRUE) |> st_drop_geometry()) |>
  transmute(mesh3 = as.character(G04a_001), elev = num(.data[[ELEV_COL]])) |>
  mutate(elev = ifelse(!is.na(elev) & elev <= -9000, NA_real_, elev)) |>
  distinct(mesh3, .keep_all = TRUE)
mesh <- left_join(mesh, el, by = "mesh3")
print(c(match_elev = mean(mesh$mesh3 %in% el$mesh3),
        pop_share_without_elev = sum(mesh$pop[is.na(mesh$elev)]) / sum(mesh$pop)))

# ---- Assignment to municipalities: if SHICODE is in the codes of H26 it is used as it is, otherwise the centre point is intersected with the boundaries ----
mesh$code <- ifelse(mesh$shicode %in% codes26, mesh$shicode, NA_character_)
need <- which(is.na(mesh$code))
print(c(shicode_match = mean(!is.na(mesh$code)), need_spatial = length(need)))
if (length(need) > 0) {
  sf_use_s2(FALSE)                                   # Make invalid geometries not cause an error
  poly <- st_read(POLY_PATH, quiet = TRUE) |>
    transmute(code = str_pad(as.character(A38a_001), 5, pad = "0"))
  pts <- st_as_sf(mesh[need, c("mesh3", "lon", "lat")], coords = c("lon", "lat"),
                  crs = 4326, remove = FALSE) |> st_transform(st_crs(poly))
  j <- st_join(pts, poly) |> st_drop_geometry()
  j <- j[!duplicated(j$mesh3), ]
  mesh$code[need] <- j$code[match(mesh$mesh3[need], j$mesh3)]
}
print(c(unassigned = sum(is.na(mesh$code)), outside_H26 = sum(!is.na(mesh$code) & !mesh$code %in% codes26)))
# Towns that became cities after Heisei 26 (2014) (code of Reiwa 2 -> code of H26)
#   Tomiya City 04216 -> Tomiya Town 04423 (45 meshes), Naka River City 40231 -> Naka River Town 40305 (42 meshes)
recode <- c("04216" = "04423", "40231" = "40305")
hit <- mesh$code %in% names(recode)
mesh$code[hit] <- recode[mesh$code[hit]]
print(c(recoded = sum(hit), still_outside_H26 = sum(!mesh$code %in% codes26)))
mesh <- mesh |> filter(code %in% codes26)

# ---- Population centroid and population-weighted mean altitude ----
out <- mesh |> group_by(code) |>
  summarise(lon = weighted.mean(lon, pop), lat = weighted.mean(lat, pop),
            elev_m = if (all(is.na(elev))) NA_real_ else weighted.mean(elev, pop, na.rm = TRUE),
            pop_2015 = sum(pop), n_mesh = n(), .groups = "drop") |>
  mutate(no_pop = FALSE, source = "population")

# ---- Municipalities without a population mesh use the area centroid (the altitude is filled in later) ----
miss <- as_tibble(munis[!code %in% out$code]) |>
  transmute(code, lon = muni_lon, lat = muni_lat, elev_m = NA_real_,
            pop_2015 = NA_real_, n_mesh = 0L, no_pop = TRUE, source = "area_centroid")
res <- bind_rows(out, miss) |> arrange(code)
stopifnot(nrow(res) == 1897, !anyDuplicated(res$code))
print(c(no_pop = sum(res$no_pop), elev_na = sum(is.na(res$elev_m))))
write_excel_csv(res, "muni_pop_centroid.csv")
