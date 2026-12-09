# Build the table of candidate stations from which each municipality "borrows" its temperature (R version of build_candidates.py)
#
# Input (place in the working directory):
#   kansho_stations_1971_2016.csv   manned stations (station_no, name_kanji, name_roman, lat, lon, start, end)
#   amedas_stations_1971_2016.csv   AMeDAS stations (station_no, name_kanji, lat, lon, altitude_m, start, end)
#   muni_pop_centroid.csv           population centroid (code, lon, lat, elev_m, elev_source, ...)  <- for E4/E5
#   muni_station_candidates_noSummit.csv  source of the area centroid (muni_lon, muni_lat, muni_name) <- to fill gaps of the population centroid and to rebuild E2/E3
# Output:
#   muni_station_candidates_pop.csv   (reference point = population centroid)
#   muni_station_candidates_area.csv  (reference point = area centroid. To rebuild E2/E3, when MAKE_AREA <- TRUE)
#
# How the stations are chosen (the same as in the Python version):
#   1. AMeDAS stations within 1.5 km of a manned station are dropped because they are at the same site
#   2. All records over the whole period of the stations within the distance limit (AMeDAS 30 km, manned stations 60 km) are candidates
#   3. Beyond the limit, as reserves, the 5 nearest AMeDAS stations and 3 manned stations (a station keeps the records of its whole period)
#   4. Mountain-top stations (EXCL) are dropped after the stations are chosen (to match how the earlier table was built)
library(readr); library(dplyr)

EXCL     <- c("627", "639", "751", "62081", "894", "818", "821")   # Mountain-top stations
DUP_KM   <- 1.5
CUT_A    <- 30      # Distance limit for AMeDAS (km)
CUT_K    <- 60      # Distance limit for manned stations (km)
N_FAR_A  <- 5       # Reserves beyond the limit (AMeDAS)
N_FAR_K  <- 3       # Reserves beyond the limit (manned stations)
MAKE_AREA <- FALSE  # If TRUE, the version with the area centroid is also built

# Great-circle distance (km). Rows = municipalities, columns = stations
hav_mat <- function(lo1, la1, lo2, la2) {
  R <- 6371.0088
  lo1 <- lo1 * pi / 180; la1 <- la1 * pi / 180; lo2 <- lo2 * pi / 180; la2 <- la2 * pi / 180
  dla <- outer(la1, la2, function(a, b) (b - a) / 2)
  dlo <- outer(lo1, lo2, function(a, b) (b - a) / 2)
  a <- sin(dla)^2 + outer(cos(la1), cos(la2)) * sin(dlo)^2
  2 * R * asin(sqrt(pmin(a, 1)))
}

# --- List of stations (without the AMeDAS stations at the same site as a manned station) ---
read_stations <- function() {
  k <- read_csv("kansho_stations_1971_2016.csv", col_types = cols(.default = "c"), show_col_types = FALSE)
  a <- read_csv("amedas_stations_1971_2016.csv",  col_types = cols(.default = "c"), show_col_types = FALSE)
  k <- k |> mutate(kind = "kansho", altitude_m = NA_character_)
  a <- a |> mutate(kind = "amedas")
  s <- bind_rows(k, a) |>
    transmute(kind, station_no, station_name = name_kanji,
              st_lat = as.numeric(lat), st_lon = as.numeric(lon),
              altitude_m = as.numeric(altitude_m), start, end)
  isk <- s$kind == "kansho"
  d <- hav_mat(s$st_lon[!isk], s$st_lat[!isk], s$st_lon[isk], s$st_lat[isk])
  dup <- rep(FALSE, nrow(s)); dup[which(!isk)[apply(d <= DUP_KM, 1, any)]] <- TRUE
  s <- s[!dup, ]
  s$key <- paste(s$kind, s$station_no, sep = ":")
  s
}

# --- Build the candidate table. cent is (code, lon, lat) ---
build_candidates <- function(cent, s = read_stations()) {
  D     <- hav_mat(cent$lon, cent$lat, s$st_lon, s$st_lat)
  cut   <- ifelse(s$kind == "kansho", CUT_K, CUT_A)
  ukey  <- unique(s$key)
  inv   <- match(s$key, ukey)
  ukind <- s$kind[match(ukey, s$key)]
  out <- vector("list", nrow(cent))
  for (i in seq_len(nrow(cent))) {
    d <- D[i, ]
    w <- d <= cut
    f <- !w
    # Shortest distance of each station among the records beyond the limit
    md <- rep(Inf, length(ukey))
    if (any(f)) { tmp <- tapply(d[f], inv[f], min); md[as.integer(names(tmp))] <- as.numeric(tmp) }
    ord <- order(md); ord <- ord[is.finite(md[ord])]
    am  <- ord[ukind[ord] == "amedas"]
    ka  <- ord[ukind[ord] == "kansho"]
    pick <- c(ukey[head(am, N_FAR_A)], ukey[head(ka, N_FAR_K)])
    fb  <- f & (s$key %in% pick)
    keep <- w | fb
    x <- s[keep, ]
    x$dist_km <- round(d[keep], 2)
    x$within_cutoff <- w[keep]
    x$code <- cent$code[i]; x$muni_lon <- cent$lon[i]; x$muni_lat <- cent$lat[i]
    out[[i]] <- x
    if (i %% 500 == 0) message(i, " / ", nrow(cent))
  }
  o <- bind_rows(out) |>
    filter(!station_no %in% EXCL) |>                       # Mountain-top stations are dropped after the selection
    transmute(code, muni_lon, muni_lat, kind, station_id = station_no, station_name,
              st_lat, st_lon, altitude_m, start, end, dist_km, within_cutoff)
  o
}

# --- Area centroid (taken from the earlier candidate table) ---
area <- read_csv("muni_station_candidates_noSummit.csv",
                 col_types = cols(.default = "c"), show_col_types = FALSE) |>
  distinct(code, muni_name, muni_lon, muni_lat) |>
  mutate(muni_lon = as.numeric(muni_lon), muni_lat = as.numeric(muni_lat))
stopifnot(nrow(area) == 1897, !anyDuplicated(area$code))

st <- read_stations()

# --- E4/E5: population centroid ---
pop <- read_csv("muni_pop_centroid.csv", col_types = cols(code = "c"), show_col_types = FALSE)
stopifnot(setequal(pop$code, area$code))
cent <- pop |> select(code, lon, lat) |>
  left_join(area |> select(code, a_lon = muni_lon, a_lat = muni_lat), by = "code") |>
  mutate(lon = coalesce(lon, a_lon), lat = coalesce(lat, a_lat)) |>   # Municipalities without a population centroid use the area centroid
  select(code, lon, lat)
cand_pop <- build_candidates(cent, st) |>
  left_join(area |> select(code, muni_name), by = "code") |>
  left_join(pop |> select(code, muni_elev_m = elev_m, muni_elev_source = elev_source), by = "code")

# Altitude of the manned stations (table made from the altitude of the AMeDAS station at the same site)
ka <- read_csv("kansho_altitude.csv", col_types = cols(station_no = "c", name = "c", altitude_m = "d"), show_col_types = FALSE)
i <- cand_pop$kind == "kansho"
cand_pop$altitude_m[i] <- ka$altitude_m[match(cand_pop$station_id[i], ka$station_no)]

cand_pop <- cand_pop |> arrange(code, desc(within_cutoff), dist_km)
write_csv(cand_pop, "muni_station_candidates_pop.csv", na = "")
cat("Population centroid:", nrow(cand_pop), "rows /", n_distinct(cand_pop$code), "municipalities\n")
print(table(cand_pop$kind))
print(summary(cand_pop |> group_by(code) |> summarise(n = n()) |> pull(n)))

# --- (Optional) rebuild the version with the area centroid ---
if (MAKE_AREA) {
  cand_area <- build_candidates(area |> transmute(code, lon = muni_lon, lat = muni_lat), st) |>
    left_join(area |> select(code, muni_name), by = "code") |>
    arrange(code, desc(within_cutoff), dist_km)
  write_csv(cand_area, "muni_station_candidates_area.csv", na = "")
  # How well it agrees with the earlier table
  old <- read_csv("muni_station_candidates_noSummit.csv", col_types = cols(.default = "c"), show_col_types = FALSE)
  kk <- function(x) paste(x$code, x$station_id, sub("\\.0$", "", x$start))
  cat("Earlier table:", nrow(old), "rows / this time:", nrow(cand_area), "rows / identical:",
      length(intersect(kk(old), kk(cand_area))), "rows\n")
}
