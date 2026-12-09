# Daily mean temperature of the manned stations from December 1971 to December 1975 (the prefecture pages start in January 1976, so the pages of each station are used to fill in)
# Uses the same jma_collect(item = "daily", block_no = ...) as before. block_no of a manned station = 47000 + station number (e.g. 401 -> 47401)
library(jmastats); library(dplyr); library(tidyr); library(purrr)
library(tibble);   library(readr); library(stringr)

# NOTE: "average(℃)" is the Japanese column header of the JMA table (average temperature); it must stay in Japanese to match the downloaded table.
temp_name <- "average(℃)"
dir.create("jma_cache_early", showWarnings = FALSE)

kan <- read_csv("kansho_stations_1971_2016.csv", show_col_types = FALSE) |>
  mutate(start = as.Date(as.character(start), "%Y%m%d"),
         end   = as.Date(ifelse(is.na(end), "20991231", as.character(end)), "%Y%m%d"),
         block_no = as.character(47000 + station_no))

months <- tibble(ym = seq(as.Date("1971-12-01"), as.Date("1975-12-01"), by = "month")) |>
  mutate(me = as.Date(format(ym + 31, "%Y-%m-01")) - 1)           # Last day of each month

need <- kan |>
  select(station_no, name_kanji, block_no, start, end) |>
  crossing(months) |>
  filter(start <= me, end >= ym) |>                               # Only the stations operating in that month
  distinct(station_no, name_kanji, block_no, ym) |>
  mutate(year = as.integer(format(ym, "%Y")), month = as.integer(format(ym, "%m")))
nrow(need)     # Should be about 7,800

fetch_s <- function(block_no, year, month) {
  f <- file.path("jma_cache_early", sprintf("%s_%d_%02d.rds", block_no, year, month))
  if (file.exists(f)) return(readRDS(f))
  Sys.sleep(1)
  out <- tryCatch(
    jma_collect(item = "daily", block_no = block_no, year = year, month = month),
    error = function(e) { message("Failed: ", block_no, " ", year, "-", month); NULL })
  if (!is.null(out)) saveRDS(out, f)
  out
}

one <- function(station_no, block_no, year, month) {
  x <- fetch_s(block_no, year, month)
  if (is.null(x)) return(NULL)
  if (is.null(x$temperature)) return(tibble())
  tibble(station_no = station_no, date = x$date,
         temp = as.numeric(x$temperature[[temp_name]]))
}

# ---- Test run: Wakkanai (401), January 1972 and December 1975 ------------------------
one(401, "47401", 1972, 1)       # Are there 31 rows with temperatures?
one(401, "47401", 1975, 12)

# ---- Real run (after the check; about 7,800 pages, 3-4 hours) ----------------------------
res <- vector("list", nrow(need))
for (i in seq_len(nrow(need))) {
  res[[i]] <- one(need$station_no[i], need$block_no[i], need$year[i], need$month[i])
  if (i %% 500 == 0) message(format(Sys.time(), "%H:%M:%S"), "  ", i, " / ", nrow(need))
}
failed <- map_lgl(res, is.null)
message("Failed: ", sum(failed), " failed (they are fetched again when the script is rerun)")
if (!any(failed)) {
  early <- bind_rows(res)
  write_excel_csv(early, "jma_early_kansho_1971-1975.csv")
  early |> count(station_no) |> summary()
  early |> summarise(na = sum(is.na(temp)), min = min(temp, na.rm = TRUE), max = max(temp, na.rm = TRUE))
}
