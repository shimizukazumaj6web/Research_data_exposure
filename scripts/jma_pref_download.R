# Download the JMA "daily values by prefecture (mean temperature)" by region (prec_no) x month and save them
# URL: .../stats/etrn/view/daily_h1.php?prec_no=XX&block_no=00&year=YYYY&month=MM&day=1&view=p2
# Saved: jma_pref_cache/(prec_no)_(year)_(month).rds ... months already fetched are skipped (the run can be resumed)
#        jma_pref/(prec_no).csv                    ... saved for each region when all months are complete
library(rvest); library(dplyr); library(tidyr); library(purrr)
library(tibble); library(readr); library(stringr)

dir.create("jma_pref_cache", showWarnings = FALSE)
dir.create("jma_pref",       showWarnings = FALSE)

# ---- 1. List of the regions (prec_no) --------------------------------------------
u0 <- "https://www.data.jma.go.jp/stats/etrn/select/prefecture00.php?prec_no=&block_no=&year=&month=&day=&view="
pg <- read_html(u0)
el <- pg |> html_elements("area, a")
prec <- tibble(href = html_attr(el, "href"), label = coalesce(html_attr(el, "alt"), html_text(el))) |>
  mutate(prec_no = str_match(href, "prec_no=(\\d+)")[, 2]) |>
  filter(!is.na(prec_no)) |>
  distinct(prec_no, .keep_all = TRUE) |>
  filter(prec_no != "99") |>                    # Excluding Antarctica
  arrange(as.integer(prec_no))
print(prec, n = Inf)      # Should be about 60 rows. Hokkaido is expected to be divided by sub-prefecture. Check the number and the names
# If it could not be fetched, write it by hand: prec <- tibble(prec_no = c("72", ...))

# ---- 2. One region x one month -----------------------------------------------------
fetch_pm <- function(prec_no, year, month) {
  f <- file.path("jma_pref_cache", sprintf("%s_%d_%02d.rds", prec_no, year, month))
  if (file.exists(f)) return(readRDS(f))
  Sys.sleep(1)
  u <- sprintf("https://www.data.jma.go.jp/stats/etrn/view/daily_h1.php?prec_no=%s&block_no=00&year=%d&month=%02d&day=1&view=p2",
               prec_no, year, month)
  out <- tryCatch({
    tabs <- read_html(u) |> html_table(header = FALSE)
    # NOTE: "日" (= "day") is the Japanese header of the first column of the JMA daily table; it must stay in Japanese to identify the table.
    hit  <- keep(tabs, \(x) nrow(x) > 1 && isTRUE(as.character(x[[1, 1]]) == "日"))
    if (length(hit) == 0) {
      tibble()                                  # There is no table for that month (no station). Save it empty
    } else {
      x <- hit[[1]]
      names(x) <- make.unique(as.character(unlist(x[1, ])))
      x <- x[-1, ]
      names(x)[1] <- "day"
      x |>
        mutate(across(everything(), as.character)) |>
        filter(str_detect(day, "^[0-9]+$")) |>
        pivot_longer(-day, names_to = "station", values_to = "raw") |>
        mutate(prec_no = prec_no, year = year, month = month,
               date = as.Date(sprintf("%d-%02d-%02d", year, month, as.integer(day))),
               kansho  = str_detect(station, "\\*$"),          # * marks the surface weather stations such as weather stations and observatories
               station = str_remove(station, "\\*$"),
               temp    = suppressWarnings(as.numeric(str_extract(raw, "-?[0-9]+\\.?[0-9]*"))),  # Numeric part (without the marks)
               mark    = str_remove_all(raw, "[0-9.\\-]")) |>   # Non-numeric characters (the marks). Decide from the legend whether to use or drop them
        select(prec_no, station, kansho, date, raw, temp, mark)
    }
  }, error = function(e) { message("Failed: ", prec_no, " ", year, "-", month, " ", conditionMessage(e)); NULL })
  if (!is.null(out)) saveRDS(out, f)
  out
}

# ---- 3. One region x the whole period ----------------------------------------------------
months <- tibble(ym = seq(as.Date("1971-12-01"), as.Date("2015-12-01"), by = "month")) |>
  mutate(year = as.integer(format(ym, "%Y")), month = as.integer(format(ym, "%m")))

get_pref <- function(prec_no, months) {
  message(format(Sys.time(), "%H:%M:%S"), "  ", prec_no)
  res <- pmap(months[, c("year", "month")], \(year, month) fetch_pm(prec_no, year, month))
  if (any(map_lgl(res, is.null))) {
    message("Incomplete: ", prec_no, "  months that failed: ", sum(map_lgl(res, is.null)), ". They are fetched again when the script is rerun")
    return(NULL)
  }
  bind_rows(res)
}

# ---- 4. Test run (first one region and a few months) -----------------------------------
test <- get_pref("72", months[months$year == 1976 & months$month %in% 1:2, ])
print(as_tibble(test), n = 10)
test |> count(station, kansho)                  # Do Takamatsu and Tadotsu appear, and is the number of days 31+29?

# ---- 5. Real run (run after the check. About 32,000 pages, more than ten hours) --------------------
# for (p in prec$prec_no) {
#   f <- file.path("jma_pref", paste0(p, ".csv"))
#   if (file.exists(f)) next
#   d <- get_pref(p, months)
#   if (!is.null(d)) write_excel_csv(d, f)
# }
