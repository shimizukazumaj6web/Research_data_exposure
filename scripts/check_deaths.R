# Check of the death data and construction of the municipality x day deaths
#   1) Check whether the death data contain the city-level codes of Kawasaki (14130, 14202) -> decides whether there are 343 or 344 secondary medical areas
#   2) Check the columns of the death data and build the deaths by municipality code x day x age group
#
# Usage: change the settings marked "★" and run the blocks from the top (source() also works).
# Required files: death_data.csv (individual records), old_code_to_area2015.csv (old municipality code -> secondary medical area; place in the working directory)
library(data.table)

# ---- Settings ----
DEATH_FILE <- "death_data.csv"   # ★ Individual records (restricted, not public). Place the file you obtained yourself in the working directory
MAP_FILE   <- "old_code_to_area2015.csv"
CITY_COL   <- "code_city"     # Municipality code of the place of death
DATE_COL   <- "date"          # Date of death
AGE_COL    <- "dt_age"        # Age
AGE_BREAKS <- c(0, 65, Inf)   # ★ Breaks of the age groups (0-64 years, 65 years and over). For three groups use e.g. c(0, 65, 75, Inf)
YEAR_RANGE <- c(1976, 2015)   # ★ Analysis period
DROP_LEAP_DAY <- TRUE
CAUSE_COL  <- "cause_cat"     # Column with the classification of the cause of death (found when the columns were checked)

# ================= 0. First check the columns =================
d0 <- fread(DEATH_FILE, nrows = 2000)
cat("Column names:\n"); print(names(d0))
cat("\nFirst rows:\n"); print(head(d0, 5))
cat("\nRange of the age column:\n"); print(summary(d0[[AGE_COL]]))
# Here, check whether there is a column for the cause of death (cancer) and whether age is a number in years.

# ================= Reading the data =================
cols <- c(CITY_COL, DATE_COL, AGE_COL, CAUSE_COL, "code_3digit_num", "clean_code")
d <- fread(DEATH_FILE, select = cols, colClasses = list(character = CITY_COL))
setnames(d, c(CITY_COL, DATE_COL, AGE_COL), c("old_code", "date_raw", "age"))
d[, old_code := sprintf("%05d", suppressWarnings(as.integer(old_code)))]
d[, date := as.Date(as.character(date_raw), tryFormats = c("%Y-%m-%d", "%Y/%m/%d", "%Y%m%d"))]
cat("\nRows with a date that could not be read:", sum(is.na(d$date)), "/", nrow(d), "\n")
d <- d[!is.na(date) & year(date) >= YEAR_RANGE[1] & year(date) <= YEAR_RANGE[2]]
if (DROP_LEAP_DAY) d <- d[format(date, "%m-%d") != "02-29"]
d[, year := year(date)]
cat("Number of deaths in scope:", nrow(d), "\n")

# ================= 0b. Check of the cause of death (cause_cat) =================
# Check whether it can be used to exclude cancer. Look at the list of labels and the counts by year (at 1979 and 1995, when the ICD version changes,
# check that no label of cancer is missing and that the counts do not change abruptly).
cat("\n## List of the labels of cause_cat (whole period)\n")
print(d[, .N, by = cause_cat][order(-N)])
cat("\n## cause_cat x year (every 5 years)\n")
print(dcast(d[year %% 5 == 0 | year %in% c(1978, 1979, 1994, 1995), .N, by = .(year, cause_cat)],
            year ~ cause_cat, value.var = "N", fill = 0))
cat("\n## Missing (NA or empty) cause_cat\n")
print(d[is.na(cause_cat) | cause_cat == "", .N, by = year][order(year)])
# Reference: if it is unclear whether a label includes "cancer", look at the original ICD codes
# (cancer: around 140-208 for ICD-8/9, C00-C97 for ICD-10)
if (all(c("dt_cs1") %in% names(d0))) {
  dd <- fread(DEATH_FILE, select = c("dat_year", "dt_cs1", "cause_cat"))
  cat("\n## Examples of ICD codes (6 for each cause_cat)\n")
  print(dd[, .(example = paste(head(unique(dt_cs1), 6), collapse = ", ")), by = cause_cat])
  rm(dd)
}

# ================= 1. Check of Kawasaki =================
# 14130 / 14202 = city-level codes of Kawasaki. 14131-14137 = codes of the wards.
kw_codes <- c("14130", "14202", sprintf("%05d", 14131:14137))
kw <- d[old_code %in% kw_codes, .N, by = .(old_code, year)]
cat("\n## Deaths by Kawasaki code (by year)\n")
if (nrow(kw)) print(dcast(kw, year ~ old_code, value.var = "N", fill = 0)) else cat("There is no record with a Kawasaki code\n")
cat("\n## Total of the city-level codes of Kawasaki (14130, 14202)\n")
print(d[old_code %in% c("14130", "14202"), .N, by = old_code])
# How to read:
#  - deaths with 14130 or 14202  -> there are deaths that cannot be assigned to a ward -> the northern and southern areas are merged into one (343)
#  - none (ward codes only)      -> they can be assigned to the northern and southern areas by ward -> no need to merge (344)

# ================= 2. Matching with the correspondence table =================
map <- fread(MAP_FILE, colClasses = "character", encoding = "UTF-8")
cat("\nColumns of the correspondence table:", paste(names(map), collapse = ", "), "\n")
stopifnot(all(c("old_code", "status") %in% names(map)))
unm <- d[!old_code %in% map$old_code, .N, by = old_code][order(-N)]
cat(sprintf("\n## Codes not in the correspondence table: %d records (%.3f%%), %d distinct codes\n",
            sum(unm$N), 100 * sum(unm$N) / nrow(d), nrow(unm)))
print(head(unm, 20))
cat("\n## Records with codes not in the correspondence table, by year\n")
print(d[!old_code %in% map$old_code, .N, by = year][order(year)])
cat("\n## Deaths by status of the correspondence table (those that cannot be assigned to wards, such as city-level codes)\n")
print(merge(d[, .N, by = old_code], map[, .(old_code, status)], by = "old_code", all.x = TRUE)[, .(deaths = sum(N)), by = status][order(-deaths)])

# ================= 3. Deaths by municipality x day x age group =================
# ---- Exclusion of cancer (excluded uniformly by code) ----
# In the original data, cancer was included in different ways by period (result of check_cancer.R).
#   1972-78: solid cancers are removed, but leukaemia and lymphoid cancers (ICD-8 200-208) remain
#   1979-94: cancer is included as it is (ICD-9 140-208)
#   1995-  : the C codes of ICD-10 are removed (code_3digit_num is NA)
# Therefore the same rule is applied to the whole period: ICD-8/9 140-209 and ICD-10 C00-C97 are excluded.
d[, is_cancer := (!is.na(code_3digit_num) & code_3digit_num >= 140 & code_3digit_num <= 209) |
                  grepl("^C", clean_code)]
cat("\n## Number of records excluded as cancer (by year) and the total after the exclusion\n")
print(d[, .(total_before = .N, cancer = sum(is_cancer), total_after = sum(!is_cancer)), by = year][order(year)], nrows = 100)
d <- d[is_cancer == FALSE]
# How to read: it is successful if total_after connects smoothly, without a step, from 1978 to 1979 and from 1994 to 1995
d[, age := suppressWarnings(as.numeric(age))]
lo <- head(AGE_BREAKS, -1); hi <- AGE_BREAKS[-1] - 1
age_labels <- ifelse(is.infinite(hi), paste0(lo, "+"), paste0(lo, "-", hi))     # Example: "0-64", "65+"
d[, age_group := cut(age, breaks = AGE_BREAKS, right = FALSE, include.lowest = TRUE, labels = age_labels)]
cat("\n## Deaths by age group (NA = age unknown)\n"); print(d[, .N, by = age_group][order(age_group)])
d <- d[!is.na(age_group)]

out <- d[, .(deaths = .N), by = .(old_code, date, age_group)]
setorder(out, old_code, date, age_group)
fwrite(out, "deaths_by_oldcode_day_age.csv")
cat("\nWritten: deaths_by_oldcode_day_age.csv (", nrow(out), "rows)\n")
