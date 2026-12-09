# Check whether cancer deaths are included in the death data (by year)
# Purpose: cause_cat has no label for "cancer" (only Circulatory / Respiratory / Other).
#       The total by year is placed beside the number of records with the ICD codes of cancer, to find the years in which cancer is included and the years in which it is missing.
library(data.table)
DEATH_FILE <- "death_data.csv"   # ★ Individual records (restricted, not public). Place the file you obtained yourself in the working directory

dc <- fread(DEATH_FILE, select = c("date", "code_3digit_num", "clean_code", "cause_cat", "dt_age"))
dc[, year := year(as.Date(as.character(date)))]

# ICD-8 / ICD-9: malignant neoplasms = 140-208 (3-digit codes). ICD-10: C00-C97 (starting with C)
dc[, c_num := !is.na(code_3digit_num) & code_3digit_num >= 140 & code_3digit_num <= 208]
dc[, c_chr := grepl("^C", clean_code)]

tab <- dc[, .(total = .N,
              other = sum(cause_cat == "Other"),
              n_140_208 = sum(c_num),
              n_C = sum(c_chr),
              code3_NA = sum(is.na(code_3digit_num))), by = year][order(year)]
print(tab, nrows = 100)

cat("\n## Examples of clean_code (by period)\n")
print(dc[year %in% c(1975, 1985, 2000, 2010),
         .(example = paste(head(unique(clean_code), 10), collapse = ", ")), by = year][order(year)])

# How to read:
#  - n_140_208 or n_C is close to 0 in some years and several hundred thousand in others -> cancer is included in some years and missing in others
#  - Compare total with the annual number of deaths of the vital statistics (about 0.7-1.3 million). If cancer has been removed, it is smaller by that amount.
