# Assemble a working directory: the scripts read and write flat files in the current directory.
# Usage (from the repository root):   source("setup_workdir.R");  setwd("work")
dir.create("work", showWarnings = FALSE)
dir.create("work/fig_exposure", showWarnings = FALSE)
ok1 <- file.copy(list.files("scripts", full.names = TRUE), "work", overwrite = TRUE)
ok2 <- file.copy(list.files("data/inputs", pattern = "\\.csv$", full.names = TRUE), "work", overwrite = TRUE)
# synthetic death records (not real data), so that check_cancer.R and check_deaths.R can be tried without the restricted records
ok3 <- file.copy("data/mock/mock_death_records.csv", "work/death_data_mock.csv", overwrite = TRUE)
message(sum(ok1), " scripts, ", sum(ok2), " input tables and ", sum(ok3), " mock death file copied to work/.")
message("Put the temperature series (.rds) and, if you have access, the death data into work/ as described in README.md.")
