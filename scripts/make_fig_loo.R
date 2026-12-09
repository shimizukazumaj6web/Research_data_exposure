# Figure of the validation (Fig. loo of the paper)
#   (a) RMSE by class of the altitude difference (E2, E3, E5)
#   (b) RMSE by lapse rate (overall and by season)
#   (c) RMSE by share of the stations that can be used for the prediction (E1, E2, E3, E5)   <- drawn only if loo_thin_summary.csv exists
# Input: loo_summary.csv, loo_gamma.csv, loo_thin_summary.csv
# Output: fig_exposure/loo_validation.png
# Note: in the rows by_abs_dz of loo_summary.csv, the column names are reused
#       rmse_pooled = E5, rmse_station_mean = E3, rmse_station_median = E2
library(data.table)
d <- fread("loo_summary.csv"); g <- fread("loo_gamma.csv")
has_thin <- file.exists("loo_thin_summary.csv")
cls <- c("<50", "50-100", "100-200", "200-400", ">=400")
b <- d[table == "by_abs_dz"][match(cls, key)]
stopifnot(nrow(b) == 5, !anyNA(b$key))
e2 <- b$rmse_station_median; e3 <- b$rmse_station_mean; e5 <- b$rmse_pooled
cE1 <- "black"; cE2 <- "#1b9e77"; cE3 <- "#7570b3"; cE5 <- "#d95f02"
dir.create("fig_exposure", showWarnings = FALSE)
png("fig_exposure/loo_validation.png", width = if (has_thin) 10.5 else 7.5, height = 3.4, units = "in", res = 300)
par(mfrow = c(1, if (has_thin) 3 else 2), mar = c(5.4, 4.2, 1.6, 0.8), mgp = c(2.5, 0.7, 0), cex = 0.8, las = 1)

# (a)
x <- 1:5
plot(x, e2, type = "b", pch = 15, lty = 1, col = cE2, ylim = c(0, 4), xaxt = "n",
     xlab = expression("Altitude difference |" * Delta * "z| (m)"), ylab = expression("RMSE (" * degree * "C)"))
lines(x, e3, type = "b", pch = 17, lty = 2, col = cE3)
lines(x, e5, type = "b", pch = 16, lty = 1, col = cE5)
axis(1, x, c("<50", "50-100", "100-200", "200-400", expression("" >= 400)))
legend("topleft", c("Nearest station", "Weighted mean", "Altitude-corrected mean"), col = c(cE2, cE3, cE5),
       pch = c(15, 17, 16), lty = c(1, 2, 1), bty = "n", cex = 0.9)
mtext("(a)", side = 3, adj = 0, line = 0.4, font = 2)

# (b)
cols <- c(all = "black", DJF = "#1f78b4", MAM = "#33a02c", JJA = "#e31a1c", SON = "#ff7f00")
lt <- c(all = 1, DJF = 2, MAM = 3, JJA = 4, SON = 5)
matplot(g$gamma, g[, c("all", "DJF", "MAM", "JJA", "SON")], type = "l", lty = lt, col = cols, lwd = c(2, 1, 1, 1, 1),
        xlab = expression("Lapse rate " * gamma * " (" * degree * "C m"^-1 * ")"), ylab = expression("RMSE of altitude-corrected mean (" * degree * "C)"))
abline(v = 0.0065, lty = 3, col = "grey40")
legend("topright", c("All", "DJF (Dec-Feb)", "MAM (Mar-May)", "JJA (Jun-Aug)", "SON (Sep-Nov)"), col = cols, lty = lt, lwd = c(2, 1, 1, 1, 1), bty = "n", cex = 0.9)
mtext("(b)", side = 3, adj = 0, line = 0.4, font = 2)

# (c)
if (has_thin) {
  th <- fread("loo_thin_summary.csv")[order(p)]          # p = 0.1, 0.25, 0.5, 1
  xx <- th$p * 100
  plot(xx, th$E1, type = "b", pch = 18, lty = 3, col = cE1, log = "x", xlim = c(8, 125), ylim = c(0, 3.2), xaxt = "n",
       xlab = "", ylab = expression("RMSE (" * degree * "C)"))
  for (k in c("E2", "E3", "E5")) {
    col <- c(E2 = cE2, E3 = cE3, E5 = cE5)[[k]]
    segments(xx, th[[paste0(k, "_min")]], xx, th[[paste0(k, "_max")]], col = col, lwd = 1.5)
    lines(xx, th[[k]], type = "b", pch = c(E2 = 15, E3 = 17, E5 = 16)[[k]], lty = c(E2 = 1, E3 = 2, E5 = 1)[[k]], col = col)
  }
  axis(1, at = xx, labels = paste0(xx, "\n", round(th$median_nearest_km), " km"), padj = 0.5)
  mtext("Share of stations available (%)\nand median distance to the nearest station used", side = 1, line = 4.3, cex = 0.8)
  legend("bottomleft", c("Capital station", "Nearest station", "Weighted mean", "Altitude-corrected mean"), col = c(cE1, cE2, cE3, cE5),
         pch = c(18, 15, 17, 16), lty = c(3, 1, 2, 1), bty = "n", cex = 0.9)
  mtext("(c)", side = 3, adj = 0, line = 0.4, font = 2)
}
dev.off()
cat("Written: fig_exposure/loo_validation.png\n")
