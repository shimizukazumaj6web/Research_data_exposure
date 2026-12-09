# Figure of the exposure-response curves of E1-E5 (figure of Section 3.x of the paper)
#   (a) Median of the BLUP curves of the 344 areas (the horizontal axis is the temperature percentile of each area. For E5 the 10th-90th percentile range is shown as a band)
#   (b)-(e) Curves of the areas whose results change with the exposure (the horizontal axis is the temperature in deg C. The temperatures differ between exposures, so the curves are shifted)
#
# Input (output of dlnm_two_stage.R): dlnm_stage1_<E>_death_65+_nodis.rds, area_temp_daily.rds
# Output: fig_exposure/fig_curves.png
# No additional packages are needed (only dlnm, splines, mixmeta and data.table). Only the second stage is redone, so it finishes in a few minutes.
library(data.table); library(dlnm); library(splines); library(mixmeta)

AGE  <- "65+"; TAG <- "_nodis"
EXPS <- paste0("E", 1:5, "_death")
LAB  <- paste0("E", 1:5)
COL  <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#D55E00")   # Okabe-Ito (readable also with colour-vision deficiencies)
LTY  <- c(1, 1, 2, 3, 1); LWD <- c(2, 2, 2, 2.4, 1.4)
SEL  <- c("4612" = "Amami (Kagoshima)", "2105" = "Hida (Gifu)",
          "1007" = "Agatsuma (Gunma)", "4306" = "Aso (Kumamoto)")   # ★ Areas for which the paper states that the temperature difference between E1 and E2 is large. May be changed
PCT  <- seq(0.01, 0.99, by = 0.01)

Tw <- readRDS("area_temp_daily.rds")

# ---- For each exposure: redo the second stage, obtain the BLUP and build the curve of each area ----
get_curves <- function(ex) {
  res <- readRDS(sprintf("dlnm_stage1_%s_%s%s.rds", ex, AGE, TAG))
  coefs <- t(sapply(res, `[[`, "coef")); S <- lapply(res, `[[`, "vcov")
  mm <- mixmeta(coefs ~ 1, S = S, method = "reml"); bl <- blup(mm, vcov = TRUE)             # Called in the same way as in dlnm_two_stage.R ($blup of each area)
  tt <- Tw[area_code %in% names(res), c("area_code", ex), with = FALSE]; setnames(tt, ex, "temp")
  out <- lapply(names(res), function(a) {
    r <- res[[a]]; b <- bl[[match(a, names(res))]]$blup
    bs <- function(x) onebasis(x, fun = "ns", knots = r$knots, Boundary.knots = r$bound)
    grid <- seq(r$pct[["p01"]], r$pct[["p99"]], by = 0.1)
    mmt  <- grid[which.min(bs(grid) %*% b)]; bm <- bs(mmt)[1, ]
    ta   <- tt[area_code == a, temp]
    x    <- as.numeric(quantile(ta, PCT, na.rm = TRUE))             # Temperature (deg C)
    x    <- pmin(pmax(x, r$bound[1]), r$bound[2])
    list(x = x, lrr = drop(sweep(bs(x), 2, bm) %*% b), mmt = mmt)   # Log RR (the MMT of each area is set to 1)
  })
  names(out) <- names(res); out
}
CV <- setNames(lapply(EXPS, get_curves), LAB)

# ---- Drawing ----
dir.create("fig_exposure", showWarnings = FALSE)
png("fig_exposure/fig_curves.png", width = 2400, height = 1500, res = 300)
layout(matrix(c(1, 1, 2, 3, 1, 1, 4, 5), nrow = 2, byrow = TRUE))
par(mar = c(4.2, 4.2, 2.2, 0.8), mgp = c(2.4, 0.7, 0), cex.axis = 0.8, cex.lab = 0.9)

# (a) Median curve (percentile axis)
M <- sapply(LAB, function(e) apply(sapply(CV[[e]], `[[`, "lrr"), 1, median))     # 99 x 5
Q <- apply(sapply(CV[["E5"]], `[[`, "lrr"), 1, quantile, c(0.1, 0.9))
yl <- range(exp(M), exp(Q))
plot(NA, xlim = c(1, 99), ylim = yl, log = "y", xlab = "Percentile of area temperature", ylab = "Relative risk (vs MMT)",
     main = "(a) Median over 344 areas", font.main = 1, cex.main = 0.95, las = 1)
polygon(c(PCT * 100, rev(PCT * 100)), c(exp(Q[1, ]), rev(exp(Q[2, ]))), col = adjustcolor(COL[5], 0.15), border = NA)
abline(h = 1, col = "grey60", lty = 3)
for (k in 5:1) lines(PCT * 100, exp(M[, k]), col = COL[k], lty = LTY[k], lwd = LWD[k])
legend("top", LAB, col = COL, lty = LTY, lwd = LWD, ncol = 5, bty = "n", cex = 0.8)
mtext("Band: 10th to 90th percentile over areas (E5)", side = 1, line = 3.1, cex = 0.55, adj = 0)

# (b)-(e) Selected areas (temperature axis in deg C)
for (i in seq_along(SEL)) {
  a <- names(SEL)[i]
  xs <- lapply(LAB, function(e) CV[[e]][[a]]$x); ys <- lapply(LAB, function(e) exp(CV[[e]][[a]]$lrr))
  plot(NA, xlim = range(unlist(xs)), ylim = range(unlist(ys)), log = "y",
       xlab = expression("Temperature ("*degree*"C)"), ylab = "Relative risk", las = 1,
       main = sprintf("(%s) %s", letters[i + 1], SEL[[i]]), font.main = 1, cex.main = 0.95)
  abline(h = 1, col = "grey60", lty = 3)
  for (k in 5:1) lines(xs[[k]], ys[[k]], col = COL[k], lty = LTY[k], lwd = LWD[k])
}
dev.off()

# Reference: for each exposure, the MMT of the selected areas and the temperatures (deg C) at the 1st and 99th percentile
print(do.call(rbind, lapply(names(SEL), function(a) data.frame(area = a, name = SEL[[a]], exposure = LAB,
  mmt = sapply(LAB, function(e) CV[[e]][[a]]$mmt), p01 = sapply(LAB, function(e) CV[[e]][[a]]$x[1]),
  p99 = sapply(LAB, function(e) CV[[e]][[a]]$x[99])))), digits = 3)
