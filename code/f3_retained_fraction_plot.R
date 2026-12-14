## Figure 3 - retained fraction of the log hazard ratio, by design and reference frame.
## Estimates and intervals: Sections 3.5 and the note to Supplementary Table S12.
## CHARLS values were re-derived on 2026-12-14 from cohort_w.rds (see retained_boot.R);
## point estimates reproduce exactly, percentile limits to within five points.

designs <- c("CHARLS\nbackward", "CHARLS\nforward", "HRS\nbackward", "HRS\nforward")
est_m <- c(73, 110, 160, 185); lo_m <- c(27, 70, NA, NA); hi_m <- c(170, 194, NA, NA)
est_n <- c(55,  65, 103, 122); lo_n <- c(10, 29, NA, NA); hi_n <- c(120, 103, NA, NA)
is_ch <- c(TRUE, TRUE, FALSE, FALSE)

COL_M <- "#1F3B63"; COL_N <- "#8C4A2F"; GREY <- "#8A8A8A"

draw <- function() {
  par(mar = c(3.05, 2.55, 1.15, 0.20), mgp = c(1.50, 0.38, 0), tcl = -0.18,
      cex.axis = 0.68, cex.lab = 0.70, las = 1, family = "sans", lend = 1)
  plot(NA, xlim = c(0.55, 5.22), ylim = c(0, 216), axes = FALSE, xlab = "", ylab = "")
  rect(0.55, 0, 5.22, 100, col = "#F1F1F1", border = NA)
  abline(h = 100, lty = 2, lwd = 1.0, col = GREY)
  axis(2, at = seq(0, 200, 50), col = GREY, col.axis = "black", padj = 0.5)
  axis(1, at = 1:4, labels = designs, col = GREY, lwd = 1.0, padj = 0.40)
  mtext("Retained fraction of the log hazard ratio (%)", side = 3, line = 0.10,
        adj = 0, cex = 0.66, col = "#222222")
  text(5.14, 103, "no change", adj = c(1, 0), cex = 0.56, col = "#4D4D4D")

  off <- 0.150
  for (i in 1:4) {
    x1 <- i - off
    if (!is.na(lo_m[i])) arrows(x1, lo_m[i], x1, hi_m[i], angle = 90, code = 3,
                                length = 0.020, lwd = 1.02, col = COL_M)
    points(x1, est_m[i], pch = if (is_ch[i]) 16 else 0, cex = if (is_ch[i]) 0.82 else 0.94,
           lwd = 1.12, col = COL_M, bg = "white")
    text(x1, min(if (!is.na(hi_m[i])) hi_m[i] else est_m[i], 200) + 5.0, est_m[i],
         cex = 0.58, col = COL_M, adj = c(0.5, 0))
    x2 <- i + off
    if (!is.na(lo_n[i])) arrows(x2, lo_n[i], x2, hi_n[i], angle = 90, code = 3,
                                length = 0.020, lwd = 1.02, col = COL_N)
    points(x2, est_n[i], pch = if (is_ch[i]) 16 else 0, cex = if (is_ch[i]) 0.82 else 0.94,
           lwd = 1.12, col = COL_N, bg = "white")
    if (is.na(hi_n[i]) && abs(est_n[i] - 100) < 15) {
      text(x2, est_n[i] - 6, est_n[i], cex = 0.58, col = COL_N, adj = c(0.5, 1))
    } else {
      text(x2, min(if (!is.na(hi_n[i])) hi_n[i] else est_n[i], 200) + 5.0, est_n[i],
           cex = 0.58, col = COL_N, adj = c(0.5, 0))
    }
  }
  text(4.42, 140, "definition-matched\nframe", adj = c(0, 0.5), cex = 0.62, col = COL_M)
  text(4.42,  78, "never-low\nframe",           adj = c(0, 0.5), cex = 0.62, col = COL_N)
  mtext("Filled: CHARLS, 95% bootstrap interval.   Open: HRS, point estimate only, no interval computable.",
        side = 1, line = 1.95, cex = 0.545, col = "#333333", adj = 0)
  box(col = GREY, lwd = 0.85)
}

W <- 6.535; H <- 2.834   # 166 x 72 mm
OUT <- Sys.getenv("FIG_OUT", unset = "figures")
dir.create(OUT, showWarnings = FALSE)
cairo_pdf(file.path(OUT, "Figure_3.pdf"), width = W, height = H, family = "Arial")
draw(); dev.off()
png(file.path(OUT, "Figure_3_preview.png"), width = W, height = H, units = "in",
    res = 260, type = "cairo", family = "Arial")
draw(); dev.off()
tiff(file.path(OUT, "Figure_3.tif"), width = W, height = H, units = "in",
     res = 1000, type = "cairo", compression = "lzw", family = "Arial")
draw(); dev.off()
cat("rendered", format(Sys.time()), "\n")
