# Fig. 2(b) of Minch et al. 1999: digitized curves vs AlInGaAs model.
# Run from the repo root: Rscript graph/fig2b_comparison.R
library(ingaasp2rcpp)
data("fig2b")

ga_vals <- seq(0, 0.7, 0.1)
blues <- colorRampPalette(c("#9ecae1", "#08306b"))(length(ga_vals))
ink <- "#222222"; muted <- "#777777"; grid_col <- "#e6e6e6"

# model line with one fraction fixed, the other from 0 to its limit
ga_line <- function(ga) modAQ_EgStrain(ga, seq(0, 1 - ga, length.out = 400))
al_line <- function(al) modAQ_EgStrain(seq(0, 1 - al, length.out = 400), al)

# residual: digitized Eg minus model Eg on the same constant Ga line, same strain
model_on_ga <- function(ga, s) vapply(s, function(e) {
  f <- function(z) AQ_eps_xz_f1(ga, z) - e
  if (f(0) * f(1 - ga) > 0) return(NA_real_)
  AQ_Eg_XZ(ga, uniroot(f, c(0, 1 - ga), tol = 1e-12)$root)
}, 0)
sol <- fig2b[fig2b$curve == "constant Ga", ]
sol$res <- sol$Eg - unlist(lapply(split(sol, sol$Ga), function(d) model_on_ga(d$Ga[1], d$strain)))[order(order(sol$Ga))]

png("graph/fig2b_digitized_vs_calculated.png", width = 1600, height = 1500, res = 170)
layout(matrix(1:2), heights = c(2.2, 1))
par(mar = c(4, 4.5, 3, 5.5), mgp = c(2.6, 0.7, 0), las = 1, col.axis = ink, fg = muted)

plot(NA, xlim = c(-2, 2), ylim = c(0.5, 2), xaxs = "i", yaxs = "i",
     xlab = "Strain (%), + tensile", ylab = "Eg (eV)",
     main = "AlInGaAs on InP, Fig. 2(b): digitized vs calculated", font.main = 1, col.main = ink)
abline(h = seq(0.5, 2, 0.25), v = seq(-2, 2, 0.5), col = grid_col)
for (al in ga_vals) { m <- al_line(al); lines(100 * m[, 1], m[, 2], lty = 2, lwd = 1.2, col = muted) }
for (k in seq_along(ga_vals)) { m <- ga_line(ga_vals[k]); lines(100 * m[, 1], m[, 2], lwd = 2.2, col = blues[k]) }
points(100 * fig2b$strain, fig2b$Eg, pch = 16, cex = 0.25, col = ink)
# direct labels where each constant Ga line leaves the plot on the right or top
for (k in seq_along(ga_vals)) {
  m <- ga_line(ga_vals[k]); m <- m[100 * m[, 1] <= 2 & m[, 2] <= 2, , drop = FALSE]
  e <- m[which.max(m[, 1]), ]
  text(100 * e[1], e[2], sprintf("Ga %.1f", ga_vals[k]), pos = 4, xpd = NA, cex = 0.75, col = ink)
}
legend("topleft", bty = "n", cex = 0.8, text.col = ink, inset = c(0.01, 0.02),
       legend = c("calculated, constant Ga", "calculated, constant Al 0.0-0.7", "digitized from the paper"),
       lty = c(1, 2, NA), lwd = c(2.2, 1.2, NA), pch = c(NA, NA, 16), pt.cex = 0.8,
       col = c(blues[5], muted, ink))

par(mar = c(4, 4.5, 2.5, 5.5))
plot(NA, xlim = c(-2, 2), ylim = c(-15, 15), xaxs = "i",
     xlab = "Strain (%), + tensile", ylab = "digitized - calculated (meV)",
     main = "Residual on constant Ga lines", font.main = 1, col.main = ink)
rect(-2, -4.4, 2, 4.4, col = "#f0f0f0", border = NA)
abline(h = 0, col = muted); abline(v = seq(-2, 2, 0.5), col = grid_col)
points(100 * sol$strain, 1000 * sol$res, pch = 16, cex = 0.35, col = blues[match(round(sol$Ga, 1), ga_vals)])
text(-1.97, -12.5, "grey band: 1 pixel of the scan", adj = c(0, 0.5), cex = 0.7, col = muted)
mtext(sprintf("median |residual| %.1f meV, max %.1f meV, %d points",
              1000 * median(abs(sol$res), na.rm = TRUE), 1000 * max(abs(sol$res), na.rm = TRUE),
              sum(!is.na(sol$res))), side = 3, line = 0.1, cex = 0.7, col = muted)
dev.off()
