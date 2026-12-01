# Build data/fig2b.rda from the traced curves, see fig2b_digitize.py
#
# Solid lines are constant Ga (x), from top 0.0 to bottom 0.7. The figure's
# own labels name them y, swapped against the paper's text and eq. (4); only
# the constant Ga reading fits the model (median 2 meV vs 0.2-1.1 eV).
# Dashed lines are constant Al, their value is not assigned.
tr <- jsonlite::fromJSON("data-raw/fig2b_traced.json", simplifyVector = FALSE)
to_df <- function(lines, curve, value) {
  do.call(rbind, lapply(seq_along(lines), function(k) {
    p <- do.call(rbind, lapply(lines[[k]], unlist))
    data.frame(curve = curve, line = k, Ga = value(k),
               strain = p[, 1] / 100, Eg = p[, 2])
  }))
}
fig2b <- rbind(to_df(tr$solid, "constant Ga", function(k) 0.1 * (k - 1)),
               to_df(tr$dashed, "constant Al", function(k) NA_real_))
save(fig2b, file = "data/fig2b.rda", compress = "bzip2")
