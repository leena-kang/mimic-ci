# Usage: Rscript --vanilla R/dag.R (from any directory). Writes figures/dag.png in this repository.
# Uses base R graphics only; needs no data or packages from R/setup.R.
script <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
if (length(script)) setwd(dirname(dirname(normalizePath(script[1]))))
stopifnot(file.exists("R/cohort.R"))  # repository root
dir.create("figures", showWarnings = FALSE)
png("figures/dag.png", width = 1800, height = 850, res = 150)
par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
panel <- function(title) {
  plot.new(); plot.window(xlim = c(0, 10), ylim = c(0, 10))
  title(main = title, cex.main = 1.1)
}
node <- function(x, y, label, width = 2.1, height = 1, conditioned = FALSE) {
  rect(x - width / 2, y - height / 2, x + width / 2, y + height / 2,
       col = if (conditioned) "#F6D5B8" else "#E6EFF5", border = "#334455", lwd = 1.5)
  if (conditioned) rect(x - width / 2 + .06, y - height / 2 + .06,
                        x + width / 2 - .06, y + height / 2 - .06)
  text(x, y, label, cex = .9)
}
edge <- function(x0, y0, x1, y1) arrows(x0, y0, x1, y1, length = .10, lwd = 1.6)
panel("A. Working DAG within the selected cohort")
edge(3.4, 7.8, 2.1, 5.6); edge(6.6, 7.8, 7.9, 5.6)
edge(3.15, 5, 6.85, 5)
edge(2.6, 4.5, 4.1, 2.8); edge(5.9, 2.8, 7.4, 4.5)
node(5, 8.5, "Z: age, sex, prior\ncomorbidity / history", width = 5, height = 1.4)
node(2, 5, "BMI (X)"); node(8, 5, "Death (Y)")
node(5, 2.2, "SOFA (mediator)\nnot adjusted", width = 3.2, height = 1.2)
text(5, .6, "Working assumption: Z suffices for confounding control.", cex = .78)
panel("B. Threat from selection and unmeasured illness")
edge(3.3, 8, 6.85, 8); edge(3.1, 7.55, 6.5, 5.55)
edge(3.1, 7.4, 6.5, 2.45); edge(2, 7.35, 2, 3.55)
edge(3.15, 3, 6.85, 7.55); edge(3.15, 3, 6.5, 4.9)
edge(3.15, 2.65, 6.5, 2.15)
node(2, 8, "Unmeasured U", width = 2.6, height = 1.2)
node(2, 3, "BMI (X)")
node(8, 8, "Death (Y)")
node(8, 5, "ICU admission S\nconditioned on", width = 2.9, height = 1.4, conditioned = TRUE)
node(8, 2, "BMI recording R\nconditioned on", width = 2.9, height = 1.4, conditioned = TRUE)
text(5, .4, "Double borders mark selected variables; U may also confound BMI/death.", cex = .72)
dev.off()
