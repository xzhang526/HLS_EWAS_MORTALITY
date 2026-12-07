source("R/common.R")

make_qq <- function(p, cohort_name) {
  p <- sort(p[is.finite(p) & p >= 0 & p <= 1])
  n <- length(p)
  if (n == 0L) stop(cohort_name, " has no valid EWAS P values.")
  estimate <- median(qchisq(p, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
  # Thin display points only, keeping the most significant tail densely sampled.
  n_plot <- min(n, 5000L)
  ranks <- sort(unique(round(c(seq(1, n, length.out = n_plot),
                               exp(seq(0, log(n), length.out = n_plot))))))
  list(lambda = estimate, n = n, data = data.frame(
    Expected = -log10((ranks - 0.5) / n), Observed = -log10(pmax(p[ranks], .Machine$double.xmin))))
}
qq <- list(DFTJ = make_qq(result("ewas_dftj.csv", "P")$P, "DFTJ"),
           CKB = make_qq(result("ewas_ckb.csv", "P")$P, "CKB"))
save_table(data.frame(Cohort = names(qq), N = vapply(qq, "[[", integer(1), "n"),
                      Lambda = vapply(qq, "[[", numeric(1), "lambda")), "ewas_lambda.csv")

draw <- function() {
  par(mfrow = c(1, 2), mar = c(3.3, 3.7, 2, 0.7), mgp = c(1.9, 0.55, 0), tcl = -0.2)
  colors <- c(DFTJ = "#356C8C", CKB = "#368984")
  for (label in names(qq)) {
    obj <- qq[[label]]
    plot(obj$data, type = "n", xlab = expression(Expected ~ -log[10](italic(P))),
         ylab = expression(Observed ~ -log[10](italic(P))), cex.lab = 0.85, cex.axis = 0.8,
         main = bquote(.(label) ~~ lambda == .(formatC(obj$lambda, digits = 2, format = "f"))),
         cex.main = 0.85)
    abline(0, 1, lty = 2, col = "grey55")
    points(obj$data, pch = 16, cex = 0.32, col = colors[label])
  }
}
pdf(figure_path("Figure_2B_EWAS_QQ.pdf"), width = 5.1, height = 2.65, useDingbats = FALSE)
tryCatch(draw(), finally = dev.off())
