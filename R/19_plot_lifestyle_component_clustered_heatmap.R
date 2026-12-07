source("R/common.R")
required_packages("pheatmap")

d <- result("lifestyle_components_never.csv", c("CpG", "Component", "Estimate", "P", "FDR"))
probes <- unique(d$CpG)
components <- setdiff(lifestyle, "Smoking")
make_matrix <- function(column) {
  out <- matrix(NA_real_, nrow = length(components), ncol = length(probes),
                dimnames = list(unname(lifestyle_names[components]), probes))
  out[cbind(match(d$Component, components), match(d$CpG, probes))] <- d[[column]]
  out
}
beta <- make_matrix("Estimate")
nominal <- make_matrix("P")
adjusted <- make_matrix("FDR")
stars <- matrix("", nrow(beta), ncol(beta))
stars[which(nominal < 0.05)] <- "*"
stars[which(adjusted < 0.05)] <- "**"
if (any(!is.finite(beta))) stop("Complete component coefficients are required for this clustered heatmap.")
limit <- max(abs(beta))
if (limit == 0) limit <- 1
# Euclidean distance and complete linkage match the analysis figure.
pheatmap::pheatmap(
  beta, color = colorRampPalette(c("#2F6C8E", "white", "#B64B4B"))(101L),
  breaks = seq(-limit, limit, length.out = 102L),
  cluster_rows = hclust(dist(beta), method = "complete"),
  cluster_cols = if (ncol(beta) > 1L) hclust(dist(t(beta)), method = "complete") else FALSE,
  display_numbers = stars, number_color = "black", fontsize_number = 5,
  fontsize_row = 6.5, fontsize_col = 5, angle_col = "90", border_color = NA,
  legend_breaks = c(-limit, 0, limit), legend_labels = sprintf("%.3g", c(-limit, 0, limit)),
  treeheight_row = 12, treeheight_col = 12,
  filename = figure_path("Figure_3D_lifestyle_clustered_heatmap.pdf"),
  width = 5.3, height = 2.25
)
