source("R/common.R")
required_packages("UpSetR")

d <- result("lifestyle_components_full.csv", c("CpG", "Component", "P"))
probes <- unique(d$CpG)
sets <- setNames(lapply(lifestyle, function(component) {
  as.integer(probes %in% d$CpG[which(d$Component == component & d$P < .05)])
}), unname(lifestyle_names[lifestyle]))
membership <- as.data.frame(sets, check.names = FALSE)
if (!any(as.matrix(membership))) stop("No lifestyle component associations pass nominal P < 0.05.")
smoking_only <- membership$Smoking == 1L & rowSums(membership) == 1L
highlight <- if (any(smoking_only)) {
  list(list(query = UpSetR::intersects, params = list("Smoking"), color = "#3B8BC2", active = TRUE))
}
pdf(figure_path("Figure_3A_lifestyle_UpSet.pdf"), width = 5.4, height = 3.5)
tryCatch({
  p <- UpSetR::upset(membership, sets = names(sets), nsets = length(sets),
                     keep.order = TRUE, order.by = "freq", nintersects = 15,
                     queries = highlight,
                     mainbar.y.label = "Intersection size", sets.x.label = "Significant CpGs",
                     main.bar.color = "#343C48", sets.bar.color = "#343C48")
  print(p, newpage = FALSE)
}, finally = dev.off())
