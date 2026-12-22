test_that("Cell_Heatmap returns expression data and draws a heatmap", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("ComplexHeatmap")

  object <- make_baseline_seurat()
  features <- c("gene01", "gene02", "gene03")
  values <- Cell_Heatmap(object, features = features, output.data = TRUE, scale = FALSE)
  expect_true(is.matrix(values))
  expect_equal(nrow(values), length(features))
  expect_equal(ncol(values), ncol(object))
  expect_setequal(rownames(values), features)

  plot <- Cell_Heatmap(
    object, features = features, output.data = FALSE,
    shuffle.cells = FALSE, cluster.cells = FALSE, cluster.features = FALSE
  )
  expect_s4_class(plot, "HeatmapList")
})
