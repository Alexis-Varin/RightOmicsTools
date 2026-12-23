test_that("Grid_VlnPlot returns a ggplot", {
  skip_if_not_installed("Seurat")

  object <- make_baseline_seurat()
  plot <- Grid_VlnPlot(object, features = c("gene01", "gene02", "gene03"))

  expect_s3_class(plot, "ggplot")
})
