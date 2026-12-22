test_that("DotPlot_Heatmap returns baseline aggregated expression and percent matrices", {
  skip_if_not_installed("Seurat")
  skip_if_not_installed("ComplexHeatmap")

  object <- make_baseline_seurat()
  features <- c("gene01", "gene02", "gene03")
  result <- DotPlot_Heatmap(
    object, features = features, output.data = TRUE, scale = FALSE,
    cluster.idents = FALSE, cluster.features = FALSE
  )

  expect_type(result, "list")
  expect_named(result, c("Expression", "Percent"))
  expect_true(is.matrix(result$Expression))
  expect_true(is.matrix(result$Percent))
  expect_identical(dim(result$Expression), c(3L, 3L))
  expect_identical(dim(result$Percent), c(3L, 3L))
  expect_true(all(result$Percent >= 0 & result$Percent <= 1))

  data <- SeuratObject::LayerData(object, assay = "RNA", layer = "data")
  idents <- SeuratObject::Idents(object)
  expected <- vapply(levels(idents), function(group) {
    cells <- names(idents)[idents == group]
    log1p(rowMeans(expm1(data[features, cells, drop = FALSE])))
  }, numeric(length(features)))
  expected <- t(expected)
  rownames(expected) <- levels(idents)
  colnames(expected) <- features
  expect_equal(result$Expression, round(expected, 4), tolerance = 1e-4)

  split_result <- DotPlot_Heatmap(
    object, features = features, split.by = "condition", output.data = TRUE,
    scale = FALSE, separate.split = TRUE, cluster.idents = FALSE,
    cluster.features = FALSE
  )
  expect_type(split_result, "list")
  expect_named(split_result, c("Expression", "Percent"))
  expect_true(is.matrix(split_result$Expression))
  expect_true(is.matrix(split_result$Percent))
  expect_identical(dim(split_result$Expression), c(3L, 6L))
  expect_identical(dim(split_result$Percent), c(3L, 6L))
  expect_true(all(split_result$Percent >= 0 & split_result$Percent <= 1))

  # Hardcoded on purpose: a snapshot test should not recompute expectations.
  expected_cols <- c(
    "gene01_control", "gene02_control", "gene03_control",
    "gene01_treated", "gene02_treated", "gene03_treated"
  )
  expect_setequal(colnames(split_result$Expression), expected_cols)
  expect_setequal(colnames(split_result$Percent), expected_cols)
})
