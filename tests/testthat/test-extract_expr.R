genes <- c("gene01", "gene02", "gene03")

test_that("extract_expr returns a features x cells matrix matching the layer", {
  object <- make_baseline_seurat()
  res <- extract_expr(object, features = genes)

  expected <- as.matrix(SeuratObject::LayerData(object, assay = "RNA", layer = "data")[genes, ])
  expect_equal(res$expr, expected)
  expect_identical(rownames(res$meta), colnames(object))
  expect_identical(as.character(res$meta$group), as.character(object$cluster))
  expect_identical(res$ident.1, c("A", "B", "C"))
  expect_identical(res$ident.2, "none")
  expect_identical(res$ident.3, res$ident.1)
  expect_null(res$split.by)
})

test_that("extract_expr selects and orders identities", {
  object <- make_baseline_seurat()

  expect_identical(extract_expr(object, features = genes, order.idents = "reverse")$ident.1, c("C", "B", "A"))
  expect_identical(extract_expr(object, features = genes, order.idents = c(2, 3, 1))$ident.1, c("B", "C", "A"))
  expect_identical(extract_expr(object, features = genes, idents = c("A", "C"), order.idents = c("C", "A"))$ident.1, c("C", "A"))
  expect_identical(extract_expr(object, features = genes, group.by = "condition")$ident.1, c("control", "treated"))
  expect_message(extract_expr(object, features = genes, idents = c("A", "B", "Z")), "were not found:\nZ")
  expect_error(extract_expr(object, features = genes, idents = "Z"), "supplied to idents were found")
  expect_error(extract_expr(object, features = genes, order.idents = c("A", "B")), "order.idents needs to be")
  expect_error(extract_expr(object, features = genes, idents = "A"), "Only one identity")
  expect_identical(extract_expr(object, features = genes, idents = "A", min.idents = 1)$ident.1, "A")
})

test_that("extract_expr splits identities", {
  object <- make_baseline_seurat()
  res <- extract_expr(object, features = genes, split.by = "condition", order.split = "reverse")

  expect_identical(res$ident.2, c("treated", "control"))
  expect_identical(res$ident.3, c("A in treated", "A in control", "B in treated", "B in control", "C in treated", "C in control"))
  expect_identical(res$meta$group, paste(object$cluster, "in", object$condition))
  expect_identical(rownames(res$expr), genes)

  expect_message(res <- extract_expr(object, features = genes, split.by = "absent"), "data will not be split")
  expect_null(res$split.by)
  expect_identical(res$ident.3, c("A", "B", "C"))
})

test_that("extract_expr handles missing features, assays and layers", {
  object <- make_baseline_seurat()

  res <- extract_expr(object, features = c("gene01", "absent"))
  expect_identical(rownames(res$expr), "gene01")
  expect_identical(res$features.removed, "absent")
  expect_identical(dim(extract_expr(object, features = "absent")$expr), c(0L, 60L))

  expect_message(res <- extract_expr(object, features = genes, assay = "absent"), "using 'RNA' instead")
  expect_identical(res$assay, "RNA")
  expect_message(res <- extract_expr(object, features = genes, layer = "absent"), "using 'data' instead")
  expect_identical(res$layer, "data")
})
