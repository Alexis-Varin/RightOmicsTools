make_baseline_seurat <- function() {
  set.seed(20261222)
  counts <- matrix(
    stats::rpois(20L * 60L, lambda = 3),
    nrow = 20L,
    ncol = 60L,
    dimnames = list(sprintf("gene%02d", seq_len(20L)), sprintf("cell%02d", seq_len(60L)))
  )
  counts <- methods::as(counts, "dgCMatrix")
  object <- Seurat::CreateSeuratObject(counts = counts)
  metadata <- data.frame(
    cluster = factor(rep(c("A", "B", "C"), each = 20L), levels = c("A", "B", "C")),
    condition = factor(rep(rep(c("control", "treated"), each = 10L), 3L), levels = c("control", "treated")),
    row.names = colnames(object)
  )
  object <- SeuratObject::AddMetaData(object, metadata = metadata)
  SeuratObject::Idents(object) <- "cluster"
  Seurat::NormalizeData(object, verbose = FALSE)
}
