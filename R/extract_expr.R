# Internal generic shared by DotPlot_Heatmap, Cell_Heatmap and Grid_VlnPlot.
# Fetches the expression of features and resolves the identities to display.
#
# Returns a list:
#   expr              features x cells matrix (0 rows if no feature was found)
#   meta              data.frame, one row per cell: ident, group and, if split, split
#                     (group is ident, or 'ident in split' if split)
#   ident.1           ordered identities
#   ident.2           ordered split identities, 'none' if not split
#   ident.3           ordered groups to display
#   split.by          NULL if not split or if the metadata was not found
#   assay, layer      after fallback
#   features.removed  features which were not found
#
# Cells are not filtered by idents or split.idents, this is left to each function.
extract_expr = function(object, ...) {
  UseMethod("extract_expr")
}

#' @import Seurat
#' @import SeuratObject
#' @export
#' @noRd
extract_expr.Seurat = function(object,
                               assay = "RNA",
                               layer = "data",
                               features,
                               group.by = NULL,
                               split.by = NULL,
                               idents = NULL,
                               split.idents = NULL,
                               order.idents = NULL,
                               order.split = NULL,
                               min.idents = 2,
                               ...) {

  if (isFALSE(any(Assays(object) %in% assay))) {
    message("Assay '",assay,"' was not found in the Seurat object, using 'RNA' instead")
    assay = "RNA"
  }

  if (isFALSE(any(Layers(object[[assay]]) %in% layer))) {
    if (isTRUE(any(Layers(object[[assay]]) %in% "data"))) {
      message("Layer '",layer,"' was not found in the Seurat object's '",assay,"' assay, using 'data' instead")
      layer = "data"
    }
    else {
      message("Layer '",layer,"' was not found in the Seurat object's '",assay,"' assay, using 'counts' instead")
      layer = "counts"
    }
  }

  if (is.character(group.by)) {
    Idents(object) = group.by
  }

  ident.1 = select_idents(levels(Idents(object)), idents, order.idents, "idents", "order.idents")
  if (length(ident.1) < min.idents & is.null(split.by)) {
    stop("Only one identity in the active.ident identity, cannot compare features expression", call. = FALSE)
  }

  if (is.character(split.by)) {
    vars = c("ident", split.by, features)
  }
  else {
    vars = c("ident", features)
  }
  DefaultAssay(object) = assay
  data = suppressWarnings(FetchData(object = object, vars = vars, layer = layer))
  features.removed = setdiff(features, colnames(data))

  ident.2 = "none"
  ident.3 = ident.1
  if (is.character(split.by)) {
    if (!split.by %in% colnames(data)) {
      message("The split.by identity was not found in the meta.data slot, data will not be split")
      split.by = NULL
    }
    else {
      Idents(object) = split.by
      ident.2 = select_idents(levels(Idents(object)), split.idents, order.split, "split.idents", "order.split")
      ident.3 = paste(rep(ident.1, each = length(ident.2)), "in", rep(ident.2, times = length(ident.1)))
    }
    if (length(ident.3) == 1) {
      stop("Only one identity in the active.ident and split.by identities, cannot compare features expression", call. = FALSE)
    }
  }

  meta = data.frame(ident = data$ident, group = data$ident, row.names = rownames(data))
  if (is.character(split.by)) {
    meta$split = data[ , 2]
    meta$group = paste(data$ident, "in", data[ , 2])
    data[ , 2] = NULL
  }
  data$ident = NULL

  return(list(expr = t(as.matrix(data)),
              meta = meta,
              ident.1 = ident.1,
              ident.2 = ident.2,
              ident.3 = ident.3,
              split.by = split.by,
              assay = assay,
              layer = layer,
              features.removed = features.removed))
}

# Subsets then orders identities, idents.arg and order.arg are the names of the
# parameters to display in messages
select_idents = function(ident, idents, order.idents, idents.arg, order.arg) {

  if (is.character(idents)) {
    ident = ident[ident %in% idents]
    if (length(ident) == 0) {
      stop("None of the identities supplied to ",idents.arg," were found", call. = FALSE)
    }
    if (length(ident) < length(idents)) {
      message("The following identities supplied to ",idents.arg," were not found:\n", paste0(setdiff(idents, ident), collapse = ", "))
    }
  }
  if (is.character(order.idents) | is.numeric(order.idents)) {
    if (length(order.idents) == length(ident)) {
      if (is.character(order.idents)) {
        ident = ident[order(match(ident, order.idents))]
      }
      else {
        ident = ident[order.idents]
      }
    }
    else {
      if (length(order.idents) == 1 & any(order.idents == "reverse")) {
        ident = rev(ident)
      }
      else {
        stop(order.arg," needs to be 'reverse' or a character/numeric vector of same length as the number of identities", call. = FALSE)
      }
    }
  }
  return(ident)
}
