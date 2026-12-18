#' Downsample a Seurat object
#'
#' Make a compact function with one subset command only because subset still
#' leads to errors for unknown reason in some subsequent functions
#' with seurat object, sometimes.
#'
#' @param obj A Seurat object.
#' @param downsample A positive numeric scalar or named numeric vector. Values
#'   in (0, 1] specify the proportion of cells to retain; values > 1 must be
#'   whole numbers and specify the number of cells to retain, capped at the
#'   number available. Proportions are rounded down to whole cells. An unnamed
#'   scalar applies to all cells, or separately to each group if `group` is set.
#'   A named vector requires `group`; its names identify group levels and may
#'   cover any subset of levels. Unlisted levels retain all their cells. Names
#'   must be nonempty and unique. Names absent from `group` are ignored with a
#'   message. Counts and proportions can be mixed in a named vector.
#' @param group Optional single metadata column name used for stratified
#'   sampling. Required for named `downsample` values. Names are matched to
#'   factor levels, or to the values of a non-factor column.
#' @param nhvf downsample to n variable features (RNA assay), var features
#'  are calculated before any downsampling or cell removal.
#' @param recreate_RNA_assay sometimes LogMap in `seurat@assays[["RNA"]]@cells`
#'  is not subsetted. Force this by recreating RNA assay.
#' @param features features retain when subsetting, joined with nhvf if provided
#' @param cells_in cells to keep (before downsampling)
#' @param cells_ex cells to exclude (before downsampling)
#'
#' @returns A downsampled Seurat object.
#'
#' @export
#'
#' @examples
#'\dontrun{
#' so02 <- downsample_seurat(so2, downsample = 300,
#'                           recreate_RNA_assay = T,
#'                           nhvf = 200, features = "CD3E",
#'                           cells_in = cells2(subset2(so2, !pca14_rna900_snn_res_0.1 %in% c("06", "07"))))
#'
#' # Retain half of the T cells and up to 100 B cells; keep other groups intact.
#' so02 <- downsample_seurat(so2, downsample = c("T cell" = 0.5, "B cell" = 100),
#'                           group = "cell_type")
#'
#' # Downsample just one group.
#' so02 <- downsample_seurat(so2, downsample = c("T cell" = 0.5),
#'                           group = "cell_type")
#' }
downsample_seurat <- function(obj,
                              downsample = 1,
                              group = NULL,
                              nhvf = NULL,
                              features = NULL,
                              cells_in = NULL,
                              cells_ex = NULL,
                              recreate_RNA_assay = F) {

  stopifnot(inherits(obj, "Seurat"))

  if (!is.numeric(downsample) || !is.null(dim(downsample)) ||
      !length(downsample) || any(!is.finite(downsample)) || any(downsample <= 0)) {
    stop("'downsample' must be a nonempty numeric vector of finite, positive values.",
         call. = FALSE)
  }
  if (any(downsample > 1 & downsample != floor(downsample))) {
    stop("'downsample' values greater than 1 must be whole numbers of cells.",
         call. = FALSE)
  }

  named_downsample <- !is.null(names(downsample))
  if (named_downsample) {
    if (anyNA(names(downsample)) || any(!nzchar(names(downsample))) ||
        anyDuplicated(names(downsample))) {
      stop("'downsample' names must be non-missing, nonempty, and unique.", call. = FALSE)
    }
    if (is.null(group)) {
      stop("'group' is required when 'downsample' is named.", call. = FALSE)
    }
  } else if (length(downsample) != 1L) {
    stop("'downsample' must be a scalar or a fully named vector.", call. = FALSE)
  }

  meta <- obj@meta.data
  if (!is.null(group)) {
    if (!is.character(group) || length(group) != 1L || is.na(group) ||
        !nzchar(group) || !group %in% colnames(meta)) {
      stop("'group' must name a single column in 'obj@meta.data'.", call. = FALSE)
    }
  }

  if (!named_downsample && downsample == 1 && is.null(nhvf) &&
      is.null(features) && is.null(cells_in) && is.null(cells_ex) &&
      !recreate_RNA_assay) {
    return(obj)
  }

  if (named_downsample) {
    group_levels <- if (is.factor(meta[[group]])) {
      levels(meta[[group]])
    } else {
      unique(as.character(meta[[group]]))
    }
    unknown <- setdiff(names(downsample), group_levels)
    if (length(unknown)) {
      message("Ignoring 'downsample' names not found in '", group, "': ",
              paste(unknown, collapse = ", "))
      downsample <- downsample[!names(downsample) %in% unknown]
    }
  }

  if (!is.null(nhvf)) {
    # what if SCT is default assay?
    obj <- Seurat::FindVariableFeatures(obj, nfeature = nhvf)
    nhvf <- Seurat::VariableFeatures(obj)
  }

  if (!is.null(cells_in)) {
    meta <- meta[cells_in, , drop = FALSE]
  }
  if (!is.null(cells_ex)) {
    meta <- meta[!rownames(meta) %in% cells_ex, , drop = FALSE]
  }

  if (named_downsample) {
    keep <- rep(TRUE, nrow(meta))
    for (level in names(downsample)) {
      indices <- which(as.character(meta[[group]]) %in% level)
      target <- downsample[[level]]
      n <- if (target <= 1) floor(length(indices) * target) else min(length(indices), target)
      if (n == length(indices)) next
      keep[indices] <- FALSE
      keep[indices[sample.int(length(indices), size = n)]] <- TRUE
    }
    cells <- rownames(meta)[keep]
  } else if (downsample == 1) {
    cells <- rownames(meta)
  } else if (downsample < 1) {
    cells <- rownames(dplyr::slice_sample(meta, prop = downsample, by = dplyr::all_of(group)))
  } else {
    cells <- rownames(dplyr::slice_sample(meta, n = downsample, by = dplyr::all_of(group)))
  }

  obj <- tryCatch(expr = {
    subset2(obj, cells = cells, features = unique(c(nhvf, features)))
  },
  error = function(err) {
    return(NULL)
  })
  if (is.null(obj)) {
    return(NULL)
  }


  if (recreate_RNA_assay) {
    assaymeta <- obj@assays[["RNA"]]@meta.data
    layers <- names(obj@assays[["RNA"]]@layers)
    if ("counts" %in%  layers && "data" %in% layers) {
      obj@assays[["RNA"]] <- SeuratObject::CreateAssay5Object(counts = get_layer(obj, layer = "counts"),
                                                              data = get_layer(obj))
    } else if ("counts" %in% layers) {
      obj@assays[["RNA"]] <- SeuratObject::CreateAssay5Object(counts = get_layer(obj, layer = "counts"),
                                                              data = NULL)
    } else if ("data" %in% layers) {
      obj@assays[["RNA"]] <- SeuratObject::CreateAssay5Object(counts = NULL,
                                                              data = get_layer(obj))
    } else {
      message("RNA assay not recreated.")
    }
    obj@assays[["RNA"]]@meta.data <- assaymeta
  }

  return(obj)
}
