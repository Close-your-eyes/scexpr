#' Detect outliers within cell clusters
#'
#' Split a Seurat object's cell embeddings by a metadata column and apply
#' outlier detection separately to each group.
#'
#' @param obj A Seurat object containing cell embeddings and metadata.
#' @param reduction Character scalar specifying the reduction to use.
#'   Defaults to the last reduction stored in the object.
#' @param meta_col Character scalar naming the metadata column defining
#'   cell groups. If `NULL`, all cells are treated as one group.
#' @param methods Character vector specifying the outlier detection methods
#'   to use. Must contain methods supported by [brathering::outlier()].
#'   Defaults to `c("Seurat", "mahalanobis", "mvoutlier")`.
#' @param ... Additional arguments passed to `outlier()`.
#'
#' @returns A data frame combining the outlier detection results across
#'   groups. All columns are converted to character.
#'
#' @seealso [brathering::outlier()]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' outlier_by_cluster(
#'   obj,
#'   reduction = "pca",
#'   meta_col = "seurat_clusters",
#'   methods = "mahalanobis"
#' )
#' }
outlier_by_cluster <- function(obj,
                               reduction = rev(names(obj@reductions))[1],
                               meta_col = NULL,
                               methods = c("Seurat", "mahalanobis", "mvoutlier"),
                               ...) {

  stopifnot(inherits(obj, "Seurat"))
  stopifnot(reduction %in% names(obj@reductions))
  stopifnot(meta_col %in% names(obj@meta.data))
  match.arg(methods, unlist(as.list(formals(brathering::outlier)$methods)[-1]), several.ok = T)

  embed <- obj@reductions[[reduction]]@cell.embeddings

  if (is.null(meta_col)) {
    group <- rep("1", nrow(embed))
  } else{
    group <- obj@meta.data[[meta_col]]
  }


  embed <- brathering::split_mat(embed, group)

  outdf <- purrr::map_dfr(embed, function(x) outlier(df = x, methods = methods, ...) |>
                            as.data.frame() |>
                            dplyr::mutate(dplyr::across(dplyr::everything(),
                                                        ~as.character(.x)))
  )
  return(outdf)
}
