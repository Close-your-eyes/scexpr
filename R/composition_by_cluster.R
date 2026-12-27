#' Compare cluster composition across groups
#'
#' Calculate cluster composition separately for each group and compare groups
#' using boxplots with individual points, faceted by cluster.
#'
#' @param obj A Seurat object containing the required columns in `meta.data`.
#' @param xvar Character scalar naming the metadata column defining the
#'   categories displayed on the x-axis.
#' @param clustervar Character scalar naming the metadata column containing
#'   cluster assignments. Must be character or factor.
#' @param groupvar Character scalar naming the metadata column defining
#'   independent groups, typically samples. Defaults to `"orig.ident"`.
#' @param yvar Character scalar. Use `"rel"` to plot the fraction of cells
#'   assigned to each cluster within each combination of `groupvar` and `xvar`.
#'   Any other value plots `fill_total`, the total number of cells in that
#'   combination across all clusters.
#'
#' @details
#' Composition is calculated with [composition_barplot()] separately for each
#' group. Relative values are fractions between zero and one.
#'
#' In count mode, `fill_total` is repeated across cluster facets; it is not the
#' cluster-specific count `n`. Missing cluster-category combinations are not
#' explicitly completed with zeros. Each facet uses its own y-axis scale.
#'
#' @returns A named list containing:
#' \describe{
#'   \item{data}{A tibble combining the composition summaries for all groups,
#'     including the group identifier, cluster and category columns, counts
#'     (`n`), totals (`x_total`, `fill_total`), relative frequencies
#'     (`x_rel`, `fill_rel`), and plotting columns from
#'     [composition_barplot()].}
#'   \item{plot}{A ggplot object with boxplots and individual points,
#'     faceted by cluster.}
#' }
#'
#' @seealso [composition_barplot()]
#' @export
#'
#' @examples
#' \dontrun{
#' result <- composition_by_cluster(
#'   obj,
#'   xvar = "condition",
#'   clustervar = "seurat_clusters",
#'   groupvar = "orig.ident"
#' )
#' result$plot
#' result$data
#' }
composition_by_cluster <- function(obj,
                                   xvar,
                                   clustervar,
                                   groupvar = "orig.ident",
                                   yvar = "rel") {

  data <- split(obj@meta.data, obj@meta.data[[groupvar]])

  data <- purrr::map_dfr(data, ~composition_barplot(
    .x,
    xvar = clustervar,
    fillvar = xvar)$data,
    .id = groupvar)

  if (yvar == "rel") {
    yvar <- "fill_rel"
  } else {
    yvar <- "fill_total"
  }

  plot <- ggplot2::ggplot(data, ggplot2::aes(!!rlang::sym(xvar),
                                             !!rlang::sym(yvar))) +
    ggplot2::geom_boxplot() +
    ggplot2::geom_point() +
    ggplot2::facet_wrap(ggplot2::vars(!!rlang::sym(clustervar)), scales = "free_y")

  return(list(data = data, plot = plot))
}
