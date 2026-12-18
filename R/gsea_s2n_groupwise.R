#' Computes the signal-to-noise (S2N) statistic for every gene in a one-vs-rest
#' comparison for each group (e.g. cluster or cell type). For a given group
#' \eqn{k}, the score is calculated as
#'
#' \deqn{
#' S2N(g, k) = \frac{\mu_k - \mu_{rest}}{\tilde{\sigma}_k + \tilde{\sigma}_{rest} + \epsilon}
#' }
#'
#' where \eqn{\mu} and \eqn{\sigma} denote the mean and standard deviation of
#' gene expression within the target group and all remaining cells,
#' respectively, and each SD is floored as described below. Positive scores
#' indicate genes enriched in the target group,
#' whereas negative scores indicate higher expression outside the group.
#'
#' @param obj A Seurat object or a gene-by-cell expression matrix (dense or
#' sparse `Matrix`).
#'
#' @param group Group assignments. Either:
#' \itemize{
#'   \item a character scalar specifying a column in `obj@meta.data` (when
#'   `obj` is a Seurat object), or
#'   \item a vector of length `ncol(obj)` giving the group assignment for each
#'   cell.
#' }
#'
#' @param eps Small positive constant added to the denominator to prevent
#' division by zero.
#'
#' @param get_layer_args Named list of additional arguments passed to
#' `scexpr::get_layer()` when extracting the expression matrix from a Seurat
#' object.
#'
#' @param sd_floor Non-negative relative SD floor. For each group, replace its
#' gene-wise SD by max(SD, sd_floor * abs(mean)); when the mean is zero, use
#' sd_floor as the minimum SD. Defaults to 0.2; use 0 for the previous statistic.
#' @param min_cells Minimum number of cells in each group and its complement.
#' Defaults to 3.
#'
#' @return A numeric matrix with one row per gene and one column per group.
#' Matrix entries contain the S2N statistic for each gene in each one-vs-rest
#' comparison.
#'
#' @details
#' Standard deviations are computed independently within each group and its
#' complement using a row-wise second-moment estimator that supports both dense
#' and sparse matrices efficiently. The relative SD floor prevents tiny
#' variances from producing extreme ranks. Missing group labels, fewer than two
#' observed groups, and groups or complements smaller than min_cells are errors.
#' Unused factor levels are dropped.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' ## From a Seurat object
#' s2n <- gsea_s2n_groupwise(
#'   obj = pbmc,
#'   group = "celltype"
#' )
#'
#' ## From an expression matrix
#' expr <- scexpr::get_layer(pbmc)
#' s2n <- gsea_s2n_groupwise(
#'   obj = expr,
#'   group = pbmc$celltype
#' )
#'
#' ## Top marker genes for one group
#' head(sort(s2n[, "B cells"], decreasing = TRUE))
#' }
gsea_s2n_groupwise <- function(obj,
                               group,
                               eps = 1e-6,
                               get_layer_args = list(),
                               sd_floor = 0.2,
                               min_cells = 3L) {

  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) || eps <= 0) {
    stop("eps must be a single positive finite number.")
  }
  if (!is.numeric(sd_floor) || length(sd_floor) != 1L || !is.finite(sd_floor) || sd_floor < 0) {
    stop("sd_floor must be a single non-negative finite number.")
  }
  if (!is.numeric(min_cells) || length(min_cells) != 1L || !is.finite(min_cells) ||
      min_cells < 1 || min_cells != floor(min_cells)) {
    stop("min_cells must be a single positive integer.")
  }

  if (length(group) == 1 && methods::is(obj, "Seurat") && group %in% names(obj@meta.data)) {
    group <- obj@meta.data[[group]]
  }

  if (methods::is(obj, "Seurat")) {
    obj <- Gmisc::fastDoCall(get_layer, args = c(list(obj = obj), get_layer_args))
  }

  if (is.null(dim(obj)) || ncol(obj) != length(group)) {
    stop("group must contain one assignment per expression-matrix column.")
  }
  if (anyNA(group)) {
    stop("group must not contain missing assignments.")
  }
  group <- factor(group)
  K <- levels(group)
  if (length(K) < 2L) {
    stop("At least two observed groups are required for S2N calculation.")
  }
  group_sizes <- table(group)
  too_small <- group_sizes < min_cells | (sum(group_sizes) - group_sizes) < min_cells
  if (any(too_small)) {
    stop("Each group and its complement must contain at least ", min_cells,
         " cells. Invalid groups: ", paste(names(group_sizes)[too_small], collapse = ", "), ".")
  }

  # Helper: row-wise SD using second-moment trick (works for dense & sparse)
  # row_sd <- function(x) {
  #   m  <- Matrix::rowMeans(x)
  #   m2 <- Matrix::rowMeans(x^2)
  #   sqrt(pmax(m2 - m^2, 0))
  # }
  #
  # # Precompute per-cluster indexes
  # idx_list <- lapply(K, function(k) which(group == k))
  # names(idx_list) <- K
  #
  # # Allocate result
  # S2N <- matrix(NA_real_, nrow = nrow(obj), ncol = length(K),
  #               dimnames = list(rownames(obj), K))
  #
  # n_total <- ncol(obj)
  #
  # for (k in K) {
  #   i1 <- idx_list[[k]]
  #   i2 <- setdiff(seq_len(n_total), i1)
  #   X1 <- obj[, i1, drop = FALSE]
  #   X2 <- obj[, i2, drop = FALSE]
  #   m1 <- Matrix::rowMeans(X1)
  #   m2 <- Matrix::rowMeans(X2)
  #   s1 <- pmax(row_sd(X1), sd_floor * ifelse(m1 == 0, 1, abs(m1)))
  #   s2 <- pmax(row_sd(X2), sd_floor * ifelse(m2 == 0, 1, abs(m2)))
  #   S2N[, k] <- (m1 - m2) / (s1 + s2 + eps)
  # }
  # return(S2N)

  membership <- Matrix::sparseMatrix(
    i = seq_len(ncol(obj)),
    j = as.integer(group),
    x = 1,
    dims = c(ncol(obj), length(K))
  )

  group_n <- as.numeric(group_sizes)
  background_n <- ncol(obj) - group_n

  group_sums <- as.matrix(obj %*% membership)
  group_squares <- as.matrix((obj^2) %*% membership)

  total_sums <- rowSums(group_sums)
  total_squares <- rowSums(group_squares)

  S2N <- matrix(
    NA_real_,
    nrow = nrow(obj),
    ncol = length(K),
    dimnames = list(rownames(obj), K)
  )

  for (k in seq_along(K)) {
    m1 <- group_sums[, k] / group_n[k]
    m2 <- (total_sums - group_sums[, k]) / background_n[k]

    q1 <- group_squares[, k] / group_n[k]
    q2 <- (total_squares - group_squares[, k]) / background_n[k]

    s1 <- sqrt(pmax(q1 - m1^2, 0))
    s2 <- sqrt(pmax(q2 - m2^2, 0))

    s1 <- pmax(s1, sd_floor * ifelse(m1 == 0, 1, abs(m1)))
    s2 <- pmax(s2, sd_floor * ifelse(m2 == 0, 1, abs(m2)))

    S2N[, k] <- (m1 - m2) / (s1 + s2 + eps)
  }

  return(S2N)
}
