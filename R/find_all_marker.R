#' Find markers for each group using presto
#'
#' @description
#' Compare each group against all remaining cells using the Wilcoxon rank-sum
#' test and area under the ROC curve calculated by [presto::wilcoxauc()].
#' Optionally calculate an additional log2 ratio of mean expression and
#' filter the results.
#'
#' @param obj A Seurat object or a list of Seurat objects. When multiple
#'   objects are supplied, their cells are pooled for marker testing.
#' @param meta_col Character. Metadata column containing group labels.
#'   Supply one column name shared across objects, or one name per object.
#'   If `NULL`, use the active identities of each object.
#' @param assay Character. Name of the assay to use.
#' @param layer Character. Expression layer to retrieve with `get_layer()`.
#'   Values are used on their existing scale.
#' @param calc_avglog2fc Logical. If `TRUE`, add an `avg_log2FC` column
#'   containing the log2 ratio of group and background means.
#'   See Details for the calculation.
#' @param eps Positive numeric pseudocount added to both means when
#'   calculating `avg_log2FC`. Used only when `calc_avglog2fc = TRUE`.
#' @param features Character vector of feature names to test, or `NULL`
#'   to test all eligible features. Only features shared across objects
#'   with a positive pooled sum in the selected layer are retained.
#' @param na_rm Logical. If `TRUE`, exclude cells with missing group labels.
#'   Otherwise, treat them as a separate group labeled `"NA"`, using a
#'   unique suffixed label if `"NA"` is already present in the metadata.
#' @param filter_positive_marker Logical. If `TRUE`, retain only rows with
#'   `pct_in > 30`, `padj < 1e-5`, and `logFC > 0`. Applied before
#'   `filter_topn`.
#' @param filter_topn Non-negative integer or `Inf`. For each group, retain
#'   the union of the top rows ranked separately by `auc`, `logFC`, and,
#'   when calculated, `avg_log2FC`. Ties are retained, so the number of
#'   rows per group can exceed `filter_topn`. Use `Inf` to disable.
#'   When two values are supplied the larger is used for positive markers and
#'   the smaller for negative markers.
#' @param mc.cores Number of cores passed to [parallel::mclapply()] for
#'   calculating `avg_log2FC`. Does not control the presto calculation.
#'   Ignored when `calc_avglog2fc = FALSE`.
#' @param padj_lim filter for padj below this limit
#' @param plot plot stats
#'
#' @details
#' The background for each comparison consists of all retained cells
#' outside the group.
#'
#' The `logFC` column returned by presto is the mean expression within
#' the group minus the mean expression outside the group, calculated
#' on the scale of the selected layer.
#'
#' When `calc_avglog2fc = TRUE`, the additional column is calculated as
#' `log2((mu_in + eps) / (mu_out + eps))`, where `mu_in` and `mu_out`
#' are arithmetic means of the selected layer values within and outside
#' the group. Log-transformed values are not back-transformed before
#' averaging, so this differs from Seurat's default calculation for
#' log-normalized data.
#'
#' Diagnostic plots of adjusted p-values, AUC values, and numbers of
#' markers per group are printed before filtering. A comparison of
#' `logFC` and `avg_log2FC` is included when the latter is calculated.
#' If either filter is enabled, diagnostics are printed again after
#' filtering.
#'
#' @returns
#' A data frame with one row per retained feature-group combination and
#' the columns returned by [presto::wilcoxauc()]: `feature`, `group`,
#' `avgExpr`, `logFC`, `statistic`, `auc`, `pval`, `padj`, `pct_in`,
#' and `pct_out`. The percentage columns are on a 0--100 scale.
#' An additional `avg_log2FC` column is included when
#' `calc_avglog2fc = TRUE`.
#'
#' @seealso [presto::wilcoxauc()], [parallel::mclapply()]
#' @export
#'
#' @examples
#' \dontrun{
#' so <- readRDS(system.file(
#'   "extdata",
#'   "SO_5k_pbmc_v3_RNA_none_1_800_12_small.rds",
#'   package = "scexpr"
#' ))
#'
#' markers <- scexpr::find_all_marker(
#'   obj = so,
#'   meta_col = "pca12_rna800_snn_res_0.1"
#' )
#' # use split_to_globals to get separate df
#' split_to_globals(markers, markers$group)
#' }
find_all_marker <- function(obj,
                            meta_col = NULL,
                            assay = "RNA",
                            layer = "data",
                            calc_avglog2fc = T,
                            eps = 1e-2,
                            features = NULL,
                            na_rm = F,
                            filter_positive_marker = F,
                            filter_topn = Inf,
                            padj_lim = 1e-5,
                            mc.cores = 4,
                            plot = T) {

  scexpr:::.ensure_package("presto")

  obj <- scexpr:::check.SO(
    obj,
    assay = assay)

  ## get shared features with expr>0
  presto_feat <- purrr::map(obj, ~Matrix::rowSums(get_layer(
    obj = .x,
    layer = layer,
    assay = assay
  )))

  common_feat <- purrr::reduce(purrr::map(presto_feat, names), intersect)
  presto_feat <- purrr::map(presto_feat, ~.x[common_feat])
  sums <- Matrix::colSums(do.call(rbind, presto_feat))
  presto_feat <- names(which(sums>0))

  if (is.null(meta_col)) {
    message("using Idents.")
    obj <- purrr::map(obj, ~SeuratObject::AddMetaData(.x, Seurat::Idents(.x), col.name = "meta_col"))
    meta_col <- "meta_col"
  }

  # presto_feat <- unique(unlist(purrr::map(obj, ~names(which(Matrix::rowSums(get_layer(
  #   obj = .x,
  #   layer = layer,
  #   assay = assay
  # )) > 0)))))


  if (!is.null(features)) {
    features <- scexpr:::check.features(SO = obj, features = unique(features), meta.data = F)
    if (any(!features %in% presto_feat)) {
      message("No expressers found for: ", paste(features[which(!features %in% presto_feat)], collapse = ","), ". Will not be plotted.")
    }
    presto_feat <- intersect(presto_feat, features) # change that?
  }

  if (!length(presto_feat)) {
    stop("No expressed features remain for marker calculation.", call. = FALSE)
  }

  layer_matrices <- purrr::map(obj, ~get_layer(
    obj = .x,
    layer = layer,
    assay = assay,
    features = presto_feat
  ))
  group_labels <- purrr::map2(obj, meta_col, function(so, column) {
    metadata <- so@meta.data
    stats::setNames(metadata[, column, drop = TRUE], rownames(metadata))
  })
  layer_labels <- purrr::map2(group_labels, layer_matrices, function(labels, mat) {
    cells <- colnames(mat)
    if (is.null(cells) || any(!cells %in% names(labels))) {
      stop("Could not match assay layer cells to metadata.", call. = FALSE)
    }
    labels[cells]
  })

  # Unlisting a mixture of factors and strings would use the factor codes.
  factor_labels <- vapply(layer_labels, is.factor, logical(1))
  if (any(factor_labels) && !all(factor_labels)) {
    layer_labels[factor_labels] <- lapply(layer_labels[factor_labels], as.character)
  }
  y <- unlist(layer_labels, use.names = FALSE)
  if (is.factor(y) && anyNA(levels(y))) {
    y <- droplevels(y, exclude = NA)
  }
  X <- Gmisc::fastDoCall(cbind, layer_matrices)
  rm(layer_matrices)

  if (anyNA(y)) {
    labeled <- !is.na(y)
    if (na_rm) {
      X <- X[, labeled, drop = FALSE]
      y <- y[labeled]
    } else {
      # Reserve labels from metadata even when their cells are outside the layer.
      used_labels <- unique(unlist(lapply(group_labels, as.character), use.names = FALSE))
      missing_group <- utils::tail(make.unique(c(used_labels[!is.na(used_labels)], "NA")), 1L)
      if (is.factor(y)) {
        levels(y) <- union(levels(y), missing_group)
      }
      y[!labeled] <- missing_group
    }
  }

  wil_auc_raw <- presto::wilcoxauc(X = X, y = y)

  wil_auc_raw <- dplyr::mutate(wil_auc_raw, pct_diff = pct_in-pct_out)

  # if (calc_avglog2fc) {
  #   groups <- as.character(unique(y))
  #   # logfc calc
  #
  #   # logfcs <- purrr::map_dfr(purrr::set_names(groups), function(z) {
  #   #   y <- as.character(y)
  #   #   z <- as.character(z)
  #   #   newname <- paste0("not_", z) # not used before?
  #   #   y[which(y != z)] <- newname
  #   #   X2 <- brathering::split_mat(X, y, byrow = F)
  #   #   X2 <- purrr::map(X2, Matrix::rowMeans)
  #   #   avglog2fc <- log2(X2[[z]])-log2(X2[[newname]])
  #   #
  #   #   avglog2fc <- stack(avglog2fc)
  #   #   names(avglog2fc) <- c("avg_log2FC", "feature")
  #   #   avglog2fc$feature <- as.character(avglog2fc$feature)
  #   #
  #   #   return(avglog2fc)
  #   # }, .id = "group")
  #
  #
  #   logfcs <- parallel::mclapply(groups, function(g) {
  #     idx_g <- y == g
  #     idx_bg <- y != g
  #
  #     mu_g <- Matrix::rowMeans(X[, idx_g, drop = FALSE])
  #     mu_bg <- Matrix::rowMeans(X[, idx_bg, drop = FALSE])
  #
  #     avg_log2FC <- log2((mu_g + eps) / (mu_bg + eps))
  #
  #     df <- tibble::tibble(
  #       group = g,
  #       feature = rownames(X),
  #       avg_log2FC = unname(avg_log2FC)
  #     )
  #
  #     return(df)
  #   }, mc.cores = mc.cores)
  #
  #   wil_auc_raw <- dplyr::left_join(wil_auc_raw,
  #                                   dplyr::bind_rows(logfcs),
  #                                   by = dplyr::join_by(group, feature))
  # }

  if (calc_avglog2fc) {
    groups <- as.character(unique(y))
    group_id <- match(as.character(y), groups)

    # Sparse cells × groups matrix: one stored entry per cell.
    membership <- Matrix::sparseMatrix(
      i = seq_along(group_id),
      j = group_id,
      x = 1,
      dims = c(ncol(X), length(groups))
    )

    group_n <- tabulate(group_id, nbins = length(groups))

    # Only the small genes × groups result becomes dense.
    group_sums <- as.matrix(X %*% membership)
    total_sums <- rowSums(group_sums)

    logfcs <- lapply(seq_along(groups), function(k) {
      mu_g <- group_sums[, k] / group_n[k]

      mu_bg <- (total_sums - group_sums[, k]) /
        (ncol(X) - group_n[k])

      tibble::tibble(
        group = groups[k],
        feature = rownames(X),
        avg_log2FC = unname(log2((mu_g + eps) / (mu_bg + eps)))
      )
    })

    wil_auc_raw <- dplyr::left_join(
      wil_auc_raw,
      dplyr::bind_rows(logfcs),
      by = dplyr::join_by(group, feature)
    )
  }




  p1 <- ggplot2::ggplot(wil_auc_raw, ggplot2::aes(-log10(padj))) +
    ggplot2::geom_histogram(bins = 30)
  p2 <- ggplot2::ggplot(wil_auc_raw, ggplot2::aes(auc)) +
    ggplot2::geom_histogram(bins = 30)
  p3 <- NULL
  if (calc_avglog2fc) {
    p3 <- ggplot2::ggplot(wil_auc_raw, ggplot2::aes(logFC, avg_log2FC)) +
      ggplot2::geom_point(size = 0.3)
  }
  p4 <- ggplot2::ggplot(wil_auc_raw, ggplot2::aes(group)) +
    ggplot2::geom_bar()
  print(patchwork::wrap_plots(p1, p2, p3, p4))

  if (filter_positive_marker) {
    wil_auc_raw <- dplyr::filter(wil_auc_raw, pct_in>30 & padj<padj_lim & logFC>0)
  }

  if (any(is.finite(filter_topn))) {
    # with two values in filter_topn:
    # bigger number selects positive markers
    # smaller number selects negative markers
    wil_auc_raw <- dplyr::distinct(dplyr::bind_rows(
      dplyr::slice_max(
        wil_auc_raw, order_by = auc, n = abs(max(filter_topn)), by = group
      ),
      dplyr::slice_max(
        wil_auc_raw, order_by = logFC, n = abs(max(filter_topn)), by = group
      ),
      if (calc_avglog2fc) {
        dplyr::slice_max(
          wil_auc_raw, order_by = avg_log2FC, n = abs(max(filter_topn)), by = group
        )
      },
      dplyr::slice_min(
        wil_auc_raw, order_by = auc, n = abs(min(filter_topn)), by = group
      ),
      dplyr::slice_min(
        wil_auc_raw, order_by = logFC, n = abs(min(filter_topn)), by = group
      ),
      if (calc_avglog2fc) {
        dplyr::slice_min(
          wil_auc_raw, order_by = avg_log2FC, n = abs(min(filter_topn)), by = group
        )
      }
    ))

  }


  wil_auc_raw <- dplyr::mutate(wil_auc_raw, padj_group = ggplot2::cut_interval(-log10(padj), n = 6))
  lvl <- levels(wil_auc_raw$padj_group)
  wil_auc_raw <- wil_auc_raw |>
    dplyr::mutate(padj_group = as.character(padj_group)) |>
    dplyr::mutate(padj_group = ifelse(is.na(padj_group), lvl[length(lvl)], padj_group)) |>
    dplyr::mutate(padj_group = factor(padj_group, lvl))

  if (any(is.finite(filter_topn)) || filter_positive_marker) {
    p1 <- ggplot2::ggplot(wil_auc_raw, ggplot2::aes(-log10(padj))) +
      ggplot2::geom_histogram(bins = 30)
    p2 <- ggplot2::ggplot(wil_auc_raw, ggplot2::aes(auc)) +
      ggplot2::geom_histogram(bins = 30)
    p3 <- NULL
    if (calc_avglog2fc) {
      p3 <- ggplot2::ggplot(wil_auc_raw, ggplot2::aes(logFC, avg_log2FC)) +
        ggplot2::geom_point(size = 0.3)
    }
    p4 <- ggplot2::ggplot(wil_auc_raw, ggplot2::aes(group, fill = padj_group)) +
      ggplot2::geom_bar(position = ggplot2::position_stack(), color = "black") +
      colrr::scale_fill_custom(colors = colrr::col_pal("RdBu", n = length(lvl)))
    print(patchwork::wrap_plots(p1, p2, p3, p4))

  }

  return(wil_auc_raw)
}


#' Split an Object into Named Variables
#'
#' Splits an object by a grouping vector or list of grouping vectors and
#' assigns each subset to a variable in the specified environment.
#' Variable names combine a prefix and group name using a separator.
#'
#' @param x An object supported by [base::split()], such as a data frame.
#' @param by A grouping vector or list of grouping vectors passed to
#'   [base::split()].
#' @param prefix A character string used as the variable-name prefix.
#'   Defaults to the expression supplied as `x`.
#' @param sep A character string separating the prefix and group name.
#'   Defaults to `"_"`.
#' @param envir The environment in which to create variables.
#'   Defaults to the global environment.
#'
#' @return Invisibly returns a named list of the subsets. As a side effect,
#'   creates variables in `envir`, overwriting any existing bindings with
#'   matching names.
#'
#' @examples
#' marker <- data.frame(value = 1:4, group = c("A", "A", "B", "B"))
#'
#' # Use a separate environment for this example.
#' env <- new.env()
#' split_to_globals(marker, marker$group, envir = env)
#' env$marker_A
#' env$marker_B
#'
#' @export
split_to_globals <- function(x, by,
                             prefix = deparse(substitute(x)),
                             sep = "_",
                             envir = .GlobalEnv) {
  parts <- split(x, by)
  names(parts) <- paste(prefix, names(parts), sep = sep)
  list2env(parts, envir = envir)
  invisible(parts)
}
