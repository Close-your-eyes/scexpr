#' Transfer cluster labels, i.e. celltype classification based on gene sets or
#' modules
#'
#' In comparison to labeltransfer_singler a test object and modules (gene sets)
#' are starter material but not a ref object. Modules may be DE genes defining a
#' cell population in another dataset. Module score and test for enrichment with
#' fgsea are used to find matching populations (clusters) in test_obj.
#'
#' @param test_obj Seurat object
#' @param test_clusters meta.data column in test_obj
#' @param modules list of named gene sets / modules / pathways
#' @param AddModuleScore_UCell_args arguments to UCell::AddModuleScore_UCell;
#' assay and slot are fixed to RNA/data to match GSEA.
#' @param skip_module_score do not calc module scores for speed
#' @param gsea_score which score to plot?
#' @param min_nes Minimum NES required for the selected GSEA winner (inclusive).
#' Defaults to 0. Winners with non-finite NES or NES below this threshold receive
#' an NA pathway label in score_avg_best and conv, including module_vs_gsea.
#' The threshold applies even when gsea_score is ES; raw scores are retained.
#'
#' @param min_module_genes Minimum number of unique signature genes present in
#' RNA/data. Defaults to 15; signatures below this size are excluded from both
#' methods. Presence means a matching feature identifier, not detected expression.
#' @param min_module_coverage Minimum fraction of unique input signature genes
#' present in RNA/data (inclusive). Defaults to 0.5.
#' @param s2n_sd_floor Non-negative relative SD floor used for GSEA gene ranks.
#' Each SD is at least this fraction of the absolute group mean; for a zero mean
#' it is at least this value. Defaults to 0.2; use 0 for the previous statistic.
#' @param min_cluster_cells Minimum number of cells in each cluster and its
#' complement for S2N calculation. Defaults to 3.
#'
#' @returns list, including a module_coverage data frame with one row per input
#' signature: module, n_genes (unique input genes), n_present, coverage, and
#' eligible. Both methods use only matched genes from eligible signatures.
#' Excluded signatures produce a warning; an error is raised if none qualify.
#' @export
#'
#' @examples
#' \dontrun{
#'   ## get modules/celltype signatrex from reference
#'   ref_modules <- scexpr::find_all_marker(ref, meta_col = "celltype_ref")
#'   ref_modules2 <- ref_modules |>
#'     dplyr::filter(avg_log2FC>1.5 & pct_in>30 & padj<0.00001) # filter for relevant markers
#'
#'   # optionally filter for variable features in test object
#'   # ref_modules2 <- ref_modules2 |> dplyr::filter(feature %in% scexpr::get_var_features(test))
#'   ref_modules_lst <- split(ref_modules2$feature, ref_modules2$group)
#'
#'   res <- labeltransfer_module_gsea(test,
#'                                    test_clusters = "SCT_pca_snn_res.2", # use an overclustering
#'                                    modules = ref_modules_lst,
#'                                    AddModuleScore_UCell_args = list(ncores = 8, name = "")) #leave name = ""
#' }
labeltransfer_module_gsea <- function(test_obj,
                                      test_clusters,
                                      modules,
                                      AddModuleScore_UCell_args = list(ncores = 8,
                                                                       name = ""),
                                      skip_module_score = T,
                                      gsea_score = c("NES", "ES"),
                                      min_nes = 0,
                                      min_module_genes = 15L,
                                      min_module_coverage = 0.5,
                                      s2n_sd_floor = 0.2,
                                      min_cluster_cells = 3L) {

  scexpr:::.ensure_packages(c("patchwork", "UCell", "fgsea", "fcexpr", "brathering", "colrr"))

  message("GSEA results may give a nice picture of similarities.")

  if (!methods::is(test_obj, "Seurat")) {
    stop("test_obj must be Seurat.")
  }
  if (missing(test_clusters)) {
    stop("test_clusters missing.")
  }
  if (missing(modules)) {
    stop("modules missing.")
  }
  if (!is.list(modules) || !length(modules) || is.null(names(modules)) ||
      anyNA(names(modules)) || any(!nzchar(names(modules))) || anyDuplicated(names(modules))) {
    stop("modules must be a non-empty list with unique, non-empty names.")
  }
  if (!all(vapply(modules, function(x) is.character(x) && !anyNA(x) &&
                  all(nzchar(x)), logical(1)))) {
    stop("Each module must be a character vector of non-missing, non-empty gene identifiers.")
  }
  if (!test_clusters %in% names(test_obj@meta.data)) {
    stop("test_clusters not found in test_obj@meta.data.")
  }
  if (!"name" %in% names(AddModuleScore_UCell_args)) {
    AddModuleScore_UCell_args[["name"]] <- "_Ucell"
  }

  gsea_score <- rlang::arg_match(gsea_score)
  if (!is.numeric(min_nes) || length(min_nes) != 1L || !is.finite(min_nes)) {
    stop("min_nes must be a single finite number.")
  }

  if (!is.numeric(min_module_genes) || length(min_module_genes) != 1L ||
      !is.finite(min_module_genes) || min_module_genes < 1 ||
      min_module_genes != floor(min_module_genes)) {
    stop("min_module_genes must be a single positive integer.")
  }
  if (!is.numeric(min_module_coverage) || length(min_module_coverage) != 1L ||
      !is.finite(min_module_coverage) || min_module_coverage < 0 || min_module_coverage > 1) {
    stop("min_module_coverage must be a single number between 0 and 1.")
  }

  expression_data <- get_layer(test_obj, assay = "RNA", layer = "data")
  if (is.null(expression_data) || is.null(rownames(expression_data))) {
    stop("RNA/data must contain expression data with gene identifiers.")
  }
  modules <- lapply(modules, unique)
  matched_modules <- lapply(modules, intersect, y = rownames(expression_data))
  module_coverage <- data.frame(
    module = names(modules),
    n_genes = lengths(modules),
    n_present = lengths(matched_modules),
    row.names = NULL
  )
  module_coverage$coverage <- module_coverage$n_present / pmax(module_coverage$n_genes, 1L)
  module_coverage$eligible <- module_coverage$n_present >= min_module_genes &
    module_coverage$coverage >= min_module_coverage
  if (!any(module_coverage$eligible)) {
    stop("No modules meet min_module_genes and min_module_coverage; check gene identifiers or thresholds.")
  }
  if (any(!module_coverage$eligible)) {
    warning("Excluding modules with insufficient matched genes or coverage: ",
            paste(module_coverage$module[!module_coverage$eligible], collapse = ", "),
            call. = FALSE)
  }
  modules <- matched_modules[module_coverage$eligible]
  rm(expression_data, matched_modules)
  heatmap_ordering_args <- list(feature_order = "custom",
                                group_order = if (length(modules) > 1L) "hclust" else "custom")

  modulescore <- NULL
  if (!skip_module_score) {
    AddModuleScore_UCell_args[["assay"]] <- "RNA"
    AddModuleScore_UCell_args[["slot"]] <- "data"
    module_names <- paste0(names(modules), AddModuleScore_UCell_args[["name"]])

    # from seurat object returned: pull meta columns immediately
    score_df <- Gmisc::fastDoCall(UCell::AddModuleScore_UCell,
                                  args = c(list(test_obj, features = modules),
                                           AddModuleScore_UCell_args))@meta.data[,c(test_clusters, module_names),drop = F]
    # avg scores by cluster
    score_df_avg <- dplyr::summarize(score_df,
                                     dplyr::across(
                                       dplyr::all_of(module_names),
                                       mean,
                                       na.rm = TRUE),
                                     .by = !!rlang::sym(test_clusters)) |>
      dplyr::arrange(!!rlang::sym(test_clusters))
    rownames(score_df_avg) <- score_df_avg[[test_clusters]]


    score_df_avg_long <- brathering::mat_to_df_long(
      score_df_avg[,-which(names(score_df_avg) == test_clusters), drop = FALSE],
      colnames_to = "module",
      rownames_to = test_clusters,
      values_to = "score")

    score_df_avg_long2 <- score_df_avg_long |>
      dplyr::slice_max(order_by = score,
                       n = 1,
                       by = !!rlang::sym(test_clusters)) |>
      dplyr::mutate(label = round(score, 2)) |>
      dplyr::mutate(label = gsub("0\\.", ".", as.character(label)))

    scores_plot <- fcexpr::heatmap_long_df(score_df_avg_long,
                                           groups = "module",
                                           theme = colrr::theme_material(),
                                           features = test_clusters,
                                           values = "score",
                                           heatmap_ordering_args = heatmap_ordering_args,
                                           values_zscored = F) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
      ggplot2::geom_text(data = score_df_avg_long2,
                         fontface = "bold",
                         mapping = ggplot2::aes(label = label),
                         color = "#8B7500FF")
    # colrr::col_pal("custom")
    # get order from plot

    xyorder <- brathering::gg_get_axis_text(scores_plot)
    score_df_avg <- score_df_avg[xyorder$y,]

    score_best <- dplyr::slice_max(
      score_df_avg_long,
      score,
      n = 1,
      by = !!rlang::sym(test_clusters)) |>
      as.data.frame()
    rownames(score_best) <- score_best[[test_clusters]]
    score_best <- score_best[xyorder$y, ]

    conv <- stats::setNames(score_best$module, score_best[[test_clusters]])
    conv <- conv[xyorder$y]

    modulescore <- list(score = score_df,
                        score_avg_wide = score_df_avg,
                        score_avg_long = score_df_avg_long,
                        score_avg_long_plot = scores_plot,
                        score_avg_best = score_best,
                        conv = conv)
  }


  # do smth similar with gsea
  # s2n <- gsea_s2n_groupwise(test_obj, test_clusters)
  res <- gsea_groupwise(test_obj,
                        test_clusters,
                        fgseaMultilevel_args = list(pathways = modules, minSize = min_module_genes),
                        get_layer_args = list(assay = "RNA", layer = "data"),
                        s2n_sd_floor = s2n_sd_floor,
                        min_cluster_cells = min_cluster_cells)
  # res[["gsea"]] <- dplyr::mutate(res[["gsea"]], padj2 = -log10(padj))
  # res[["meta"]][[test_clusters]] <- score_df[[test_clusters]]
  # res[["meta"]] <- dplyr::relocate(res[["meta"]], !!rlang::sym(test_clusters), 1)
  resdf <- purrr::map_dfr(res, ~.x[["data"]]) |>
    dplyr::mutate(padj2 = -log(padj))

  # plot NES or ES
  resdf2 <- resdf |>
    dplyr::slice_max(order_by = !!rlang::sym(gsea_score), n = 1, by = !!rlang::sym(test_clusters), na_rm = T) |>
    as.data.frame()
  scores_plot2 <- fcexpr::heatmap_long_df(resdf,
                                          groups = "pathway",
                                          features = test_clusters,
                                          values = gsea_score,
                                          theme = colrr::theme_material(),
                                          dotsizes = "padj2",
                                          heatmap_ordering_args = heatmap_ordering_args,
                                          values_zscored = F,
                                          theme_args = list(panel.grid = ggplot2::element_blank(),
                                                            axis.text.x = ggplot2::element_text(angle = 40, hjust = 1))) +
    ggplot2::geom_text(data = resdf2 |>
                         dplyr::filter(is.finite(NES), NES >= min_nes) |>
                         dplyr::mutate(label = round(!!rlang::sym(gsea_score), 2)) |>
                         dplyr::mutate(label = gsub("0\\.", ".", as.character(label))),
                       fontface = "bold",
                       mapping = ggplot2::aes(label = label),
                       color = "#00BFFFFF")
  # colrr::col_pal("custom")
  xyorder2 <- brathering::gg_get_axis_text(scores_plot2)
  rownames(resdf2) <- resdf2[[test_clusters]]
  resdf2 <- resdf2[xyorder2$y, ]
  resdf2$pathway[!is.finite(resdf2$NES) | resdf2$NES < min_nes] <- NA_character_

  conv2 <- stats::setNames(resdf2$pathway, resdf2[[test_clusters]])
  conv2 <- conv2[xyorder2$y]

  ## merge results
  module_vs_gsea <- NULL
  if (!skip_module_score) {
    score_best3 <- dplyr::left_join(
      dplyr::select(score_best, 1,2),
      dplyr::select(resdf2, 1,2),
      by = test_clusters)

    # gsea plot with order from module plot
    ### fails if ucell suffix is used?!
    suppressMessages(utils::capture.output(scores_plot3 <- scores_plot2 +
                                             ggplot2::scale_x_discrete(limits = xyorder$x) +
                                             ggplot2::scale_y_discrete(limits = xyorder$y)))
    scores_plot3 <- patchwork::wrap_plots(scores_plot, scores_plot3)

    module_vs_gsea <- list(score_avg_best = score_best3,
                           score_avg_long_plots = scores_plot3)
  }


  return(list(modulescore,
              gsea = list(#score = res[["meta"]],
                score_avg_long = resdf,
                score_avg_long_plot = scores_plot2,
                score_avg_best = resdf2,
                conv = conv2),
              module_vs_gsea = module_vs_gsea,
              module_coverage = module_coverage))
}
