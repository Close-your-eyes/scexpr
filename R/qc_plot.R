#' Plot common quality-control metrics
#'
#' Quickly visualizes selected quality-control metrics from one or two Seurat
#' objects. Metrics are shown as jittered points with boxplots, grouped by a
#' metadata column and faceted by QC metric.
#'
#' If only `SO1` is provided, all cells from `SO1` are plotted. If both `SO1`
#' and `SO2` are provided, the function orders the objects by cell number,
#' plots cells from the smaller object in grey, and overlays cells present only
#' in the larger object in red. This is useful for inspecting cells removed by
#' filtering.
#'
#' @param SO1 A Seurat object.
#' @param SO2 Optional second Seurat object, typically representing the object
#'   before or after filtering.
#' @param qc_cols Character vector of metadata columns containing QC metrics to
#'   plot. Only columns present in the provided Seurat object(s) are used.
#' @param x_cat Metadata column used as the x-axis grouping variable. Defaults
#'   to `"orig.ident"`.
#'
#' @return
#' A faceted `ggplot2` object showing QC metric distributions by `x_cat`.
#'
#' @details
#' The function expects QC metrics to be stored in `SO1@meta.data`, and, when
#' `SO2` is supplied, also in `SO2@meta.data`. Missing QC columns are silently
#' ignored unless none of the requested columns are found.
#'
#'
#' @examples
#' so_raw <- readRDS(system.file("extdata", "SO_5k_pbmc_v3_RNA_none_1_800_12_small.rds", package = "scexpr"))
#' so_filtered <- subset(so_raw, pct_mt<8)
#' qc_plot_log(
#'   SO1 = so_filtered,
#'   SO2 = so_raw,
#'   qc_cols = c("nCount_RNA", "nFeature_RNA", "pct_mt"),
#'   x_cat = "orig.ident"
#' )
#'
#' qc_plot_log(
#'   SO1 = so_raw,
#'   qc_cols = c("nCount_RNA", "nFeature_RNA", "pct_mt")
#' )
#' @export
qc_plot_log <- function(SO1,
                        SO2 = NULL,
                        qc_cols = c(
                          "nCount_RNA_log",
                          "nFeature_RNA_log",
                          "pct_mt_log",
                          "dbl_score"),
                        x_cat = "orig.ident") {

  breaks <- c(seq(0, 1e1, 2e0),
              seq(0, 1e2, 2e1),
              seq(0, 1e3, 2e2),
              seq(0, 1e4, 2e3),
              seq(0, 1e5, 2e4))
  breaks <- breaks[which(breaks != 0)]

  qc_cols <- intersect(qc_cols, names(SO1@meta.data))
  if (!is.null(SO2)) {
    qc_cols <- intersect(qc_cols, names(SO2@meta.data))
  }
  if (length(qc_cols) == 0) {
    stop("Non of qc_cols found in SOs.")
  }

  if(!x_cat %in% names(SO1@meta.data)) {
    stop("x_cat not found in SO1.")
  }

  if(!is.null(SO2) && !x_cat %in% names(SO1@meta.data)) {
    stop("x_cat not found in SO2.")
  }

  if (!is.null(SO2)) {
    SO_list <- list(SO1, SO2)
  } else {
    SO_list <- list(SO1)
  }
  SO_list <- SO_list[order(sapply(SO_list, ncol))]

  meta_data <-
    SO_list[[1]]@meta.data |>
    tibble::rownames_to_column("ID") |>
    dplyr::select(ID, !!rlang::sym(x_cat), dplyr::all_of(qc_cols)) |>
    tidyr::pivot_longer(cols = -c(ID, dplyr::all_of(x_cat)))

  ppp <- ggplot2::ggplot(meta_data, ggplot2::aes(x = !!rlang::sym(x_cat), y = value)) +
    ggplot2::geom_jitter(width = 0.1, color = "grey60", size = 0.3) +
    ggplot2::geom_boxplot(alpha = 0.5, outlier.shape = NA) +
    ggplot2::theme(axis.title = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    ggplot2::facet_wrap(ggplot2::vars(name), scales = "free_y")


  if (length(SO_list) > 1) {
    meta_data2 <-
      SO_list[[2]]@meta.data |>
      tibble::rownames_to_column("ID") |>
      dplyr::select(ID, !!rlang::sym(x_cat), dplyr::all_of(qc_cols)) |>
      tidyr::pivot_longer(cols = -c(ID, !!rlang::sym(x_cat))) |>
      dplyr::filter(!ID %in% meta_data$ID)
    diff <- ncol(SO_list[[2]]) - ncol(SO_list[[1]])
    message(diff, " cells were removed.")
    ppp <- ppp + ggplot2::geom_jitter(data = meta_data2, width = 0.1, color = "tomato2", size = 0.3)
  }

  # if (sec_axis_lin) {
  #   ppp <- ppp +
  #     ggplot2::scale_y_continuous(
  #       sec.axis = ggplot2::sec_axis(
  #         transform = \(x) x,
  #         breaks = log1p(breaks),
  #         labels = \(x) scales::label_number()(expm1(x))
  #       )
  #     )
  #   try(expr = {ppp <- ppp + ggplot2::scale_y_continuous(sec.axis = ggplot2::sec_axis(~expm1(.), breaks = breaks))},
  #       silent = T)
  # }

  return(ppp)
}

#' Plot common quality-control metrics on a linear scale
#'
#' Quickly visualizes selected quality-control metrics from one or two Seurat
#' objects. Metrics are shown as jittered points with boxplots, grouped by a
#' metadata column and faceted by QC metric.
#'
#' If only `SO1` is provided, all cells from `SO1` are plotted. If both `SO1`
#' and `SO2` are provided, the function orders the objects by cell number,
#' plots cells from the smaller object in grey, and overlays cells present only
#' in the larger object in red. This is useful for visualizing cells removed by
#' filtering.
#'
#' @param SO1 A Seurat object.
#' @param SO2 Optional second Seurat object, typically representing the object
#'   before or after filtering.
#' @param qc_cols Character vector of metadata columns containing QC metrics to
#'   plot. Only columns present in the provided Seurat object(s) are used.
#' @param x_cat Metadata column used as the x-axis grouping variable. Defaults
#'   to `"orig.ident"`.
#'
#' @return
#' A faceted `ggplot2` object showing QC metric distributions by `x_cat`.
#'
#' @details
#' Unlike `qc_plot_log()`, this function assumes that QC metrics are already on
#' their original linear scale and does not add a secondary axis.
#'
#' Missing QC columns are ignored unless none of the requested columns are found.
#' When two Seurat objects are supplied, the object with fewer cells is treated
#' as the retained/filtered object, and cells present only in the larger object
#' are overlaid in red.
#'
#' @examples
#' so_raw <- readRDS(system.file("extdata", "SO_5k_pbmc_v3_RNA_none_1_800_12_small.rds", package = "scexpr"))
#' so_filtered <- subset(so_raw, pct_mt<8)
#' qc_plot_lin(
#'   SO1 = so_filtered,
#'   SO2 = so_raw,
#'   qc_cols = c("nCount_RNA", "nFeature_RNA", "pct_mt"),
#'   x_cat = "orig.ident"
#' )
#'
#' qc_plot_lin(
#'   SO1 = so_raw,
#'   qc_cols = c("nCount_RNA", "nFeature_RNA", "pct_mt")
#' )
#' @export
qc_plot_lin <- function(SO1,
                        SO2 = NULL,
                        qc_cols = c(
                          "nCount_RNA",
                          "nFeature_RNA",
                          "pct_mt",
                          "dbl_score"),
                        x_cat = "orig.ident") {

  qc_cols <- intersect(qc_cols, names(SO1@meta.data))
  if (!is.null(SO2)) {
    qc_cols <- intersect(qc_cols, names(SO2@meta.data))
  }
  if (length(qc_cols) == 0) {
    stop("Non of qc_cols found in SOs.")
  }

  if(!x_cat %in% names(SO1@meta.data)) {
    stop("x_cat not found in SO1.")
  }

  if(!is.null(SO2) && !x_cat %in% names(SO1@meta.data)) {
    stop("x_cat not found in SO2.")
  }

  if (!is.null(SO2)) {
    SO_list <- list(SO1, SO2)
  } else {
    SO_list <- list(SO1)
  }
  SO_list <- SO_list[order(sapply(SO_list, ncol))]

  meta_data <-
    SO_list[[1]]@meta.data |>
    tibble::rownames_to_column("ID") |>
    dplyr::select(ID, !!rlang::sym(x_cat), dplyr::all_of(qc_cols)) |>
    tidyr::pivot_longer(cols = -c(ID, dplyr::all_of(x_cat)))

  ppp <- ggplot2::ggplot(meta_data, ggplot2::aes(x = !!rlang::sym(x_cat), y = value)) +
    ggplot2::geom_jitter(width = 0.1, color = "grey60", size = 0.3) +
    ggplot2::geom_boxplot(alpha = 0.5, outlier.shape = NA) +
    ggplot2::theme(axis.title = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    ggplot2::facet_wrap(ggplot2::vars(name), scales = "free_y")


  if (length(SO_list) > 1) {
    meta_data2 <-
      SO_list[[2]]@meta.data |>
      tibble::rownames_to_column("ID") |>
      dplyr::select(ID, !!rlang::sym(x_cat), dplyr::all_of(qc_cols)) |>
      tidyr::pivot_longer(cols = -c(ID, !!rlang::sym(x_cat))) |>
      dplyr::filter(!ID %in% meta_data$ID)
    diff <- ncol(SO_list[[2]]) - ncol(SO_list[[1]])
    message(diff, " cells were removed.")
    ppp <- ppp + ggplot2::geom_jitter(data = meta_data2, width = 0.1, color = "tomato2", size = 0.3)
  }

  return(ppp)
}




#' Generate QC plots for a Seurat object
#'
#' Creates a set of quality-control plots from a Seurat object, including
#' phenotype-level feature plots, clustering-level QC summaries, cluster
#' composition plots, and metadata-level QC parameter plots. The function uses
#' clustering information stored in `SO@misc$meta_clusterings` and
#' `SO@misc$clusterings`.
#'
#' @param SO A Seurat object. Must contain the requested QC columns in
#'   `SO@meta.data`, and clustering metadata referenced by
#'   `SO@misc$meta_clusterings` and/or `SO@misc$clusterings`.
#' @param qc_cols Character vector of QC metadata columns to plot. Columns not
#'   present in `SO@meta.data` are omitted with a message. Defaults to common
#'   RNA QC metrics including counts, features, mitochondrial percentage,
#'   doublet score, and soup-contamination estimates.
#' @param geom2 Character string specifying the secondary geometry passed to
#'   `make_stat_plot()`. Typically `"boxplot"` or another supported geometry.
#' @param save_path Optional character string giving a directory in which to save
#'   plots. If `NULL`, plots are returned but not saved.
#' @param reduction Character string naming the dimensionality reduction to use
#'   for phenotype-level feature plots. Defaults to `"tsne"`.
#' @param save_as Character string specifying the output file format when
#'   `save_path` is provided. Must be one of `"png"` or `"pdf"`.
#'
#' @returns A named list with three elements:
#' \describe{
#'   \item{`pheno`}{A phenotype-level QC feature plot.}
#'   \item{`meta`}{A named list of clustering-level QC plots.}
#'   \item{`meta2`}{A metadata-level QC parameter plot grouped by `orig.ident`.}
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' qc_plots <- qc_plot2(SO)
#'
#' qc_plots <- qc_plot2(
#'   SO,
#'   qc_cols = c("nCount_RNA_log", "nFeature_RNA_log", "pct_mt_log"),
#'   geom2 = "boxplot",
#'   reduction = "umap",
#'   save_path = "qc_plots",
#'   save_as = "png"
#' )
#' }
qc_plot2 <- function(SO,
                     qc_cols = c(
                       "nCount_RNA_log",
                       "nFeature_RNA_log",
                       "pct_mt_log",
                       "dbl_score",
                       "pct_soup_decontX",
                       "pct_soup_SoupX"
                     ),
                     geom2 = "boxplot",
                     save_path = NULL,
                     reduction = "tsne",
                     save_as = c("png", "pdf")) {

  scexpr:::.ensure_packages(c(
    "forcats",
    "ggforce",
    "ggpubr",
    "ggtext",
    "patchwork",
    "sp"
  ))


  # SO@misc data is used here!
  save_as <- rlang::arg_match(save_as)

  if (any(!qc_cols %in% names(SO@meta.data))) {
    message(paste(qc_cols[which(!qc_cols %in% names(SO@meta.data))], collapse = ", "), " not found in SO@meta.data. These will be excluded from plotting.")
    qc_cols <- intersect(qc_cols, names(SO@meta.data))
    if (length(qc_cols) == 0) {
      stop("No qc_cols left for plotting.")
    }
  }

  breaks <- c(seq(0, 1e1, 2e0),
              seq(0, 1e2, 2e1),
              seq(0, 1e3, 2e2),
              seq(0, 1e4, 2e3),
              seq(0, 1e5, 2e4))
  breaks <- breaks[which(breaks != 0)]


  red_name <- c(names(SO@misc$meta_clusterings), names(SO@misc$clusterings))
  clust_name <- unname(c(SO@misc$meta_clusterings, SO@misc$clusterings))

  qc_cols2 <- gsub("_log$", "", qc_cols)
  if ("nCount_RNA" %in% qc_cols2) {
    qc_p1.1 <- suppressMessages(feature_plot2(SO,
                                              features = "nCount_RNA",
                                              reduction = reduction,
                                              col_legend_d_args = list(
                                                ncol = 1,
                                                override.aes = list(size = 4),
                                                title = "..auto..",
                                                order = 1),
                                              col_steps = "sextiles",
                                              get_data_args = list(shuffle = T, order_discr = F)))
    qc_p1.2 <- suppressMessages(feature_plot2(SO,
                                              features = c(qc_cols2[which(qc_cols2 != "nCount_RNA")], "orig.ident", SO@misc$clusterings),
                                              reduction = reduction,
                                              col_legend_d_args = list(
                                                ncol = 1,
                                                override.aes = list(size = 4),
                                                title = "..auto..",
                                                order = 1),
                                              get_data_args = list(shuffle = T, order_discr = F, qmax = 99.5),
                                              combine = F))
    qc_p1 <- patchwork::wrap_plots(c(list(qc_p1.1), qc_p1.2))
  } else {
    qc_p1 <- suppressMessages(feature_plot2(SO,
                                            features = c(gsub("_log$", "", qc_cols), "orig.ident", SO@misc$clusterings),
                                            reduction = reduction,
                                            col_legend_d_args = list(
                                              ncol = 1,
                                              override.aes = list(size = 4),
                                              title = "..auto..",
                                              order = 1),
                                            get_data_args = list(shuffle = T, order_discr = F, qmax = 99.5)))
  }

  qc_p2 <- purrr::map2(purrr::set_names(red_name), clust_name,
                       function(red_name, clust_name) {

                         p11 <- feature_plot2(SO,
                                              features = clust_name,
                                              reduction = red_name,
                                              pt_size = 0.5)
                         p12 <- feature_plot2(SO,
                                              features = "orig.ident",
                                              reduction = red_name,
                                              pt_size = 0.5,
                                              get_data_args = list(shuffle = T, order_discr = F))
                         if (length(SO$orig.ident) > 20) {
                           p12 <- p12 + ggplot2::theme(legend.position = "none")
                         }
                         p13 <- freq_pie_chart(
                           SO = SO,
                           meta_col = clust_name,
                           label_rel_cutoff = 0.04)[["plot"]] +
                           ggplot2::theme(panel.background = ggplot2::element_rect(fill = "white"))

                         p1 <- patchwork::wrap_plots(p11, p12, p13,
                                                     ncol = 1,
                                                     heights = c(0.35,0.35,0.3))
                         p2 <- purrr::map(purrr::set_names(qc_cols), function(feature) {
                           make_stat_plot(
                             SO = SO,
                             feature = feature,
                             clust_name = clust_name,
                             geom2 = geom2,
                             breaks = breaks
                           )
                         })

                         p3 <- composition_barplot(obj = SO,
                                                   xvar = clust_name,
                                                   fillvar = "orig.ident")[["plot"]] +
                           ggplot2::theme_bw() +
                           ggplot2::theme(legend.position = "none",
                                          panel.grid.major.y = ggplot2::element_line(color = "grey95"),
                                          axis.title.y = ggplot2::element_blank(),
                                          axis.text.x = ggplot2::element_blank(),
                                          panel.grid.major.x = ggplot2::element_blank(),
                                          axis.title.x = ggplot2::element_blank()) +
                           ggplot2::facet_wrap(ggplot2::vars("rel cluster comp"))

                         return(patchwork::wrap_plots(p1, patchwork::wrap_plots(c(list(p3), p2), ncol = 2), nrow = 1, widths = c(0.4, 0.6)))
                       })

  qc_p3 <- qc_params_meta_cols(SO, meta_cols = "orig.ident", qc_cols = gsub("_log", "", qc_cols))

  message("save plots with: (replace out and, im_path)")
  show_command(ggplot2::ggsave(filename = "pheno_qc.png", plot = out[["pheno"]], device = grDevices::png, path = im_path, width = 10, height = 7))
  show_command(for (i in names(out[["meta"]])) {
    ggplot2::ggsave(filename = paste0(i, "_qc.png"), plot = out[["meta"]][[i]], device = grDevices::png, path = im_path, width = 12, height = 9)
  })
  show_command(ggplot2::ggsave(filename = "meta2_qc.png", plot = out[["meta2"]], device = grDevices::png, path = im_path, width = 5, height = 8))

  if (!is.null(save_path)) {
    ggplot2::ggsave(
      filename = paste0("pheno_qc.", save_as),
      plot = qc_p1,
      device = save_as,
      path = save_path,
      width = 10,
      height = 7,
      create.dir = T
    )

    for (i in names(qc_p2)) {
      ggplot2::ggsave(
        filename = paste0(i, "_qc.", save_as),
        plot = qc_p2[[i]],
        device = save_as,
        path = save_path,
        width = 12,
        height = 9
      )
    }
    ggplot2::ggsave(
      filename = paste0("meta2_qc.", save_as),
      plot = qc_p3,
      device = save_as,
      path = save_path,
      width = min(49, 4+0.5*length(unique(SO@meta.data$orig.ident))),
      height = 4+length(qc_cols)
    )
  }

  return(list(pheno = qc_p1, meta = qc_p2, meta2 = qc_p3))

}


### coloring in feature_plot_stat?

make_stat_plot <- function(SO, feature, clust_name, geom2, breaks) {

  plot <- feature_plot_stat(SO = SO,
                            features = feature,
                            expr_freq_size = 0,
                            #meta_col = SO@misc$clustering_colors,
                            meta_col = clust_name,
                            geom2 = geom2,
                            jitterwidth = 0.3) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_line(color = "grey95"),
                   axis.title.y = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_blank())

  if (grepl("_log$", feature)) {
    plot <- plot +
      ggplot2::scale_y_continuous(sec.axis = ggplot2::sec_axis(~ expm1(.),
                                                               breaks = breaks[intersect(which(breaks > min(expm1(SO@meta.data[[feature]]))),
                                                                                         which(breaks < max(expm1(SO@meta.data[[feature]]))))]))
  }
  return(plot)
}

show_command <- function(expr) {
  print(substitute(expr))
}
