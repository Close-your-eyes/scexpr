#' Plot Ranked UMI Counts per Droplet
#'
#' Read 10x Genomics HDF5 count matrices, rank droplets by total UMI count
#' within each file, and plot barcode-rank curves on logarithmic axes.
#' Estimate the empty-droplet plateau for each file.
#'
#' @param h5_file_paths A character vector of paths to 10x Genomics HDF5
#'   count matrices. Optional vector names are used as file identifiers;
#'   otherwise, positional identifiers are used.
#'
#' @details
#' Each file must contain a single feature matrix, as returned by
#' \code{Seurat::Read10X_h5()}. UMI counts are summed across all features
#' for each barcode.
#'
#' For ambient RNA assessment, supply raw, unfiltered matrices containing
#' empty droplets. Zero-count droplets cannot be displayed on the
#' logarithmic y-axis.
#'
#' Plateau estimates are calculated using \code{estimate_empty_plateau()},
#' which must be available. Estimates describe the barcode-rank curve
#' and do not establish whether individual droplets contain cells.
#'
#' @returns A named list containing:
#' \describe{
#'   \item{data}{A tibble with columns \code{file}, \code{cell} (barcode),
#'     \code{umi} (total UMI count), and \code{rank} (descending UMI rank
#'     within each file). Ties receive sequential ranks.}
#'   \item{plot}{A ggplot object showing total UMI count against barcode
#'     rank, with logarithmic axes and curves coloured by file.}
#'   \item{plateaus}{A tibble containing file identifiers and the results
#'     from \code{estimate_empty_plateau()}, including estimated plateau
#'     heights, selected rank intervals, and diagnostic statuses.}
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' paths <- c(
#'   sample1 = "/path/to/sample1/raw_feature_bc_matrix.h5",
#'   sample2 = "/path/to/sample2/raw_feature_bc_matrix.h5"
#' )
#'
#' result <- plot_UMI_per_cell_ranked(paths)
#' print(result$plot)
#' result$plateaus
#' }
plot_UMI_per_cell_ranked <- function(h5_file_paths) {

  df <- purrr::map_dfr(h5_file_paths, function(x) {

    y <- Matrix::colSums(Seurat::Read10X_h5(x))
    y <- tibble::enframe(y, name = "cell", value = "umi")
    y |>
      dplyr::arrange(-umi) |>
      dplyr::mutate(rank = dplyr::row_number())

  }, .id = "file")

  plot <- ggplot2::ggplot(df, ggplot2::aes(x = rank, y = umi, color = file)) +
    ggplot2::geom_line() +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_log10() +
    ggplot2::scale_color_manual(values = colrr::col_pal("custom", n = unique(df$file)))


  # check 'Prior on counts for empty droplets' or 'Largest surely-empty droplet' from raw_feature_bc_matrix.log
  plateaus <- purrr::map_dfr(split(df$umi, df$file), estimate_empty_plateau, .id = "file")

  return(list(
    data = df,
    plot = plot,
    plateaus = plateaus
  ))
}


# Estimate a descriptive empty-droplet plateau height from RAW UMI totals.
# Base R only. This is a custom heuristic, not CellBender's prior estimator.
# A rank curve alone cannot verify that droplets are empty.
#
# Rule:
#   x = log10(rank), y = log10(total UMI).
#   1. Find the most negative smoothed derivative where UMI >= min_drop_umi.
#   2. Require a pronounced drop (derivative <= -1).
#   3. After the drop, find the first window spanning width log10-rank units
#      in which >= 90% of derivatives satisfy abs(slope) <= slope_tol.
#   4. Report the median of ORIGINAL counts in the selected rank interval.
#
# Defaults are starting settings, not biological constants. min_drop_umi
# restricts the drop search to avoid the low-count tail. min_plateau_umi
# excludes the discrete floor. Tune these for very low/high RNA datasets.
# width = 0.5 spans a 10^0.5 = 3.16-fold range of barcode ranks.
estimate_empty_plateau <- function(umi, min_drop_umi = 100,
                                   slope_tol = 0.6, width = 0.5,
                                   min_rank = 50, min_plateau_umi = 5,
                                   grid_n = 1000, spar = 0.55) {
  stopifnot(is.numeric(umi), all(is.finite(umi)), all(umi >= 0),
            min_drop_umi > 0, slope_tol > 0, width > 0,
            min_rank >= 2, min_plateau_umi > 0, grid_n >= 100)
  u <- sort(umi[umi > 0], decreasing = TRUE)
  failure <- function(status) data.frame(
    height_umi = NA_real_, rank_from = NA_integer_, rank_to = NA_integer_,
    status = status)
  if (length(u) <= min_rank * 10^width)
    return(failure('insufficient rank range'))

  # Equal spacing in LOG rank prevents the many low-count droplets from
  # dominating the curve fit simply because there are more of them.
  x <- seq(log10(min_rank), log10(length(u)), length.out = grid_n)
  y <- approx(log10(seq_along(u)), log10(u), xout = x)$y
  fit <- smooth.spline(x, y, spar = spar)
  slope <- predict(fit, x, deriv = 1)$y
  eligible <- which(y >= log10(min_drop_umi))
  if (!length(eligible)) return(failure('no eligible drop region'))
  drop <- eligible[which.min(slope[eligible])]
  if (slope[drop] > -1) return(failure('no pronounced drop'))

  starts <- which(x > x[drop] & x + width <= max(x))
  for (j in starts) {
    k <- which(x >= x[j] & x <= x[j] + width)
    shallow <- mean(abs(slope[k]) <= slope_tol) >= 0.9
    above_floor <- min(y[k]) >= log10(min_plateau_umi)
    if (shallow && above_floor) {
      lo <- ceiling(10^x[j])
      hi <- min(length(u), floor(10^(x[j] + width)))
      return(data.frame(height_umi = median(u[seq.int(lo, hi)]),
                        rank_from = lo, rank_to = hi,
                        status = 'candidate plateau; inspect plot'))
    }
  }
  failure('no sustained shallow region after drop')
}
