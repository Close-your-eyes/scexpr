#' Plot Mapping Metrics by Sample
#'
#' Read delimited mapping-metric tables and create one bar plot per metric.
#' Column names are cleaned with [janitor::make_clean_names()].
#'
#' @param files A nonempty character vector of paths to readable, nonempty
#'   delimited files accepted by [vroom::vroom()]. Each file must contain a
#'   header and at least one data row, with numeric or percentage metrics in
#'   columns. Optional vector names must be unique and nonempty; they are used
#'   as sample labels. Otherwise, sample labels are the file positions.
#'
#' @details
#' Metric columns whose nonmissing entries all contain `"%"` are converted to
#' numeric after removing the percent signs, and their names receive the suffix
#' `"_pct"`. For example, `"25%"` becomes `25`, not `0.25`. Missing values are
#' preserved. All-missing metric columns are allowed. Other nonnumeric metrics
#' and percentage entries that cannot be converted to numbers cause an error.
#' Multiple rows from the same sample are stacked by [ggplot2::geom_col()].
#'
#' @return An invisibly returned named list of ggplot objects, one per metric.
#'   List names are the cleaned metric names, including any `"_pct"` suffix.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' files <- list.files(seqdir, "metrics_summary", recursive = T, full.names = T)
#' names(files) <- basename(dirname(dirname(files)))
#'
#' plots <- plot_mapping_metrics(c(
#'   sample_a = "sample_a/metrics_summary.csv",
#'   sample_b = "sample_b/metrics_summary.csv"
#' ))
#' plots[[1]]
#' }
plot_mapping_metrics <- function(files) {
  if (!is.character(files) || !is.null(dim(files)) || length(files) == 0L ||
      anyNA(files) || any(!nzchar(trimws(files)))) {
    stop("`files` must be a nonempty character vector of file paths without missing or blank entries.",
         call. = FALSE)
  }
  if (!is.null(names(files)) &&
      (anyNA(names(files)) || any(!nzchar(trimws(names(files)))) ||
       anyDuplicated(names(files)) > 0L)) {
    stop("Names of `files` must be unique, nonmissing, and nonempty.", call. = FALSE)
  }

  paths <- stats::setNames(path.expand(files), names(files))
  invalid_files <- !file.exists(paths) | dir.exists(paths) |
    file.access(paths, mode = 4L) != 0L
  if (any(invalid_files)) {
    stop("Files must exist and be readable regular files: ",
         paste(files[invalid_files], collapse = ", "), call. = FALSE)
  }
  if (any(file.info(paths)$size == 0L)) {
    stop("`files` must not contain empty files.", call. = FALSE)
  }
  for (pkg in c("vroom", "janitor")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package `", pkg, "` is required to plot mapping metrics.", call. = FALSE)
    }
  }

  df <- purrr::map_dfr(paths, function(path) {
    metrics <- vroom::vroom(path, show_col_types = FALSE, progress = FALSE)
    if (nrow(metrics) == 0L || ncol(metrics) == 0L) {
      stop("Each file must contain at least one metric and one data row: ",
           path, call. = FALSE)
    }
    if ("sample" %in% names(metrics)) {
      stop("Input column name `sample` is reserved for sample labels: ",
           path, call. = FALSE)
    }
    metrics
  }, .id = "sample")
  names(df) <- janitor::make_clean_names(names(df))
  metric_cols <- names(df)[-1L]

  # Select metric columns where every non-missing entry contains "%".
  pct_cols <- vapply(df[metric_cols], function(x) {
    any(!is.na(x)) && all(is.na(x) | grepl("%", x, fixed = TRUE))
  }, logical(1))
  pct_names <- metric_cols[pct_cols]

  # Remove "%" and convert to numeric without silently introducing NAs.
  df[pct_names] <- lapply(pct_names, function(name) {
    x <- df[[name]]
    values <- suppressWarnings(as.numeric(gsub("%", "", as.character(x), fixed = TRUE)))
    if (any(!is.na(x) & is.na(values))) {
      stop("Percentage metric `", name, "` contains values that cannot be converted to numeric.",
           call. = FALSE)
    }
    values
  })

  invalid_metrics <- metric_cols[!vapply(df[metric_cols], function(x) {
    is.numeric(x) || all(is.na(x))
  }, logical(1))]
  if (length(invalid_metrics) > 0L) {
    stop("Metric columns must be numeric or percentages: ",
         paste(invalid_metrics, collapse = ", "), call. = FALSE)
  }

  # Add "_pct" to percentage metric names, keeping names unique.
  names(df)[match(pct_names, names(df))] <- paste0(pct_names, "_pct")
  names(df) <- make.unique(names(df), sep = "_")

  plots <- purrr::map(purrr::set_names(names(df)[-1L]), function(x) {
    ggplot2::ggplot(df, ggplot2::aes(sample, !!rlang::sym(x))) +
      ggplot2::geom_col() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  })
  return(plots)
}
