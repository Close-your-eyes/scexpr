#' Tabulate a Seurat metadata column
#'
#' @param obj A Seurat object containing at least one cell.
#' @param meta_col A single, nonempty metadata column name. The column must be
#'   an atomic vector without dimensions. Names `n` and `freq` are reserved for
#'   the count and frequency columns in the result.
#' @param round_freq Optional number of decimal places for sum-preserving
#'   rounding of frequencies: a whole number from 0 to 308, or `NULL`.
#' @param output Table format, either `"kable"` (the default) or `"gt"`.
#'
#' @return A knitr kable or gt table with counts and relative frequencies,
#'   sorted by increasing count. Missing metadata values are included.
#' @export
kable_meta_table <- function(obj,
                             meta_col = "orig.ident",
                             round_freq = NULL,
                             output = c("kable", "gt")) {

  if (missing(obj) || !inherits(obj, "Seurat")) {
    stop("'obj' must be a Seurat object.", call. = FALSE)
  }
  if (!is.character(meta_col) || !is.null(dim(meta_col)) ||
      length(meta_col) != 1L || is.na(meta_col) || !nzchar(meta_col)) {
    stop("'meta_col' must be a single, non-missing, nonempty character string.",
         call. = FALSE)
  }
  meta <- obj@meta.data
  if (!meta_col %in% colnames(meta)) {
    stop("'meta_col' must name a column in 'obj@meta.data'.", call. = FALSE)
  }
  if (meta_col %in% c("n", "freq")) {
    stop("'meta_col' cannot be 'n' or 'freq'; these names are reserved for the result.",
         call. = FALSE)
  }
  if (nrow(meta) == 0L) {
    stop("'obj' must contain at least one cell.", call. = FALSE)
  }
  values <- meta[[meta_col]]
  if (!is.atomic(values) || !is.null(dim(values))) {
    stop("The metadata column selected by 'meta_col' must be an atomic vector without dimensions.",
         call. = FALSE)
  }
  if (!is.null(round_freq) &&
      (!is.numeric(round_freq) || !is.null(dim(round_freq)) ||
       length(round_freq) != 1L || !is.finite(round_freq) ||
       round_freq < 0 || round_freq > 308 || round_freq != floor(round_freq))) {
    stop("'round_freq' must be NULL or a single whole number from 0 to 308.",
         call. = FALSE)
  }
  output <- rlang::arg_match(output)

  packages <- if (output == "kable") "knitr" else "brathering"
  if (!is.null(round_freq)) {
    packages <- c(packages, "brathering")
  }
  scexpr:::.ensure_packages(packages)

  counts <- sort(c(table(values, useNA = "ifany")))
  df <- tibble::tibble(!!meta_col := names(counts),
                       n = unname(counts),
                       freq = n/sum(n))

  if (!is.null(round_freq)) {
    df$freq <- brathering::round2(df$freq, digits = round_freq)
  }

  if (output == "kable") {
    knitr::kable(df)
  } else {
    brathering::gt_tight(df)
  }
}
