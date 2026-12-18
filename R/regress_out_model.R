#' Fit a reusable model for regressing covariates out of expression
#'
#' Fit a separate ordinary least-squares regression for each gene and retain
#' the coefficients for use with reference or new cells.
#'
#' @param data.expr A numeric genes-by-cells matrix, or a matrix from the
#'   \pkg{Matrix} package. Gene and cell names must be nonempty and unique.
#'   Values may be UMI counts or normalized expression, but the same input
#'   scale must be used when applying the model.
#' @param latent.data A data frame or matrix with named cell rows and named
#'   covariate columns. Rows are matched to \code{colnames(data.expr)};
#'   additional rows are ignored. All supplied columns are fitted jointly
#'   with an intercept. Covariates may be numeric, logical, factors, or
#'   character vectors; character covariates are converted to factors.
#'   Values must not be missing or nonfinite.
#'
#' @details
#' This reproduces the regression stage of Seurat's
#' \code{RegressOutMatrix(model.use = "linear", use.umi = FALSE)}.
#' It does not perform normalization, minimum shifting, log transformation,
#' centering, scaling, or clipping. It does not call Seurat or require it.
#'
#' Every fitted design column must be linearly independent. Constant or
#' redundant covariates cause an error. Factor levels and contrasts are
#' retained so that predictions use the reference encoding.
#'
#' Expression is converted to a dense matrix during fitting. Memory use
#' therefore grows with the number of genes times the number of cells.
#'
#' @return An object of class \code{regress_out_model}: a list containing
#'   \code{coefficients} (design columns by genes), \code{genes},
#'   \code{variables}, \code{terms}, \code{xlevels}, and \code{contrasts}.
#'   The object can be saved with \code{saveRDS()} and restored with
#'   \code{readRDS()}.
#' @seealso \code{\link{ApplyRegressOutModel}}
#' @examples
#' \dontrun{
#' counts <- matrix(
#'   seq_len(20), nrow = 4,
#'   dimnames = list(paste0("gene", 1:4), paste0("cell", 1:5))
#' )
#' covariates <- data.frame(
#'   percent.mt = c(3, 8, 2, 4, 6), row.names = colnames(counts)
#' )
#' model <- FitRegressOutModel(counts, covariates)
#' residuals <- ApplyRegressOutModel(model, counts, covariates)
#'
#'
#' # equivalent call to Seurats function:
#' seu <- readRDS(system.file("extdata", "SO_5k_pbmc_v3_RNA_none_1_800_12_small.rds",
#'                            package = "scexpr"))
#' res_seurat <- Seurat:::RegressOutMatrix(
#'   data.expr = scexpr::get_layer(seu, layer = "counts"),
#'   latent.data = seu@meta.data[,"pct_mt",drop = F],
#'   features.regress = NULL,
#'   model.use = "linear",
#'   use.umi = FALSE,
#'   verbose = FALSE)
#'
#' # Fit-and-apply functions
#' model <- regress_out_model_fit(scexpr::get_layer(seu, layer = "counts"),
#'                                seu@meta.data[,"pct_mt",drop = F])
#' res_custom <- regress_out_model_apply(model,
#'                                       scexpr::get_layer(seu, layer = "counts"),
#'                                       seu@meta.data[,"pct_mt",drop = F])
#'
#' all.equal(res_custom, res_seurat, tolerance = 1e-8)
#' }
#' @export
regress_out_model_fit <- function(data.expr, latent.data) {
  if (!(is.matrix(data.expr) || inherits(data.expr, "Matrix"))) {
    stop("data.expr must be a matrix.", call. = FALSE)
  }
  data.expr <- as.matrix(data.expr)
  if (!is.numeric(data.expr) || any(dim(data.expr) == 0L) ||
      any(!is.finite(data.expr))) {
    stop("data.expr must be nonempty, numeric, and finite.", call. = FALSE)
  }
  if (is.null(rownames(data.expr)) || is.null(colnames(data.expr)) ||
      anyNA(rownames(data.expr)) || anyNA(colnames(data.expr)) ||
      any(!nzchar(rownames(data.expr))) || any(!nzchar(colnames(data.expr))) ||
      anyDuplicated(rownames(data.expr)) || anyDuplicated(colnames(data.expr))) {
    stop("data.expr must have nonempty, unique gene and cell names.",
         call. = FALSE)
  }
  if (!(is.data.frame(latent.data) || is.matrix(latent.data))) {
    stop("latent.data must be a data frame or matrix.", call. = FALSE)
  }
  if (is.null(colnames(latent.data)) || ncol(latent.data) == 0L ||
      anyNA(colnames(latent.data)) || any(!nzchar(colnames(latent.data))) ||
      anyDuplicated(colnames(latent.data))) {
    stop("latent.data must have nonempty, unique covariate names.",
         call. = FALSE)
  }
  if (is.null(rownames(latent.data)) || anyDuplicated(rownames(latent.data)) ||
      !all(colnames(data.expr) %in% rownames(latent.data))) {
    stop("latent.data must have unique cell rows covering data.expr.",
         call. = FALSE)
  }
  latent.data <- as.data.frame(latent.data, optional = TRUE)
  latent.data <- latent.data[colnames(data.expr), , drop = FALSE]
  supported <- vapply(latent.data, function(x) {
    is.numeric(x) || is.logical(x) || is.factor(x) || is.character(x)
  }, logical(1))
  if (!all(supported)) {
    stop("Covariates must be numeric, logical, factors, or character vectors.",
         call. = FALSE)
  }
  latent.data[] <- lapply(latent.data, function(x) {
    if (is.character(x)) factor(x) else x
  })

  # A base environment avoids retaining expression data through a formula.
  formula <- stats::as.formula("~ .", env = baseenv())
  frame <- stats::model.frame(
    formula, data = latent.data, na.action = stats::na.fail,
    drop.unused.levels = TRUE
  )
  design <- stats::model.matrix(attr(frame, "terms"), data = frame)
  if (any(!is.finite(design))) {
    stop("Covariates must be finite.", call. = FALSE)
  }
  fit <- qr(design)
  if (fit$rank < ncol(design)) {
    stop("The design is rank deficient; remove constant or redundant covariates.",
         call. = FALSE)
  }

  structure(list(
    coefficients = qr.coef(fit, t(data.expr)),
    genes = rownames(data.expr),
    variables = colnames(latent.data),
    terms = attr(frame, "terms"),
    xlevels = lapply(frame[vapply(frame, is.factor, logical(1))], levels),
    contrasts = attr(design, "contrasts")
  ), class = "regress_out_model")
}

#' Apply a reference regression model without refitting
#'
#' Subtract expression predicted by a previously fitted model, using its
#' fixed coefficients and reference covariate encoding.
#'
#' @param model A model returned by \code{FitRegressOutModel()}.
#' @param data.expr A numeric genes-by-cells matrix, or a matrix from the
#'   \pkg{Matrix} package, on the same input scale used during fitting.
#'   All fitted genes must be present. Extra genes are ignored; gene rows
#'   are reordered to the reference order. Cell names must be unique.
#' @param latent.data A data frame or matrix with named cell rows. All
#'   reference covariate columns must be present, with compatible types.
#'   Rows are matched to the expression matrix's cell columns. Additional
#'   rows and columns are ignored. Missing or nonfinite covariates and
#'   previously unseen factor levels are rejected.
#'
#' @details
#' Returns observed expression minus the expression predicted by the
#' reference coefficients, including the reference intercept. The model
#' is never refitted, so a cell's residuals are independent of which other
#' cells are supplied in the same call, provided its expression and
#' covariates are unchanged.
#'
#' The output contains residuals, not corrected UMI counts: negative and
#' fractional values are expected. No minimum shifting, log transformation,
#' centering, scaling, or clipping is performed. Subsequent transformations
#' must also use fixed reference parameters if values are to remain stable.
#'
#' Expression, predictions, and residuals are dense matrices. For large
#' datasets, apply the model to batches of cells to limit memory use.
#'
#' @return A dense numeric genes-by-cells residual matrix, with genes in
#'   reference order and cells in the order of \code{data.expr}.
#' @seealso \code{\link{FitRegressOutModel}}
#' @export
regress_out_model_apply <- function(model, data.expr, latent.data) {
  if (!inherits(model, "regress_out_model")) {
    stop("model must be returned by FitRegressOutModel().", call. = FALSE)
  }
  if (!(is.matrix(data.expr) || inherits(data.expr, "Matrix"))) {
    stop("data.expr must be a matrix.", call. = FALSE)
  }
  if (is.null(rownames(data.expr)) || anyDuplicated(rownames(data.expr)) ||
      !all(model$genes %in% rownames(data.expr))) {
    stop("data.expr must contain every reference gene with unique gene names.",
         call. = FALSE)
  }
  if (is.null(colnames(data.expr)) || ncol(data.expr) == 0L ||
      anyNA(colnames(data.expr)) || any(!nzchar(colnames(data.expr))) ||
      anyDuplicated(colnames(data.expr))) {
    stop("data.expr must have nonempty, unique cell names.", call. = FALSE)
  }
  data.expr <- as.matrix(data.expr[model$genes, , drop = FALSE])
  if (!is.numeric(data.expr) || any(!is.finite(data.expr))) {
    stop("data.expr must be numeric and finite.", call. = FALSE)
  }
  if (!(is.data.frame(latent.data) || is.matrix(latent.data))) {
    stop("latent.data must be a data frame or matrix.", call. = FALSE)
  }
  if (anyDuplicated(colnames(latent.data)) ||
      !all(model$variables %in% colnames(latent.data))) {
    stop("latent.data must contain every reference covariate with unique names.",
         call. = FALSE)
  }
  if (is.null(rownames(latent.data)) || anyDuplicated(rownames(latent.data)) ||
      !all(colnames(data.expr) %in% rownames(latent.data))) {
    stop("latent.data must have unique cell rows covering data.expr.",
         call. = FALSE)
  }
  latent.data <- as.data.frame(latent.data, optional = TRUE)
  latent.data <- latent.data[colnames(data.expr), model$variables, drop = FALSE]
  frame <- stats::model.frame(
    model$terms, data = latent.data, xlev = model$xlevels,
    na.action = stats::na.fail
  )
  # Reject a changed covariate type before constructing the design matrix.
  compatible <- vapply(model$variables, function(variable) {
    expected <- attr(model$terms, "dataClasses")[[variable]]
    value <- frame[[variable]]
    switch(expected,
           numeric = is.numeric(value),
           logical = is.logical(value),
           factor = is.factor(value) && !is.ordered(value),
           ordered = is.ordered(value),
           FALSE
    )
  }, logical(1))
  if (!all(compatible)) {
    stop("Covariate types must match those used to fit the model.",
         call. = FALSE)
  }
  design <- stats::model.matrix(
    model$terms, data = frame, contrasts.arg = model$contrasts
  )
  if (!identical(colnames(design), rownames(model$coefficients)) ||
      any(!is.finite(design))) {
    stop("The covariate design must match the reference and be finite.",
         call. = FALSE)
  }

  data.expr - t(design %*% model$coefficients)
}
