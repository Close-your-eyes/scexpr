#' Convert CellBender output to an HDF5 count file
#'
#' Reads a CellBender count matrix and writes it using
#' \code{countmat_to_hdf5()} in the same directory as the input file.
#'
#' @param file Character scalar. Path to a CellBender HDF5 output file.
#'
#' @return The value returned by \code{countmat_to_hdf5()}.
#' @seealso \code{\link{cellbender_read}}
#' @export
cellbender_convert_to_readable_h5 <- function(file) {
  counts <- cellbender_read(file)
  countmat_to_hdf5(counts, types = "HDF5",
                   out_dir = dirname(file),
                   sub_dir = NULL)
}

#' Read a sparse count matrix from CellBender output
#'
#' Reads counts, features, and barcodes from the \code{matrix} group of a
#' CellBender HDF5 file. Feature names or identifiers are made unique with
#' \code{make.unique()}.
#'
#' @param filename Character scalar. Path to a CellBender HDF5 output file.
#' @param use.names Logical scalar. If \code{TRUE}, use feature names as row
#'   names; otherwise, use feature identifiers.
#'
#' @return A sparse numeric matrix with features as rows and cells as columns.
#'   Row names are unique feature names or identifiers, and column names are
#'   cell barcodes.
#' @export
cellbender_read <- function(filename, use.names = TRUE) {
  f <- hdf5r::H5File$new(filename, mode = "r")
  on.exit(f$close_all(), add = TRUE)

  m <- f[["matrix"]]

  feature_field <- if (use.names) "features/name" else "features/id"
  features <- as.character(m[[feature_field]][])

  Matrix::sparseMatrix(
    i = as.integer(m[["indices"]][]),
    p = as.integer(m[["indptr"]][]),
    x = as.numeric(m[["data"]][]),
    dims = as.integer(m[["shape"]][]),
    dimnames = list(
      make.unique(features),
      as.character(m[["barcodes"]][])
    ),
    index1 = FALSE
  )
}
