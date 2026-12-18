#' Retrieve UniProt annotations in chunks
#'
#' @param genes Character vector of official gene symbols, without missing values.
#' @param organism_id NCBI taxonomy identifier. Defaults to 9606 (human).
#' @param reviewed_only Restrict results to reviewed Swiss-Prot entries.
#' @param chunk_size Maximum number of unique genes per request. Defaults to 20.
#' @param max_tries Maximum request attempts per chunk, including the first.
#' @param max_seconds Retry time budget in seconds per chunk.
#'
#' @details
#' Requests run sequentially, with a one-second pause between chunks.
#' Rate-limited requests are retried automatically.
#' Matches are joined using primary gene symbols.
#' Input order and repeated genes are preserved; unmatched genes receive NA.
#' Multiple matching entries produce multiple rows.
#'
#' @return A data frame with columns `gene`, `uniprot_id`, `protein_name`,
#'   `function_text`, `location`, and `tissue_specificity`.
#'
#' @examples
#' \dontrun{
#' annotations <- get_uniprot_annotations(
#'   c("SLC16A3", "SLC25A39", "SLCO4C1"),
#'   chunk_size = 20
#' )
#' }
#'
#' @export
get_uniprot_annotations <- function(
        genes,
        organism_id = 9606,
        reviewed_only = TRUE,
        chunk_size = 20,
        max_tries = 6,
        max_seconds = 300
) {
    if (!requireNamespace("httr2", quietly = TRUE)) {
        stop("Install httr2 first: install.packages('httr2')")
    }

    if (!is.character(genes) || !length(genes) || anyNA(genes)) {
        stop("genes must be a non-empty character vector without NA values.")
    }

    genes <- trimws(genes)

    if (any(!grepl("^[A-Za-z0-9_.-]+$", genes))) {
        stop("Invalid gene symbols.")
    }

    if (!is.numeric(chunk_size) || length(chunk_size) != 1L ||
        !is.finite(chunk_size) || chunk_size < 1 ||
        chunk_size != floor(chunk_size)) {
        stop("chunk_size must be a positive whole number.")
    }

    fields <- c(
        uniprot_id         = "accession",
        gene               = "gene_primary",
        protein_name       = "protein_name",
        function_text      = "cc_function",
        location           = "cc_subcellular_location",
        tissue_specificity = "cc_tissue_specificity"
    )

    unique_genes <- unique(genes)
    chunks <- split(
        unique_genes,
        ceiling(seq_along(unique_genes) / chunk_size)
    )

    results <- vector("list", length(chunks))

    for (i in seq_along(chunks)) {
        if (i > 1L) Sys.sleep(1)

        message(sprintf("Fetching chunk %d/%d", i, length(chunks)))

        query <- paste0(
            "organism_id:", organism_id,
            if (reviewed_only) " AND reviewed:true" else "",
            " AND (",
            paste0("gene_exact:", chunks[[i]], collapse = " OR "),
            ")"
        )

        response <- httr2::request(
            "https://rest.uniprot.org/uniprotkb/stream"
        ) |>
            httr2::req_url_query(
                query = query,
                format = "tsv",
                fields = paste(unname(fields), collapse = ",")
            ) |>
            httr2::req_timeout(120) |>
            httr2::req_retry(
                max_tries = max_tries,
                max_seconds = max_seconds,
                backoff = function(attempt) min(60, 10 * 2^(attempt - 1))
            ) |>
            httr2::req_error(
                body = function(resp) httr2::resp_body_string(resp)
            ) |>
            httr2::req_perform()

        results[[i]] <- read.delim(
            text = httr2::resp_body_string(response),
            quote = "",
            comment.char = "",
            check.names = FALSE,
            colClasses = "character",
            na.strings = "",
            stringsAsFactors = FALSE
        )

        names(results[[i]]) <- names(fields)
    }

    annotations <- unique(do.call(rbind, results))

    result <- merge(
        data.frame(gene = genes, input_order = seq_along(genes)),
        annotations,
        by = "gene",
        all.x = TRUE,
        sort = FALSE
    )

    result <- result[order(result$input_order), ]
    result$input_order <- NULL
    rownames(result) <- NULL

    result$location2 <- extract_uniprot_locations(result$location)

    return(result)
}


#' Extract location names from UniProt annotations
#'
#' @param x Character vector of UniProt subcellular location annotations.
#' @param collapse Separator between locations; NULL returns a list.
#' @return Character vector, or a list when collapse is NULL.
extract_uniprot_locations <- function(x, collapse = "; ") {
  parsed <- lapply(as.character(x), function(s) {
    if (is.na(s) || !nzchar(trimws(s))) return(character())

    s <- gsub("[\r\n\t]+", " ", s)

    # Handle separate annotations, including isoform-specific blocks
    blocks <- strsplit(
      s, "SUBCELLULAR LOCATION:", fixed = TRUE
    )[[1]]

    # Remove notes separately so later annotation blocks survive
    blocks <- sub("Note=.*$", "", blocks)

    # Remove evidence codes, molecule/isoform labels and legacy flags
    blocks <- gsub("\\{[^}]*\\}", "", blocks)
    blocks <- gsub(
      "\\[[^]]*\\]\\s*:\\s*", "", blocks, perl = TRUE
    )
    blocks <- gsub(
      "\\((By similarity|Probable|Potential)\\)", "", blocks
    )

    statements <- unlist(
      strsplit(blocks, ".", fixed = TRUE),
      use.names = FALSE
    )

    # Discard topology and orientation after the first semicolon
    locations <- trimws(sub(";.*$", "", statements))

    unique(locations[nzchar(locations)])
  })

  if (is.null(collapse)) return(parsed)

  vapply(parsed, function(z) {
    if (length(z)) paste(z, collapse = collapse) else NA_character_
  }, character(1), USE.NAMES = FALSE)
}
