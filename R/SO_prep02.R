#' Prepare a Seurat object for downstream analysis
#'
#' Normalize one or more sample-level Seurat objects, select variable features,
#' merge or integrate samples, run PCA, correct batch effects, find neighbors,
#' cluster cells, calculate UMAP and/or t-SNE embeddings, and optionally
#' transfer reference cell-type labels. The result can also be reduced in size
#' and saved as an RDS file.
#'
#' @details
#' `SO_prep02()` supports three multi-sample workflows:
#'
#' * `batch_corr = "harmony"` merges samples and runs Harmony after PCA.
#' * `batch_corr = "integration"` uses Seurat anchors and `IntegrateData()`.
#' * `batch_corr = "none"` merges samples without batch correction.
#'
#' A single retained sample always uses `batch_corr = "none"`. The value
#' `"RNA"` for `normalization` is an alias for `"LogNormalize"`. With multiple
#' samples,
#' `hvf_determination_before_merge` controls whether variable features (and, for
#' SCT, transformation) are determined separately before merging or on the
#' merged object.
#'
#' Input objects are reconstructed from their RNA count layers and metadata
#' before processing. Existing reductions, graphs, commands, and non-RNA assays
#' are therefore not carried forward. Cells and samples are filtered before
#' this reconstruction.
#'
#' The function sets `future.globals.maxSize` to 20 GiB. It also checks for
#' required packages and attempts to install missing dependencies. Interactive
#' feature and PC selection are automatically disabled outside an interactive R
#' session.
#'
#' @param SO_unprocessed A Seurat object, a list of sample-level Seurat objects,
#'   a named list of dense or sparse gene-by-cell UMI matrices, a character
#'   vector of RDS paths, or a list containing one RDS path per element. Each
#'   RDS file may contain one Seurat object, one dense or sparse UMI matrix, a
#'   list of Seurat objects, or a named list of UMI matrices. Existing names are
#'   preserved; missing names are derived from file names or generated as
#'   `sample_1`, `sample_2`, and so on. Matrix lists must be named, and every
#'   matrix must have unique, non-empty gene and cell names.
#' @param samples Optional character vector naming the input samples to retain.
#'   Matching is case-insensitive. By default, all samples are used.
#' @param cells Optional character vector of cell names to retain. Objects with
#'   no matching cells are removed. By default, all cells are used.
#' @param features Optional character vector of genes to retain when rebuilding
#'   each sample from RNA counts. By default, all genes are used.
#' @param features_invert Logical. If `TRUE`, exclude the genes listed in
#'   `features`.
#' @param min_cells Minimum number of cells required after cell selection and
#'   downsampling. Smaller objects are removed. Defaults to `50`.
#' @param downsample Per-object downsampling target. A value between `0` and `1`
#'   is the fraction of cells to retain; a value above `1` is the target number
#'   of cells. With uniform downsampling, `1` retains all cells. Absolute
#'   targets below `min_cells` are raised to `min_cells`.
#' @param downsample_method Downsampling strategy: `"uniform"` uses uniform
#'   random sampling, whereas `"leverage"` samples using Seurat leverage
#'   scores. For leverage sampling, use `0 < downsample < 1` or `downsample > 1`
#'   so that a target cell count can be derived.
#' @param export_prefix Optional string included in the generated RDS filename.
#' @param reductions Character vector containing one or both of `"umap"` and
#'   `"tsne"`, or `NULL` to skip both. Embeddings use Harmony coordinates when
#'   Harmony is active and PCA coordinates otherwise. In the Seurat integration
#'   workflow, PCA is calculated after integration.
#' @param nhvf Number of highly variable features requested from
#'   `SCTransform()`, `FindVariableFeatures()`, or
#'   `SelectIntegrationFeatures()`, as applicable.
#' @param npcs Number of principal components to calculate. This also sets the
#'   upper end of the default dimension selections in `RunUMAP_args`.
#'   Interactive PC selection initially calculates at least 50 components.
#' @param normalization Normalization method. `"SCT"` uses `SCTransform()`;
#'   `"RNA"` and `"LogNormalize"` both use the standard log-normalization
#'   workflow.
#' @param scaling Scaling method for log-normalized data. `"scale"` uses
#'   `Seurat::ScaleData()` and `"clr_shifted"` uses
#'   [proportional_fit_pachterlab()].
#' @param hvf_determination_before_merge Logical; determine variable features
#'   separately in each sample before merging. If `FALSE`, determine them on the
#'   merged object. This option also determines whether SCT is first run per
#'   sample or after merging in the Harmony/no-correction workflow.
#' @param batch_corr Batch-correction strategy: `"harmony"`, `"integration"`,
#'   or `"none"`. Batch correction is disabled when only one sample remains.
#' @param vars.to.regress Optional metadata variables passed to `SCTransform()`
#'   or `ScaleData()`. These regressions are independent of `batch_corr`; they
#'   are generally most useful for technical covariates such as mitochondrial
#'   percentage.
#' @param seed Random seed forwarded to PCA, SCT, UMAP, t-SNE, and other
#'   supported steps.
#' @param save_path Optional directory in which to save the processed object.
#'   If `NULL`, the object is returned without being written to disk. Missing
#'   directories are created recursively.
#' @param save_ext Output extension. Currently only `"rds"` is supported.
#' @param celltype_refs Optional named list of reference data sets for SingleR
#'   annotation. Each reference may be a `SummarizedExperiment`, Seurat object,
#'   or gene-by-cell matrix.
#' @param celltype_label Reference label fields to use. Supply one character
#'   vector, which is recycled across references, or a list with one entry per
#'   element of `celltype_refs`. Each entry may contain multiple label fields.
#' @param celltype_ref_clusters Optional metadata column containing clusters for
#'   grouped SingleR annotation. When omitted or unavailable in the processed
#'   object, annotation is performed at single-cell resolution.
#' @param sacrifice_count_slot Logical. If `TRUE`, remove the RNA counts before
#'   returning or saving the object. RNA count column sums are always stored in
#'   `Misc(SO, "RNA_count_colSums")`.
#' @param var_feature_filter Optional character vector of genes to exclude from
#'   the variable-feature set. Variable-feature selection may be rerun to retain
#'   the requested number of features after exclusion. This changes PCA and all
#'   downstream analyses based on it.
#' @param var_feature_set Optional character vector used as the variable-feature
#'   set. Duplicate names are removed. Interactive variable-feature selection is
#'   skipped when this argument is supplied.
#' @param verbose Logical; show messages and progress output from supported
#'   processing steps.
#' @param FindVariableFeatures_args Named list of additional arguments for
#'   `Seurat::FindVariableFeatures()`. `object`, `assay`, and `verbose` are
#'   controlled internally; `nfeatures` is set from `nhvf`.
#' @param SCtransform_args Named list of additional arguments for
#'   `Seurat::SCTransform()`. `object`, `assay`, `new.assay.name`, `seed.use`,
#'   and `verbose` are controlled internally; `variable.features.n` is set from
#'   `nhvf`.
#' @param RunPCA_args Named list of additional arguments for
#'   `Seurat::RunPCA()`. `npcs`, `seed.use`, `verbose`, and `reduction.name` are
#'   controlled internally; `assay` and `reduction.key` are ignored.
#' @param RunUMAP_args Named list containing `dims` and UMAP settings. Supply
#'   `dims` as a vector of component indices for one dimension set, such as
#'   `dims = seq_len(20)`, or as a list of vectors for multiple sets. Neighbor
#'   finding and clustering use each set even when `reductions` omits UMAP.
#'   With clustering enabled, include `dims` in a custom list and use at
#'   least two indices per set. With clustering disabled, omitting `dims`
#'   uses all selected components for one UMAP embedding.
#'
#'   The default list uses cosine distance and Python's `"umap-learn"`. With
#'   at least three selected PCs, it starts with all selected components and
#'   drops the last one at each step down to the first three components.
#'
#'   With `use_nn_for_umap = FALSE`, each dimension set produces one
#'   [Seurat::RunUMAP()] call using the same settings. Specify
#'   `umap.method = "uwot"` for the R implementation or
#'   `umap.method = "umap-learn"` for Python, which this function requests
#'   in a managed reticulate environment. Use Seurat argument names such as
#'   `n.neighbors` and `min.dist`. Seurat's Python backend ignores extra
#'   Python arguments such as `init` and `n_jobs`.
#'   The wrapper sets `object`, `seed.use`, `reduction`, `reduction.name`,
#'   and `verbose`. The generated name includes the smallest and largest
#'   dimension indices followed by the input reduction name. For example,
#'   Seurat stores `umap1-20_pca20_rna800` as `umap1.20_pca20_rna800`.
#'   Use distinct endpoint pairs for distinct names.
#' @param RunTSNE_args Named list of additional arguments for
#'   `scexpr::run_fft_tsne()`. If that call fails, the function falls back to
#'   `Seurat::RunTSNE()`.
#' @param FindNeighbors_args Named list of additional arguments passed to
#'   `FindNeighbors2()`. The input object, reduction, and verbosity are
#'   controlled internally.
#' @param FindClusters_args Named list of additional arguments for
#'   `Seurat::FindClusters()`. Its `resolution` element may contain multiple
#'   resolutions. The default list contains 0.1, 0.2, 0.3, and 0.4. A custom
#'   list without `resolution` uses 0.1. Set `resolution = NULL` to skip
#'   neighbor finding and clustering.
#' @param RunHarmony_args Named list of additional arguments for Harmony.
#'   `group.by.vars` must identify metadata columns when Harmony is requested.
#'   The input reduction, output reduction name, and dimensions are set from the
#'   PCA configuration.
#' @param FindIntegrationAnchors_args Named list of additional arguments for
#'   `Seurat::FindIntegrationAnchors()`. Defaults are derived for anchor
#'   features, filtering, scoring, reduction, and dimensions when omitted.
#' @param IntegrateData_args Named list of additional arguments for
#'   `Seurat::IntegrateData()`. By default, all features in the applicable SCT
#'   or RNA layer are integrated.
#' @param join_layers Logical; attempt `SeuratObject::JoinLayers()` for every
#'   assay before returning the object. Errors are ignored.
#' @param interactive_varfeat_selection Logical; display variable-feature plots
#'   and prompt for the number of features. No `var_feature_set` may be supplied,
#'   and R must be running interactively. In multi-sample merge workflows, this
#'   option applies only when `hvf_determination_before_merge = FALSE`.
#' @param interactive_varfeat_selection_inds Numeric vector of candidate
#'   variable-feature counts displayed during interactive selection.
#' @param interactive_pc_selection Logical; display an elbow plot and prompt for
#'   the number of PCs. Used only in an interactive R session.
#' @param use_nn_for_umap Logical. `TRUE` selects the direct [uwot::umap()]
#'   path for a single dimension set. This path accepts uwot argument names
#'   such as `min_dist` and requires ranked neighbors from clustering. The
#'   current clustering helper discards those neighbors, so leave this at
#'   `FALSE` to obtain a UMAP embedding.
#' @param mc_cores_read Number of workers for reconstructing and initially
#'   normalizing the sample objects.
#' @param mc_cores_cluster Maximum number of workers for neighbor finding and
#'   clustering. Workers are distributed across dimension sets or, for a
#'   single set, across clustering resolutions.
#' @param ... Reserved for future use and currently ignored.
#' @param meta_data_join data frame with meta data to join to read-in
#'   SO_unprocessed. suggested join column: orig.ident.
#' @param cells_invert
#' @param rm_scaledata
#'
#' @return A processed Seurat object. Depending on the selected workflow, it
#'   contains normalized assays, variable features, PCA and optional batch-
#'   corrected reductions, cluster metadata, and requested
#'   UMAP/t-SNE embeddings. Additional metadata may include `id`, `barcode`,
#'   `prefix`, and SingleR labels. The `misc` slot records clustering columns,
#'   RNA count column sums, the generated object filename, and related plotting
#'   metadata. If `save_path` is supplied, the same object is also saved there
#'   as a compressed RDS file.
#' @export
#' @importFrom zeallot %<-%
#'
#' @examples
#' \dontrun{
#' # Process one sample and run UMAP on the first 20 PCs using R's uwot.
#' prepared <- SO_prep02(
#'   SO_unprocessed = list(sample_1 = sample_1),
#'   normalization = "LogNormalize",
#'   batch_corr = "none",
#'   npcs = 20,
#'   reductions = "umap",
#'   RunUMAP_args = list(
#'     dims = seq_len(20),
#'     umap.method = "uwot",
#'     min.dist = 0.15
#'   )
#' )
#'
#' # Compare UMAP embeddings and clusterings using 20 and 10 PCs.
#' prepared <- SO_prep02(
#'   SO_unprocessed = list(sample_1 = sample_1),
#'   npcs = 20,
#'   RunUMAP_args = list(
#'     dims = list(seq_len(20), seq_len(10)),
#'     umap.method = "umap-learn",
#'     n.neighbors = 30L
#'   )
#' )
#'
#' # Merge samples, correct sample effects with Harmony, and save the result.
#' prepared <- SO_prep02(
#'   SO_unprocessed = sample_objects,
#'   normalization = "SCT",
#'   batch_corr = "harmony",
#'   RunHarmony_args = list(group.by.vars = "orig.ident"),
#'   reductions = c("umap", "tsne"),
#'   save_path = "processed"
#' )
#'
#' # Exclude receptor genes from the variable-feature set.
#' receptor_genes <- grep(
#'   "^TR[ABGD]V",
#'   rownames(sample_objects[[1]]),
#'   value = TRUE
#' )
#' prepared <- SO_prep02(
#'   SO_unprocessed = sample_objects,
#'   var_feature_filter = receptor_genes
#' )
#' }
SO_prep02 <- function(SO_unprocessed,
                      samples = NULL,
                      cells = NULL,
                      cells_invert = F,
                      features = NULL,
                      features_invert = F,
                      min_cells = 50,
                      downsample = 1,
                      downsample_method = c("uniform", "leverage"),
                      export_prefix = "",
                      reductions = c("umap"),
                      nhvf = 2500,
                      npcs = 30,
                      normalization = c("RNA", "SCT", "LogNormalize"),
                      scaling = c("scale", "clr_shifted"),
                      hvf_determination_before_merge = F,
                      batch_corr = c("harmony", "integration", "none"),
                      vars.to.regress = NULL,
                      seed = 42,
                      save_path = NULL,
                      save_ext = c("rds"),
                      celltype_refs = NULL, # list of celldex::objects of seurat or matrix
                      celltype_label = c("label.main", "label.fine"),
                      celltype_ref_clusters = NULL,
                      sacrifice_count_slot = F,
                      var_feature_filter = NULL,
                      var_feature_set = NULL,
                      verbose = T,
                      FindVariableFeatures_args = list(),
                      SCtransform_args = list(
                        vst.flavor = "v2",
                        method = "glmGamPoi",
                        conserve.memory = T,
                        residual_type = "pearson"),
                      RunPCA_args = list(weight.by.var = T),
                      RunUMAP_args = list(metric = "cosine",
                                          umap.method = "umap-learn",
                                          compatibility_layout = FALSE,
                                          optimizer='adam',
                                          n_jobs = 1L,
                                          dims = purrr::map(seq(RunPCA_args[["npcs"]], max(RunPCA_args[["npcs"]]-8, 3),-2),
                                                            ~seq_len(.x))),
                      RunTSNE_args = list(theta = 0.01),
                      FindNeighbors_args = list(k.param = 20,
                                                annoy.metric = "euclidean"),
                      FindClusters_args = list(resolution = seq(0.1,0.4,0.1)),
                      RunHarmony_args = list(group.by.vars = "orig.ident"),
                      FindIntegrationAnchors_args = list(reduction = "rpca"),
                      IntegrateData_args = list(),
                      join_layers = T,
                      interactive_varfeat_selection = F,
                      interactive_varfeat_selection_inds = seq(max(nhvf/10,50),
                                                               min(3*nhvf, nrow(SO_unprocessed[[1]])),
                                                               length.out = 11),
                      interactive_pc_selection = F,
                      use_nn_for_umap = F,
                      mc_cores_read = 8,
                      mc_cores_cluster = 10,
                      meta_data_join = NULL,
                      rm_scaledata = T,
                      ...) {

  # The default dims depend on the final PCA configuration.
  if (!missing(RunUMAP_args)) {
    dims <- RunUMAP_args[["dims"]]
    if (is.atomic(dims) && is.vector(dims)) {
      RunUMAP_args[["dims"]] <- list(dims)
    }
  }

  scexpr:::.ensure_packages(c(
    "brathering",
    "uwot"
  ))

  if (interactive_varfeat_selection) {
    scexpr:::.ensure_packages("patchwork")
  }

  pkg_checks()
  mydots <- list(...)
  options(future.globals.maxSize = 20 * 1024^3)

  if (!interactive()) {
    interactive_varfeat_selection <- F
    interactive_pc_selection <- F
  }

  scaling <- rlang::arg_match(scaling)
  if (!is.null(reductions)) {
    reductions <- match.arg(tolower(reductions), c("umap", "tsne"), several.ok = T)
  }
  normalization <- rlang::arg_match(normalization)
  normalization <- ifelse(normalization == "RNA", "LogNormalize", normalization)
  batch_corr <- rlang::arg_match(batch_corr)
  downsample_method <- rlang::arg_match(downsample_method)
  save_ext <- rlang::arg_match(save_ext)
  var_feature_set <- unique(var_feature_set)

  if (!is.null(meta_data_join)) {
    if (!is.list(meta_data_join)) {
      stop("meta_data_join has to be a data frame a list of such.")
    }
    if (is.data.frame(meta_data_join)) {
      meta_data_join <- list(meta_data_join)
    }
  }

  if (is.null(save_path)) {
    message("No save_path provided.")
  } else if (!is.character(save_path) || length(save_path) != 1) {
    stop("save_path has to be a character; a path to a folder where to save Seurat objects to.")
  }

  if (!is.null(var_feature_filter) && !is.character(var_feature_filter)) {
    stop("var_feature_filter has to be a character vector.")
  }

  if (interactive_pc_selection) {
    npcs <- max(50, npcs)
  }

  celltype_label <- check_celltype_refs(celltype_refs = celltype_refs,
                                        celltype_label = celltype_label)

  RunPCA_args <- check_RunPCA_args(
    RunPCA_args = RunPCA_args,
    normalization = normalization,
    npcs = npcs,
    nhvf = nhvf,
    seed = seed,
    verbose = verbose,
    var_feature_set = var_feature_set)

  c(RunHarmony_args, batch_corr) %<-% check_RunHarmony_args(RunHarmony_args = RunHarmony_args,
                                                            RunPCA_args = RunPCA_args,
                                                            batch_corr = batch_corr)

  check_celltype_ref_clusters(celltype_ref_clusters,
                              batch_corr,
                              normalization,
                              FindClusters_args)

  c(SO_unprocessed, samples) %<-% check_SO_unprocessed_and_samples(SO_unprocessed = SO_unprocessed,
                                                                   samples = samples,
                                                                   features = features,
                                                                   features_invert = features_invert,
                                                                   batch_corr = batch_corr,
                                                                   RunHarmony_args = RunHarmony_args,
                                                                   verbose = verbose,
                                                                   cells = cells,
                                                                   cells_invert = cells_invert,
                                                                   downsample = downsample,
                                                                   min_cells = min_cells,
                                                                   downsample_method = downsample_method,
                                                                   meta_data_join = meta_data_join,
                                                                   mc.cores = mc_cores_read)

  if (length(SO_unprocessed) == 1) {batch_corr <- "none"}

  SCtransform_args <- check_SCtransform_args(SCtransform_args = SCtransform_args,
                                             nhvf = nhvf,
                                             vars.to.regress = vars.to.regress,
                                             verbose = verbose,
                                             seed = seed,
                                             var_feature_set = var_feature_set)

  FindVariableFeatures_args <- check_FindVariableFeatures_args(FindVariableFeatures_args = FindVariableFeatures_args,
                                                               nhvf = nhvf,
                                                               verbose = verbose)

  # cases:
  if (length(SO_unprocessed) == 1) {
    # %<-%
    c(SO,
      RunPCA_args) %<-% make_so_single(SO_unprocessed = SO_unprocessed,
                                       normalization = normalization,
                                       SCtransform_args = SCtransform_args,
                                       var_feature_filter = var_feature_filter,
                                       vars.to.regress = vars.to.regress,
                                       FindVariableFeatures_args = FindVariableFeatures_args,
                                       RunPCA_args = RunPCA_args,
                                       interactive_varfeat_selection = interactive_varfeat_selection,
                                       interactive_varfeat_selection_inds = interactive_varfeat_selection_inds,
                                       interactive_pc_selection = interactive_pc_selection,
                                       var_feature_set = var_feature_set,
                                       scaling = scaling)
  } else if (length(SO_unprocessed) > 1) {
    if (batch_corr %in% c("none", "harmony")) {
      c(SO,
        RunPCA_args,
        RunHarmony_args) %<-% make_so_multi_harmony(SO_unprocessed = SO_unprocessed,
                                                    normalization = normalization,
                                                    SCtransform_args = SCtransform_args,
                                                    var_feature_filter = var_feature_filter,
                                                    vars.to.regress = vars.to.regress,
                                                    FindVariableFeatures_args = FindVariableFeatures_args,
                                                    RunPCA_args = RunPCA_args,
                                                    RunHarmony_args = RunHarmony_args,
                                                    batch_corr = batch_corr,
                                                    hvf_determination_before_merge = hvf_determination_before_merge,
                                                    interactive_varfeat_selection = interactive_varfeat_selection,
                                                    interactive_varfeat_selection_inds = interactive_varfeat_selection_inds,
                                                    interactive_pc_selection = interactive_pc_selection,
                                                    var_feature_set = var_feature_set,
                                                    scaling = scaling)
    } else if (batch_corr == "integration") {
      c(SO,
        RunPCA_args) %<-% make_so_multi_integrate(SO_unprocessed = SO_unprocessed,
                                                  normalization = normalization,
                                                  SCtransform_args = SCtransform_args,
                                                  var_feature_filter = var_feature_filter,
                                                  vars.to.regress = vars.to.regress,
                                                  FindVariableFeatures_args = FindVariableFeatures_args,
                                                  IntegrateData_args = IntegrateData_args,
                                                  hvf_determination_before_merge = hvf_determination_before_merge,
                                                  FindIntegrationAnchors_args = FindIntegrationAnchors_args,
                                                  RunPCA_args = RunPCA_args,
                                                  interactive_varfeat_selection = interactive_varfeat_selection,
                                                  interactive_varfeat_selection_inds = interactive_varfeat_selection_inds,
                                                  interactive_pc_selection = interactive_pc_selection,
                                                  var_feature_set = var_feature_set,
                                                  scaling = scaling)
    }
  }

  rm(SO_unprocessed)

  ### do.call on large SeuratObject became super slow, not practicable!
  # https://stackoverflow.com/questions/28198103/alternative-to-do-call-for-large-datasets

  # alternatives:
  # https://rlang.r-lib.org/reference/exec.html
  # gmisc::fastDoCall


  red <- switch(
    batch_corr,
    harmony = RunHarmony_args[["reduction.save"]],
    integration = RunPCA_args[["reduction.name"]],
    none = RunPCA_args[["reduction.name"]]
  )
  names_wo_clust <- names(SO@meta.data)


  SO <- find_neighbor_and_cluster(obj = SO,
                                  red = red,
                                  npcs = RunUMAP_args$dims,
                                  FindNeighbors_args = FindNeighbors_args,
                                  FindClusters_args = FindClusters_args,
                                  verbose = verbose,
                                  mc.cores = mc_cores_cluster)

  ## pick clustering with decent cluster number
  ## derive cluster markers
  ## re-define hvf and re-run pca / harmony
  ## no, do it outside


  if (any(grepl("umap", reductions, ignore.case = T))) {

    RunUMAP_args <- RunUMAP_args[which(!names(RunUMAP_args) %in% c("object", "seed.use", "reduction", "verbose"))]


    ## calculate multiple umaps with umap-learn. for every additional pc, one more
    if ("umap.method" %in% names(RunUMAP_args) && RunUMAP_args[["umap.method"]] == "umap-learn") {
      Sys.setenv(RETICULATE_PYTHON = "managed")
      reticulate::py_require("umap-learn", python_version = "==3.13.18")
      reticulate::py_config()
      message("umap-learn version: ", reticulate::import("umap")$`__version__`)
    }

    if (!"dims" %in% names(RunUMAP_args)) {
      RunUMAP_args <- c(list(dims = list(1:RunPCA_args[["npcs"]])), RunUMAP_args)
    } else if (length(RunUMAP_args[["dims"]]) > 1 && use_nn_for_umap) {
      stop("use multiple dims vectors in RunUMAP_args with use_nn_for_umap=FALSE.")
    } else {
      message("calculating ", length(RunUMAP_args[["dims"]]), " umaps.")
    }

    dims <- RunUMAP_args[["dims"]]
    RunUMAP_args[["dims"]] <- NULL

    tryCatch(expr = {
      if (!use_nn_for_umap) {

        for (i in dims) {
          name <- paste0("umap", min(i), ".", max(i),"_", red)
          SO <- Gmisc::fastDoCall(Seurat::RunUMAP, args = c(list(object = SO,
                                                                 reduction = red,
                                                                 reduction.name = name,
                                                                 seed.use = seed,
                                                                 dims = i,
                                                                 verbose = verbose),
                                                            RunUMAP_args))

        }



      } else {
        RunUMAP_args <- RunUMAP_args[which(names(RunUMAP_args) %in% names(formals(uwot::umap)))]
        RunUMAP_args <- c(list(X = NULL,
                               nn_method = list(idx = SO@misc$nn.ranked@nn.idx, dist = SO@misc$nn.ranked@nn.dist),
                               seed = seed,
                               verbose = verbose),
                          RunUMAP_args)
        if (!"metric" %in% names(RunUMAP_args)) {
          RunUMAP_args <- c(list(metric = "cosine"), RunUMAP_args)
        }
        if (!"n_neighbors" %in% names(RunUMAP_args)) {
          RunUMAP_args <- c(list(n_neighbors = 30), RunUMAP_args)
        }
        if (!"min_dist" %in% names(RunUMAP_args)) {
          RunUMAP_args <- c(list(min_dist = 0.3), RunUMAP_args)
        }

        RunUMAP_args <- RunUMAP_args[which(!duplicated(names(RunUMAP_args)))]
        um <- Gmisc::fastDoCall(uwot::umap, RunUMAP_args)
        rownames(um) <- cells2(SO)
        colnames(um) <- paste0("umap", gsub("[^A-Za-z1-9]", "", red), "_", c(1,2))
        SO@reductions[[paste0("umap_", red)]] <- SeuratObject::CreateDimReducObject(embeddings = um,
                                                                                    assay = switch(
                                                                                      normalization,
                                                                                      SCT = "SCT",
                                                                                      LogNormalize = "RNA",
                                                                                      RNA = "RNA"
                                                                                    ))
      }

    }, error = function(err) {
      message("UMAP failed: ", conditionMessage(err))
    })
  }

  if (any(grepl("tsne", reductions, ignore.case = T))) {
    RunTSNE_args <- RunTSNE_args[which(!names(RunTSNE_args) %in% c("object", "seed.use", "reduction", "verbose"))]

    tryCatch(expr = {
      SO <- Gmisc::fastDoCall(scexpr::run_fft_tsne, args = c(list(SO = SO,
                                                                  reduction = red,
                                                                  perplexity = min(30, length(cells2(SO))/4),
                                                                  reduction.name = paste0("tsne_", red),
                                                                  rand_seed = seed),
                                                             RunTSNE_args))
    }, error = function(err) {
      message("fallback to barnes-hut tsne; default seurat method.")
      if (!"dims" %in% names(RunTSNE_args)) {
        RunTSNE_args <- c(list(dims = 1:RunPCA_args[["npcs"]]), RunTSNE_args)
      }
      if (!"num_threads" %in% names(RunTSNE_args)) {
        RunTSNE_args <- c(list(num_threads = 0), RunTSNE_args)
      }
      #RunTSNE_args[["tsne.method"]] <- "FIt-SNE"
      SO <- Gmisc::fastDoCall(Seurat::RunTSNE, args = c(list(object = SO,
                                                             reduction = red,
                                                             perplexity = min(30, length(cells2(SO))/4),
                                                             reduction.name = paste0("tsne_", red),
                                                             seed.use = seed,
                                                             verbose = verbose),
                                                        RunTSNE_args))
    })

    #SO <- Seurat::RunTSNE(object = SO, dims = 1:npcs, seed.use = seed, reduction = red, verbose = verbose, num_threads = 0, ...)
  }

  # add clusterings and their colors to Misc
  names_w_clust <- names(SO@meta.data)
  SeuratObject::Misc(SO, "clusterings") <- setdiff(names_w_clust, names_wo_clust)

  for (i in c(SeuratObject::Misc(SO, "clusterings"), "orig.ident")) {
    SO <- add_group_color_to_misc(obj = SO, meta_col = i)
  }


  # add meta cols
  SO@meta.data$id <- Seurat::Cells(SO)
  try(expr = {
    # when metacols exist from SO_prep01 rownames_to_col (tibble) throws error
    newmeta <- SO@meta.data[,"id",drop = F]
    rownames(newmeta) <- newmeta$id
    newmeta$barcode <- stringr::str_extract(newmeta$id, "[ATCG]{1,}-1$")
    newmeta$barcode <- dplyr::coalesce(newmeta$barcode, stringr::str_extract(newmeta$id, "[ATCG]{1,}$"))
    newmeta$prefix <- stringr::str_replace(newmeta$id, newmeta$barcode, "")
    newmeta$prefix <- gsub("_{1,}$", "", newmeta$prefix)
    newmeta$prefix <- gsub("\\.{1,}$", "", newmeta$prefix)
    newmeta$prefix <- gsub("-{1,}$", "", newmeta$prefix)
    newmeta <- newmeta[,-which(names(newmeta) == "id")]
    SO <- SeuratObject::AddMetaData(SO, newmeta)
  }, silent = T)




  SO <- run_celltyping(SO,
                       celltype_refs,
                       celltype_ref_clusters,
                       celltype_label)

  if (join_layers) {
    for (i in names(SO@assays)) {
      try({
        SO <- SeuratObject::JoinLayers(SO, assay = i)
      }, silent = T)
    }
  }

  # option to remove counts as they can be recalculated with rev_lognorm
  SO <- sacrifice_count_slot(SO, rm_count = sacrifice_count_slot)

  if (rm_scaledata) {

    try(expr = {
      # quick to calculate
      # save disk space
      SO@assays[["RNA"]]@layers[["scale.data"]] <- NULL
      # SO@assays[["RNA"]]@layers[["scale.data"]] <- matrix(NA)
    }, silent = T)

  }




  save.time <- format(as.POSIXct(Sys.time(), format = "%d-%b-%Y-%H:%M:%S"), "%y%m%d_%H%M%S")
  save.name <- paste(
    "SO",
    export_prefix,
    ifelse(normalization == "LogNormalize", "RNA", normalization),
    batch_corr,
    downsample,
    length(Seurat::VariableFeatures(SO)),
    RunPCA_args[["npcs"]],
    paste0(save.time, ".", save_ext),
    sep = "_"
  )
  save.name <- gsub("__", "_", save.name)
  Seurat::Misc(SO, "object_name") <- save.name

  if (!is.null(save_path)) {
    if (verbose) {
      message("saving to disk.")
    }
    dir.create(save_path, showWarnings = F, recursive = T)
    if (save_ext == "rds") {
      if (!requireNamespace("readr", quietly = TRUE)) {
        brathering::saverds2(SO, file.path(save_path, save.name))
      } else {
        saveRDS(SO, file.path(save_path, save.name))
      }

    }
    message("SO saved to: ")
    message(file.path(save_path, save.name))
  }

  return(SO)
}

make_so_single <- function(SO_unprocessed,
                           normalization,
                           SCtransform_args,
                           var_feature_filter,
                           vars.to.regress,
                           FindVariableFeatures_args,
                           RunPCA_args,
                           interactive_varfeat_selection,
                           interactive_varfeat_selection_inds,
                           interactive_pc_selection,
                           var_feature_set,
                           scaling) {

  SO <- SO_unprocessed[[1]]
  rm(SO_unprocessed)
  if (normalization == "SCT") {

    if ("vst.flavor" %in% SCtransform_args && SCtransform_args[["vst.flavor"]] == "v2") {
      scexpr:::.ensure_package("glmGamPoi")
    }

    if (!is.null(var_feature_set)) {
      Seurat::VariableFeatures(SO) <- var_feature_set
    }

    if (interactive_varfeat_selection && is.null(var_feature_set)) {
      SO <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = SO),
                                                                     FindVariableFeatures_args))
      vfplot <- varfeat_plot(SO, n_varfeat = interactive_varfeat_selection_inds)
      print(vfplot)
      SCtransform_args[["variable.features.n"]] <- get_numeric_input("select number of variable features.")
      SO <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = SO,
                                                                 assay = "RNA"),
                                                            SCtransform_args))
    } else {
      SO <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = SO,
                                                                 assay = "RNA"),
                                                            SCtransform_args))
      try(expr = {
        varfeat_plot(obj = SO, n_varfeat = SCtransform_args[["variable.features.n"]])
      }, silent = T)

    }

    # remove var features which are to filter
    if (!is.null(var_feature_filter)) {
      SO <- var_feature_filter_removal(SO = SO,
                                       var_feature_filter = var_feature_filter,
                                       normalization = normalization,
                                       vars.to.regress = vars.to.regress,
                                       SCtransform_args = SCtransform_args,
                                       FindVariableFeatures_args = FindVariableFeatures_args)
    }

    SO <- Seurat::NormalizeData(SO, verbose = SCtransform_args[["verbose"]], assay = "RNA")

  } else if (normalization %in% c("LogNormalize", "RNA")) {

    SO <- Seurat::NormalizeData(SO, verbose = FindVariableFeatures_args[["verbose"]], assay = "RNA")

    SO <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = SO,
                                                                        assay = "RNA"),
                                                                   FindVariableFeatures_args))
    if (!is.null(var_feature_set)) {
      Seurat::VariableFeatures(SO) <- var_feature_set
    }

    if (interactive_varfeat_selection && is.null(var_feature_set)) {
      vfplot <- varfeat_plot(SO, n_varfeat = interactive_varfeat_selection_inds)
      print(vfplot)
      FindVariableFeatures_args[["nfeatures"]] <- get_numeric_input("select number of variable features.")
      SO <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = SO,
                                                                          assay = "RNA"),
                                                                     FindVariableFeatures_args))
    } else {
      try(expr = {
        varfeat_plot(obj = SO, n_varfeat = FindVariableFeatures_args[["nfeatures"]])
      }, silent = T)

    }

    if (!is.null(var_feature_filter)) {
      SO <- var_feature_filter_removal(SO = SO,
                                       var_feature_filter = var_feature_filter,
                                       normalization = normalization,
                                       vars.to.regress = vars.to.regress,
                                       SCtransform_args = SCtransform_args,
                                       FindVariableFeatures_args = FindVariableFeatures_args)
    }

    if (scaling == "scale") {
      SO <- Seurat::ScaleData(
        SO,
        assay = "RNA",
        vars.to.regress = vars.to.regress,
        verbose = FindVariableFeatures_args[["verbose"]]
      )
    } else {
      SO <- proportional_fit_pachterlab(SO, vars.to.regress = vars.to.regress)
    }


  }

  SO <- Gmisc::fastDoCall(Seurat::RunPCA, args = c(list(object = SO), RunPCA_args))

  if (interactive_pc_selection) {
    print(scexpr::elbowplot2(SO, npcs = RunPCA_args[["npcs"]])[["plot"]])
    RunPCA_args[["npcs"]] <- get_numeric_input("select number of pc.")

    RunPCA_args <- check_RunPCA_args(#obj = SO,
      RunPCA_args = RunPCA_args,
      normalization = normalization,
      npcs = RunPCA_args[["npcs"]],
      seed = RunPCA_args[["seed"]],
      nhvf = FindVariableFeatures_args[["nfeatures"]],
      verbose = RunPCA_args[["verbose"]],
      var_feature_set = var_feature_set)

    SO <- Gmisc::fastDoCall(Seurat::RunPCA, args = c(list(object = SO), RunPCA_args))
  }
  # SO <- Seurat::ProjectDim(SO, reduction = "pca", do.center = T, overwrite = F, verbose = verbose)

  return(list(SO = SO, RunPCA_args = RunPCA_args))
}



make_so_multi_integrate <- function(SO_unprocessed,
                                    normalization,
                                    SCtransform_args,
                                    var_feature_filter,
                                    vars.to.regress,
                                    FindVariableFeatures_args,
                                    IntegrateData_args,
                                    hvf_determination_before_merge,
                                    FindIntegrationAnchors_args,
                                    RunPCA_args,
                                    interactive_varfeat_selection,
                                    interactive_varfeat_selection_inds,
                                    interactive_pc_selection,
                                    var_feature_set,
                                    scaling) {

  k.filter <- as.integer(min(200, min(sapply(SO_unprocessed, ncol))/2))
  k.score <- as.integer(min(30, min(sapply(SO_unprocessed, ncol))/6))

  if (normalization == "SCT") {
    if ("vst.flavor" %in% SCtransform_args && SCtransform_args[["vst.flavor"]] == "v2") {
      scexpr:::.ensure_package("glmGamPoi")
    }
    SO_unprocessed <- lapply(SO_unprocessed, function(x) {
      x <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = x,
                                                                assay = "RNA"),
                                                           SCtransform_args))
      if (!is.null(var_feature_set)) {
        Seurat::VariableFeatures(x) <- var_feature_set
      }
      return(x)
    })

    if (interactive_varfeat_selection && is.null(var_feature_set)) {
      for (i in names(SO_unprocessed)) {
        vfplot <- varfeat_plot(SO_unprocessed[[i]], n_varfeat = interactive_varfeat_selection_inds) +
          patchwork::plot_annotation(title = i)
        print(vfplot)
      }
      SCtransform_args[["variable.features.n"]] <- get_numeric_input("select number of variable features.")
      SO_unprocessed <- lapply(SO_unprocessed, function(x) {
        Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = x,
                                                             assay = "RNA"),
                                                        SCtransform_args))
      })
    } else {
      for (i in names(SO_unprocessed)) {
        varfeat_plot(SO_unprocessed[[i]], n_varfeat = interactive_varfeat_selection_inds) +
          patchwork::plot_annotation(title = i)
      }
    }

    # remove var features which are to filter
    if (!is.null(var_feature_filter)) {
      SO_unprocessed <- lapply(SO_unprocessed,
                               FUN = var_feature_filter_removal,
                               var_feature_filter = var_feature_filter,
                               normalization = normalization,
                               vars.to.regress = vars.to.regress,
                               SCtransform_args = SCtransform_args,
                               FindVariableFeatures_args = FindVariableFeatures_args)
    }

    anchor.features <- Seurat::SelectIntegrationFeatures(SO_unprocessed,
                                                         verbose = SCtransform_args[["verbose"]],
                                                         nfeatures = SCtransform_args[["variable.features.n"]])
    SO_unprocessed <- Seurat::PrepSCTIntegration(object.list = SO_unprocessed,
                                                 anchor.features = anchor.features,
                                                 verbose = SCtransform_args[["verbose"]])
  } else {

    SO_unprocessed <- lapply(SO_unprocessed,
                             FUN = Seurat::NormalizeData,
                             assay = "RNA",
                             verbose = FindVariableFeatures_args[["verbose"]])
    SO_unprocessed <- lapply(SO_unprocessed, function(x) {

      x <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = x,
                                                                         assay = "RNA"),
                                                                    FindVariableFeatures_args))
      if (!is.null(var_feature_set)) {
        Seurat::VariableFeatures(x) <- var_feature_set
      }
      return(x)
    })

    if (interactive_varfeat_selection && is.null(var_feature_set)) {
      for (i in names(SO_unprocessed)) {
        vfplot <- varfeat_plot(SO_unprocessed[[i]], n_varfeat = interactive_varfeat_selection_inds) +
          patchwork::plot_annotation(title = i)
        print(vfplot)
      }
      FindVariableFeatures_args[["nfeatures"]] <- get_numeric_input("select number of variable features.")
      SO_unprocessed <- lapply(SO_unprocessed, function(x) {
        Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = x,
                                                                      assay = "RNA"),
                                                                 FindVariableFeatures_args))
      })
    } else {
      for (i in names(SO_unprocessed)) {
        varfeat_plot(SO_unprocessed[[i]], n_varfeat = interactive_varfeat_selection_inds) +
          patchwork::plot_annotation(title = i)
      }
    }

    anchor.features <- Seurat::SelectIntegrationFeatures(SO_unprocessed,
                                                         nfeatures = FindVariableFeatures_args[["nfeatures"]],
                                                         verbose = FindVariableFeatures_args[["verbose"]])
  }

  FindIntegrationAnchors_args <- check_FindIntegrationAnchors_args(FindIntegrationAnchors_args,
                                                                   anchor.features,
                                                                   k.filter,
                                                                   k.score,
                                                                   npcs)



  # if (FindIntegrationAnchors_args[["reduction"]] == "rpca") {
  #   if (normalization == "SCT") {
  #     SO_unprocessed <- lapply(SO_unprocessed, function(x) {
  #       x <- Gmisc::fastDoCall(Seurat::RunPCA, args = c(list(object = x,
  #                                                            npcs = npcs,
  #                                                            seed.use = seed,
  #                                                            assay = "SCT",
  #                                                            features = anchor.features,
  #                                                            verbose = verbose),
  #                                                       RunPCA_args))
  #       return(x)
  #     })
  #   }
  # } else {
  #   SO_unprocessed <- lapply(SO_unprocessed, function(x) {
  #     x <- Seurat::ScaleData(x, features = anchor.features, verbose = verbose)
  #     x <- Gmisc::fastDoCall(Seurat::RunPCA, args = c(list(object = x,
  #                                                          npcs = npcs,
  #                                                          seed.use = seed,
  #                                                          verbose = verbose),
  #                                                     RunPCA_args))
  #     return(x)
  #   })
  # }

  SO_unprocessed <- lapply(SO_unprocessed, function(x) {

    if (scaling == "scale") {
      x <- Seurat::ScaleData(
        x,
        features = anchor.features,
        assay = "RNA",
        verbose = FindVariableFeatures_args[["verbose"]]
      )
    } else {
      x <- proportional_fit_pachterlab(x, features = anchor.features, vars.to.regress = vars.to.regress)
    }


    x <- Gmisc::fastDoCall(Seurat::RunPCA, args = c(list(object = x,
                                                         features = anchor.features,
                                                         assay = ifelse(normalization == "SCT", "SCT", "RNA")),
                                                    RunPCA_args))
    return(x)
  })

  anchorset <- Gmisc::fastDoCall(Seurat::FindIntegrationAnchors, args = c(list(object.list = SO_unprocessed,
                                                                               normalization.method = normalization,
                                                                               verbose = FindVariableFeatures_args[["verbose"]]),
                                                                          FindIntegrationAnchors_args))

  IntegrateData_args <- IntegrateData_args[which(!names(IntegrateData_args) %in% c("anchorset", "new.assay.name", "normalization.method", "verbose"))]
  if (!"features.to.integrate" %in% names(IntegrateData_args)) {
    IntegrateData_args <- c(list(features.to.integrate = rownames(get_layer(obj = SO_unprocessed[[1]],
                                                                            assay = switch(normalization, SCT = "SCT", LogNormalize = "RNA", RNA = "RNA")))),
                            IntegrateData_args)
  }
  if (!"k.weight" %in% names(IntegrateData_args)) {
    IntegrateData_args <- c(list(k.weight = k.filter), IntegrateData_args)
  }

  SO <- Gmisc::fastDoCall(Seurat::IntegrateData, args = c(list(anchorset = anchorset,
                                                               normalization.method = normalization,
                                                               verbose = FindVariableFeatures_args[["verbose"]]),
                                                          IntegrateData_args))
  Seurat::DefaultAssay(SO) <- "integrated"
  Seurat::VariableFeatures(SO) <- anchor.features

  if (normalization == "SCT" && hvf_determination_before_merge) { # || batch_corr == "integration"
    ## see https://satijalab.org/seurat/articles/sctransform_v2_vignette.html
    SO <- Seurat::PrepSCTFindMarkers(SO,
                                     assay = "SCT",
                                     verbose = SCtransform_args[["verbose"]])
    message("If running on a subset of the original object after running PrepSCTFindMarkers(), FindMarkers() should be invoked with recorrect_umi = FALSE.")
  }

  if (scaling == "scale") {
    SO <- Seurat::ScaleData(SO, assay = "integrated", vars.to.regress = vars.to.regress, verbose = SCtransform_args[["verbose"]]) # see https://satijalab.org/seurat/articles/integration_introduction.html
  } else {
    SO <- proportional_fit_pachterlab(SO, assay = "integrated", vars.to.regress = vars.to.regress)
  }

  SO <- Gmisc::fastDoCall(Seurat::RunPCA, args = c(list(object = SO), RunPCA_args))

  if (interactive_pc_selection) {
    print(scexpr::elbowplot2(SO, npcs = RunPCA_args[["npcs"]])[["plot"]])
    RunPCA_args[["npcs"]] <- get_numeric_input("select number of pc.")

    RunPCA_args <- check_RunPCA_args(#obj = SO,
      RunPCA_args = RunPCA_args,
      normalization = normalization,
      npcs = RunPCA_args[["npcs"]],
      seed = RunPCA_args[["seed"]],
      nhvf = FindVariableFeatures_args[["nfeatures"]],
      verbose = RunPCA_args[["verbose"]],
      var_feature_set = var_feature_set)

    SO <- Gmisc::fastDoCall(Seurat::RunPCA, args = c(list(object = SO), RunPCA_args))
  }
  # SO <- Seurat::ProjectDim(SO, reduction = "pca", do.center = T, overwrite = F, verbose = verbose)

  return(list(SO = SO, RunPCA_args = RunPCA_args))
}

make_so_multi_harmony <- function(SO_unprocessed,
                                  normalization,
                                  SCtransform_args,
                                  var_feature_filter,
                                  vars.to.regress,
                                  FindVariableFeatures_args,
                                  RunPCA_args,
                                  RunHarmony_args,
                                  batch_corr,
                                  hvf_determination_before_merge,
                                  interactive_varfeat_selection,
                                  interactive_varfeat_selection_inds,
                                  interactive_pc_selection,
                                  var_feature_set,
                                  scaling) {

  scexpr:::.ensure_packages("harmony")
  ### run SCT separately on unmerged SOs?
  # https://hbctraining.github.io/scRNA-seq_online/lessons/06a_integration_harmony.html
  # https://github.com/immunogenomics/harmony/issues/41
  # https://github.com/satijalab/sctransform/issues/55#issuecomment-633843730
  ## also see: https://satijalab.org/seurat/articles/sctransform_v2_vignette.html

  if (normalization == "SCT") {
    if (hvf_determination_before_merge) {

      SO_unprocessed <- lapply(SO_unprocessed, function(x) {
        x <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = x,
                                                                  assay = "RNA"),
                                                             SCtransform_args))

        if (!is.null(var_feature_set)) {
          Seurat::VariableFeatures(x) <- var_feature_set
        }
        return(x)
      })

      if (!is.null(var_feature_filter)) {
        SO_unprocessed <- lapply(SO_unprocessed,
                                 FUN = var_feature_filter_removal,
                                 var_feature_filter = var_feature_filter,
                                 normalization = normalization,
                                 vars.to.regress = vars.to.regress,
                                 SCtransform_args = SCtransform_args,
                                 FindVariableFeatures_args = FindVariableFeatures_args)
      }

      anchor.features <- Seurat::SelectIntegrationFeatures(SO_unprocessed,
                                                           assay = rep("SCT", length(SO_unprocessed)),
                                                           nfeatures = SCtransform_args[["variable.features.n"]],
                                                           fvf.nfeatures = SCtransform_args[["variable.features.n"]])

      # SO <- Seurat::CreateSeuratObject(counts = do.call(cbind, purrr::map(SO_unprocessed, get_layer, layer = "counts")),
      #                                  meta.data = dplyr::bind_rows(purrr::map(SO_unprocessed, ~.x@meta.data)))

      ## better for memory
      ## and much faster
      meta.data <- purrr::map_dfr(SO_unprocessed, ~.x@meta.data)
      SO_unprocessed <- purrr::map(SO_unprocessed,
                                   get_layer,
                                   layer = "counts")
      SO <- Seurat::CreateSeuratObject(counts = chunk_wise_cbind(x = SO_unprocessed),
                                       meta.data = meta.data)
      rm(SO_unprocessed)



      #SO <- merge(x = SO_unprocessed[[1]], y = SO_unprocessed[2:length(SO_unprocessed)], merge.data = T, collapse = T)
      SO <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = SO,
                                                                 assay = "RNA"),
                                                            SCtransform_args))
      Seurat::VariableFeatures(SO) <- anchor.features
    } else {

      intersect_features <- purrr::reduce(purrr::map(SO_unprocessed, rownames), intersect)
      feature_numbers <- purrr::map_int(SO_unprocessed, nrow)
      feature_number_common <- length(intersect_features)
      if (any(feature_number_common != feature_numbers)) {
        message("unequal features across inputs:")
        print(feature_numbers)
        message("common features: ", feature_number_common)
      }

      # SO <- Seurat::CreateSeuratObject(counts = do.call(cbind, purrr::map(SO_unprocessed,
      #                                                                     get_layer,
      #                                                                     layer = "counts",
      #                                                                     features = intersect_features)),
      #                                  meta.data = dplyr::bind_rows(purrr::map(SO_unprocessed, ~.x@meta.data)))

      ## better for memory
      ## and much faster
      meta.data <- purrr::map_dfr(SO_unprocessed, ~.x@meta.data)
      SO_unprocessed <- purrr::map(SO_unprocessed,
                                   get_layer,
                                   layer = "counts",
                                   features = intersect_features)
      SO <- Seurat::CreateSeuratObject(counts = chunk_wise_cbind(x = SO_unprocessed),
                                       meta.data = meta.data)
      rm(SO_unprocessed)





      ## dont run SCTransform twice.
      # future::plan(strategy = "multisession", workers = 2)
      # future::plan(strategy = "sequential") # was faster
      # SO <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = SO,
      #                                                            assay = "RNA"),
      #                                                       SCtransform_args))


      if (!is.null(var_feature_set)) {
        Seurat::VariableFeatures(SO) <- var_feature_set
      }

      if (interactive_varfeat_selection && is.null(var_feature_set)) {
        SO <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = SO),
                                                                       FindVariableFeatures_args))
        vfplot <- varfeat_plot(SO, n_varfeat = interactive_varfeat_selection_inds)
        print(vfplot)
        SCtransform_args[["variable.features.n"]] <- get_numeric_input("select number of variable features.")
        SO <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = SO,
                                                                   assay = "RNA"),
                                                              SCtransform_args))
      } else {
        SO <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = SO,
                                                                   assay = "RNA"),
                                                              SCtransform_args))
        try(expr = {
          varfeat_plot(obj = SO, n_varfeat = SCtransform_args[["variable.features.n"]])
        }, silent = T)

      }

      # remove var features which are to filter
      if (!is.null(var_feature_filter)) {
        SO <- var_feature_filter_removal(SO = SO,
                                         var_feature_filter = var_feature_filter,
                                         normalization = normalization,
                                         vars.to.regress = vars.to.regress,
                                         SCtransform_args = SCtransform_args,
                                         FindVariableFeatures_args = FindVariableFeatures_args)
      }
    }
    SO <- Seurat::NormalizeData(SO, assay = "RNA", verbose = FindVariableFeatures_args[["verbose"]])

  } else if (normalization == "LogNormalize") {

    if (hvf_determination_before_merge) {
      SO_unprocessed <- lapply(SO_unprocessed, FUN = Seurat::NormalizeData, assay = "RNA", verbose = FindVariableFeatures_args[["verbose"]])

      SO_unprocessed <- lapply(SO_unprocessed, function(x) {

        x <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = x,
                                                                           assay = "RNA"),
                                                                      FindVariableFeatures_args))
        if (!is.null(var_feature_set)) {
          Seurat::VariableFeatures(x) <- var_feature_set
        }
        return(x)
      })
      #SO_unprocessed <- lapply(SO_unprocessed, FUN = Seurat::FindVariableFeatures, assay = "RNA", selection.method = "vst", nfeatures = nhvf, verbose = verbose)

      if (!is.null(var_feature_filter)) {
        SO_unprocessed <- lapply(SO_unprocessed,
                                 FUN = var_feature_filter_removal,
                                 var_feature_filter = var_feature_filter,
                                 normalization = normalization,
                                 vars.to.regress = vars.to.regress,
                                 SCtransform_args = SCtransform_args,
                                 FindVariableFeatures_args = FindVariableFeatures_args)
      }
      anchor.features <- Seurat::SelectIntegrationFeatures(SO_unprocessed,
                                                           assay = rep("RNA", length(SO_unprocessed)),
                                                           nfeatures = FindVariableFeatures_args[["nfeatures"]],
                                                           verbose = FindVariableFeatures_args[["verbose"]])



      # SO <- Seurat::CreateSeuratObject(counts = do.call(cbind, purrr::map(SO_unprocessed, get_layer, layer = "counts")),
      #                                  meta.data = dplyr::bind_rows(purrr::map(SO_unprocessed, ~.x@meta.data)))
      meta.data <- purrr::map_dfr(SO_unprocessed, ~.x@meta.data)
      SO_unprocessed <- purrr::map(SO_unprocessed,
                                   get_layer,
                                   layer = "counts")
      SO <- Seurat::CreateSeuratObject(counts = chunk_wise_cbind(x = SO_unprocessed),
                                       meta.data = meta.data)
      rm(SO_unprocessed)

      SO <- Seurat::NormalizeData(SO, assay = "RNA", verbose = FindVariableFeatures_args[["verbose"]])
      Seurat::VariableFeatures(SO) <- anchor.features
    } else {
      # SO <- Seurat::CreateSeuratObject(counts = do.call(cbind, purrr::map(SO_unprocessed, get_layer, layer = "counts")),
      #                                  meta.data = dplyr::bind_rows(purrr::map(SO_unprocessed, ~.x@meta.data)))
      meta.data <- purrr::map_dfr(SO_unprocessed, ~.x@meta.data)
      SO_unprocessed <- purrr::map(SO_unprocessed,
                                   get_layer,
                                   layer = "counts")

      SO <- Seurat::CreateSeuratObject(counts = chunk_wise_cbind(x = SO_unprocessed),
                                       meta.data = meta.data)
      rm(SO_unprocessed)

      #SO <- merge(x = SO_unprocessed[[1]], y = SO_unprocessed[2:length(SO_unprocessed)], merge.data = T, collapse = T)
      SO <- Seurat::NormalizeData(SO, assay = "RNA", verbose = FindVariableFeatures_args[["verbose"]])

      SO <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = SO,
                                                                          assay = "RNA"),
                                                                     FindVariableFeatures_args))

      if (!is.null(var_feature_set)) {
        Seurat::VariableFeatures(SO) <- var_feature_set
      }

      if (interactive_varfeat_selection && is.null(var_feature_set)) {
        vfplot <- varfeat_plot(SO, n_varfeat = interactive_varfeat_selection_inds)
        print(vfplot)
        FindVariableFeatures_args[["nfeatures"]] <- get_numeric_input("select number of variable features.")
        SO <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = SO,
                                                                            assay = "RNA"),
                                                                       FindVariableFeatures_args))
      } else {
        try(expr = {
          varfeat_plot(obj = SO, n_varfeat = FindVariableFeatures_args[["nfeatures"]])
        }, silent = T)
      }

      if (!is.null(var_feature_filter)) {
        SO <- var_feature_filter_removal(SO = SO,
                                         var_feature_filter = var_feature_filter,
                                         normalization = normalization,
                                         vars.to.regress = vars.to.regress,
                                         SCtransform_args = SCtransform_args,
                                         FindVariableFeatures_args = FindVariableFeatures_args)
      }
    }

    if (scaling == "scale") {
      SO <- Seurat::ScaleData(
        SO,
        assay = "RNA",
        vars.to.regress = vars.to.regress,
        verbose = FindVariableFeatures_args[["verbose"]]
      )
    } else {
      SO <- proportional_fit_pachterlab(SO, vars.to.regress = vars.to.regress)
    }

  }

  SO <- Gmisc::fastDoCall(
    Seurat::RunPCA,
    args = c(list(object = SO), RunPCA_args)
  )

  if (interactive_pc_selection) {
    print(scexpr::elbowplot2(SO, npcs = RunPCA_args[["npcs"]])[["plot"]])

    RunPCA_args[["npcs"]] <- get_numeric_input("select number of pc.")
    SO@reductions[[RunPCA_args[["reduction.name"]]]] <- NULL

    RunPCA_args <- check_RunPCA_args(#obj = SO,
      RunPCA_args = RunPCA_args,
      normalization = normalization,
      npcs = RunPCA_args[["npcs"]],
      seed = RunPCA_args[["seed"]],
      nhvf = SCtransform_args[["variable.features.n"]],
      verbose = RunPCA_args[["verbose"]],
      var_feature_set = var_feature_set)

    SO <- Gmisc::fastDoCall(Seurat::RunPCA, args = c(list(object = SO), RunPCA_args))

    c(RunHarmony_args, batch_corr) %<-% check_RunHarmony_args(RunHarmony_args = RunHarmony_args,
                                                              RunPCA_args = RunPCA_args,
                                                              batch_corr = batch_corr)
  }
  # SO <- Seurat::ProjectDim(SO, reduction = "pca", do.center = T, overwrite = F, verbose = verbose)


  if (batch_corr == "harmony") {
    SO <- Gmisc::fastDoCall(harmony:::RunHarmony.Seurat, args = c(list(object = SO), RunHarmony_args))
    # assay.use = switch(normalization, SCT = "SCT", LogNormalize = "RNA", RNA = "RNA")
  }


  return(list(SO = SO, RunPCA_args = RunPCA_args, RunHarmony_args = RunHarmony_args))
}

var_feature_filter_removal <- function(SO,
                                       var_feature_filter,
                                       max_rounds = 5,
                                       normalization,
                                       vars.to.regress,
                                       SCtransform_args,
                                       FindVariableFeatures_args) {

  ## rerun SCTransform (or FindVariableFeatures) until nhvf is met while filtering for var_feature_filter
  ## max iterations is 5; maybe print some messages about progress
  ## filtering for var_feature_filter will affect PCA and all other downstream calculation which are based on PCA

  ## intention: filter TCR/BCR chain genes
  ## alternatively one could also regress them out?!

  if (any(!var_feature_filter %in% rownames(SO))) {
    ## print message?!
    var_feature_filter <- var_feature_filter[which(var_feature_filter %in% rownames(SO))]
    if (length(var_feature_filter) == 0) {
      return(SO)
    }
  }

  n <- 1
  while (any(Seurat::VariableFeatures(SO) %in% var_feature_filter) &&
         length(Seurat::VariableFeatures(SO)[which(!Seurat::VariableFeatures(SO) %in% var_feature_filter)]) < SCtransform_args[["variable.features.n"]] &&
         n <= max_rounds) {
    message(sum(Seurat::VariableFeatures(SO) %in% var_feature_filter), " of var_feature_filter found in Variable Features. Round ", n, " of increasing nhvf to ", SCtransform_args[["variable.features.n"]] + length(intersect(Seurat::VariableFeatures(SO), var_feature_filter)), " so that var_feature_filter can be removed while nhvf = " , SCtransform_args[["variable.features.n"]], " is met.")

    if (normalization == "SCT") {
      SCtransform_args[which(names(SCtransform_args) == "variable.features.n")] <- SCtransform_args[["variable.features.n"]] + length(intersect(Seurat::VariableFeatures(SO), var_feature_filter))
      SO <- Gmisc::fastDoCall(Seurat::SCTransform, args = c(list(object = SO,
                                                                 assay = "RNA"),
                                                            SCtransform_args))

      #SO <- Seurat::SCTransform(SO, assay = "RNA", vst.flavor = "v2", method = "glmGamPoi", variable.features.n = nhvf + length(intersect(Seurat::VariableFeatures(SO), var_feature_filter)), vars.to.regress = vars.to.regress, seed.use = seed, verbose = verbose)
    }
    if (normalization %in% c("LogNormalize", "RNA")) {
      FindVariableFeatures_args[which(names(FindVariableFeatures_args) == "nfeatures")] <- FindVariableFeatures_args[["nfeatures"]] + length(intersect(Seurat::VariableFeatures(SO), var_feature_filter))
      SO <- Gmisc::fastDoCall(Seurat::FindVariableFeatures, args = c(list(object = SO,
                                                                          assay = "RNA"),
                                                                     FindVariableFeatures_args))
      #SO <- Seurat::FindVariableFeatures(SO, selection.method = "vst", nfeatures = nhvf + length(intersect(Seurat::VariableFeatures(SO), var_feature_filter)), verbose = verbose, assay = "RNA")
    }
    n <- n + 1
  }
  Seurat::VariableFeatures(SO) <- Seurat::VariableFeatures(SO)[which(!Seurat::VariableFeatures(SO) %in% var_feature_filter)]

  return(SO)
}

check_RunHarmony_args <- function(RunHarmony_args,
                                  RunPCA_args,
                                  batch_corr,
                                  SO = NULL) {
  RunHarmony_args <- RunHarmony_args[which(!names(RunHarmony_args) %in% c("object", "assay.use", "verbose"))]
  RunHarmony_args[["reduction.use"]] <- RunPCA_args[["reduction.name"]]
  RunHarmony_args[["reduction.save"]] <- paste0("harmony_", RunPCA_args[["reduction.name"]])
  RunHarmony_args[["dims.use"]] <- 1:RunPCA_args[["npcs"]]

  # for so_prep04
  # providing SO is the gatekeeper to optionally modify batch_corr
  if (!is.null(SO)) {
    if (batch_corr == "harmony") {
      if (!"group.by.vars" %in% names(RunHarmony_args)) {
        stop("group.by.vars missing in RunHarmony_args.")
      }
      if (any(!RunHarmony_args[["group.by.vars"]] %in% names(SO@meta.data))) {
        stop("some group.by.vars from RunHarmony_args not in names(SO@meta.data).")
      }
      if (length(unique(SO@meta.data[[RunHarmony_args[["group.by.vars"]]]])) == 1) {
        message("only one level in group.by.vars: batch_corr set to none.")
        batch_corr <- "none"
      }
    }
  }

  return(list(RunHarmony_args, batch_corr))
}

check_RunPCA_args <- function(RunPCA_args,
                              normalization,
                              npcs,
                              nhvf,
                              seed = 42,
                              verbose = T,
                              var_feature_set) {
  # actually only very few arguments are allowed to be passed by RunPCA_args. Otherwise the function would break.

  pca_ext <- ifelse(normalization == "LogNormalize", "RNA", normalization)
  pca_ext <- tolower(pca_ext)

  RunPCA_args[["npcs"]] <- npcs
  RunPCA_args[["seed.use"]] <- seed
  RunPCA_args[["verbose"]] <- verbose
  redname <- paste0("pca", npcs, "_", pca_ext, ifelse(is.null(var_feature_set), nhvf, length(var_feature_set)))
  RunPCA_args[["reduction.name"]] <- redname

  # i <- 0
  # while (redname %in% names(obj@reductions)) {
  #   i <- i+1
  #   redname <- paste0("pca", npcs, "_", i, "_", pca_ext)
  # }
  #RunPCA_args <- c(list(reduction.name = redname), RunPCA_args)


  # if (!"ndims.print" %in% names(RunPCA_args)) {
  #   RunPCA_args <- c(list(ndims.print = 0), RunPCA_args)
  # }
  # if (!"nfeatures.print" %in% names(RunPCA_args)) {
  #   RunPCA_args <- c(list(nfeatures.print = 0), RunPCA_args)
  # }

  if ("reduction.key" %in% names(RunPCA_args)) {
    message("reduction.key in RunPCA_args not used.")
    RunPCA_args <- RunPCA_args[-which(names(RunPCA_args) == "reduction.key")]
  }
  if ("assay" %in% names(RunPCA_args)) {
    message("assay in RunPCA_args not used.")
    RunPCA_args <- RunPCA_args[-which(names(RunPCA_args) == "assay")]
  }
  return(RunPCA_args)
}


check_celltype_refs <- function(celltype_refs, celltype_label) {
  if (!is.null(celltype_refs)) {
    if (!is.list(celltype_refs)) {
      stop("celltype_refs should be a named list of reference data sets from celldex or similar.")
    }
    if (is.null(names(celltype_refs))) {
      stop("Provide names for celltype_refs.")
    }
    if (any(duplicated(names(celltype_refs)))) {
      stop("names for celltype_refs must be unique.")
    }

    if (!is.list(celltype_label)) {
      celltype_label <- list(celltype_label)
    }
    if (length(celltype_label) == 1) {
      celltype_label <- rep(celltype_label, length(celltype_refs))
    }
    if (length(celltype_label) != length(celltype_refs)) {
      stop("celltype_label and celltype_refs must have the same lengths. Please choose one label for each ref.")
    }
    ## adjust to seurat, summexp or matrix
    for (i in seq_along(celltype_refs)) {
      if (methods::is(celltype_refs[[i]], "SummarizedExperiment")) {
        celltype_label[[i]] <- intersect(celltype_label[[i]], names(celltype_refs[[i]]@colData@listData))
      } else if (methods::is(celltype_refs[[i]], "Seurat")) {
        celltype_label[[i]] <- intersect(celltype_label[[i]], names(celltype_refs[[i]]@meta.data))
      } else if (methods::is(celltype_refs[[i]], "matrix") || methods::is(celltype_refs[[i]], "sparseMatrix")) {
        celltype_label[[i]] <- celltype_label[[i]][which(lengths(celltype_label[[i]]) == ncol(celltype_refs[[i]]))]
      } else {
        stop("celltype_refs must be Seurat, SummarizedExperiment or gene x cell matrix.")
      }
    }

    return(celltype_label)
  }
}

check_celltype_ref_clusters <- function(celltype_ref_clusters,
                                        batch_corr,
                                        normalization,
                                        FindClusters_args) {
  if (!is.null(celltype_ref_clusters)) {
    #check if celltype_ref_clusters can exist
    pref <- ifelse(batch_corr == "integration", "integrated", ifelse(normalization == "SCT", "SCT", "RNA"))
    mid <- "_snn_res."
    if (length(FindClusters_args[["resolution"]])) {
      suf <- gsub("\\.0$", "", FindClusters_args[["resolution"]])
    } else {
      suf <- "0.8"
    }
    candidates <- paste0(pref,mid,suf)
    if (!celltype_ref_clusters %in% candidates) {
      stop("celltype_ref_clusters not found in candidates based on batch_corr, normalization and cluster_resolutions: ", paste(candidates, collapse = ", "))
    }
  }
}

check_SO_unprocessed_and_samples <- function(SO_unprocessed,
                                             samples,
                                             features,
                                             features_invert,
                                             batch_corr,
                                             RunHarmony_args,
                                             verbose,
                                             cells,
                                             cells_invert,
                                             downsample,
                                             min_cells,
                                             downsample_method,
                                             meta_data_join,
                                             mc.cores = 8) {

  SO_unprocessed <- normalize_SO_unprocessed(SO_unprocessed)

  if (is.null(samples)) {
    samples <- names(SO_unprocessed)
  } else {
    if (any(!tolower(samples) %in% tolower(names(SO_unprocessed)))) {
      message("samples not found in SO_unprocessed: ", paste(samples[which(!samples %in% names(SO_unprocessed))], collapse = ","))
    }
  }
  SO_unprocessed <- SO_unprocessed[which(tolower(names(SO_unprocessed)) %in% tolower(samples))]

  SO_unprocessed <- subset_SO_unprocessed(
    SO_unprocessed = SO_unprocessed,
    cells = cells,
    cells_invert = cells_invert,
    downsample = downsample,
    min_cells = min_cells,
    downsample_method = downsample_method)

  # create objects from scratch to rm all previous traces like commands or so
  SO_unprocessed <- parallel::mclapply(SO_unprocessed, function(x) {
    get_layer(obj = x, assay = "RNA", layer = "counts", features = features, features_invert = features_invert) |>
      SeuratObject::CreateSeuratObject() |>
      SeuratObject::AddMetaData(x@meta.data) |>
      Seurat::NormalizeData(verbose = F, assay = "RNA")
  }, mc.cores = mc.cores)

  if (!is.null(meta_data_join)) {
    for (z in meta_data_join) {
      SO_unprocessed <- purrr::map(SO_unprocessed, ~join_meta_data(.x, df = z, verbose = F))
    }
  }

  if (batch_corr == "harmony" && length(SO_unprocessed) > 1) {
    if (!"group.by.vars" %in% names(RunHarmony_args)) {
      stop("Please provide one or more group.by.vars from meta.data in RunHarmony_args as a list: ", paste(names(SO_unprocessed[[1]]@meta.data), collapse = ", "), ".")
    }
    ids <- unlist(purrr::map(SO_unprocessed, ~unique(.x@meta.data[[RunHarmony_args[["group.by.vars"]]]])))
    if (anyDuplicated(ids)) {
      message("duplicate harmony group.by.vars found across SO. this may be unexpected.")
    }
    if (length(unique(ids)) == 1) {
      message("only one harmony group.by.vars found. setting to names of SO.")
      SO_unprocessed <- purrr::map(names(SO_unprocessed), function(x) {
        SO_unprocessed[[x]]@meta.data[[RunHarmony_args[["group.by.vars"]]]] <- x
        return(SO_unprocessed[[x]])
      })
    }
  }

  # if (is.null(samples)) {
  #   samples <- names(SO_unprocessed)
  # } else {
  #   if (any(!samples %in% names(SO_unprocessed))) {
  #     message("samples not found in SO_unprocessed: ", samples[which(!samples %in% names(SO_unprocessed))])
  #   }
  # }
  # SO_unprocessed <- SO_unprocessed[which(names(SO_unprocessed) %in% samples)]

  return(list(SO_unprocessed, samples))
}


normalize_SO_unprocessed <- function(SO_unprocessed) {
  is_seurat <- function(x) methods::is(x, "Seurat")
  is_count_matrix <- function(x) is.matrix(x) || methods::is(x, "Matrix")

  set_missing_names <- function(x, prefix = "sample") {
    object_names <- names(x)
    if (is.null(object_names)) {
      object_names <- rep("", length(x))
    }

    missing_names <- is.na(object_names) | !nzchar(object_names)
    if (any(missing_names)) {
      object_names[missing_names] <- paste0(prefix, "_", which(missing_names))
    }

    unique_names <- make.unique(object_names, sep = "_")
    if (!identical(unique_names, object_names)) {
      message("Duplicate sample names made unique: ", paste(unique_names, collapse = ", "))
    }
    names(x) <- unique_names
    x
  }

  as_seurat_list <- function(x, context, prefix = "sample") {
    if (is_seurat(x)) {
      x <- list(x)
    }

    if (!is.list(x) || !length(x) || !all(vapply(x, is_seurat, logical(1)))) {
      stop(
        context,
        " must contain a Seurat object or a list containing only Seurat objects.",
        call. = FALSE
      )
    }

    set_missing_names(x, prefix = prefix)
  }

  matrix_to_seurat <- function(x, sample_name) {
    if (!nrow(x) || !ncol(x)) {
      stop(
        "UMI matrix '", sample_name, "' must contain at least one gene and one cell.",
        call. = FALSE
      )
    }

    gene_names <- rownames(x)
    cell_names <- colnames(x)
    if (is.null(gene_names) || anyNA(gene_names) || any(!nzchar(gene_names))) {
      stop("UMI matrix '", sample_name, "' has missing or empty gene names.", call. = FALSE)
    }
    if (is.null(cell_names) || anyNA(cell_names) || any(!nzchar(cell_names))) {
      stop("UMI matrix '", sample_name, "' has missing or empty cell names.", call. = FALSE)
    }
    if (anyDuplicated(gene_names)) {
      stop("UMI matrix '", sample_name, "' has duplicated gene names.", call. = FALSE)
    }
    if (anyDuplicated(cell_names)) {
      stop("UMI matrix '", sample_name, "' has duplicated cell names.", call. = FALSE)
    }

    stored_values <- if (methods::is(x, "sparseMatrix") && "x" %in% methods::slotNames(x)) {
      methods::slot(x, "x")
    } else if (methods::is(x, "sparseMatrix")) {
      1
    } else {
      x
    }
    if (!is.numeric(stored_values) && !is.integer(stored_values) && !is.logical(stored_values)) {
      stop("UMI matrix '", sample_name, "' must contain numeric counts.", call. = FALSE)
    }
    if (anyNA(stored_values) || any(!is.finite(stored_values))) {
      stop("UMI matrix '", sample_name, "' contains missing or non-finite counts.", call. = FALSE)
    }
    if (any(stored_values < 0)) {
      stop("UMI matrix '", sample_name, "' contains negative counts.", call. = FALSE)
    }

    SeuratObject::CreateSeuratObject(counts = x, project = sample_name)
  }

  matrix_list_to_seurat <- function(x, context) {
    matrix_names <- names(x)
    if (is.null(matrix_names) || anyNA(matrix_names) || any(!nzchar(matrix_names))) {
      stop(context, " must be a named list of UMI matrices.", call. = FALSE)
    }

    x <- set_missing_names(x)
    matrix_names <- names(x)
    x <- Map(matrix_to_seurat, x, matrix_names)
    names(x) <- matrix_names
    x
  }

  read_seurat_rds <- function(path, supplied_name = "") {
    value <- tryCatch(
      readRDS(path),
      error = function(error) {
        stop(
          "Failed to read RDS file '", path, "': ", conditionMessage(error),
          call. = FALSE
        )
      }
    )

    file_prefix <- tools::file_path_sans_ext(basename(path))
    if (is_count_matrix(value)) {
      object_name <- if (!is.na(supplied_name) && nzchar(supplied_name)) {
        supplied_name
      } else {
        file_prefix
      }
      value <- stats::setNames(list(value), object_name)
      return(matrix_list_to_seurat(value, context = paste0("RDS file '", path, "'")))
    }
    if (is.list(value) && length(value) && all(vapply(value, is_count_matrix, logical(1)))) {
      return(matrix_list_to_seurat(value, context = paste0("RDS file '", path, "'")))
    }
    if (is_seurat(value)) {
      object_name <- if (!is.na(supplied_name) && nzchar(supplied_name)) {
        supplied_name
      } else {
        file_prefix
      }
      value <- stats::setNames(list(value), object_name)
    }
    as_seurat_list(value, context = paste0("RDS file '", path, "'"), prefix = file_prefix)
  }

  if (is_seurat(SO_unprocessed)) {
    return(stats::setNames(list(SO_unprocessed), "sample_1"))
  }

  if (is.list(SO_unprocessed)) {
    if (!length(SO_unprocessed)) {
      stop("SO_unprocessed cannot be an empty list.", call. = FALSE)
    }

    list_is_seurat <- vapply(SO_unprocessed, is_seurat, logical(1))
    list_is_matrix <- vapply(SO_unprocessed, is_count_matrix, logical(1))
    list_is_path <- vapply(
      SO_unprocessed,
      function(x) is.character(x) && length(x) == 1L && !is.na(x),
      logical(1)
    )

    if (all(list_is_seurat)) {
      return(set_missing_names(SO_unprocessed))
    }
    if (all(list_is_matrix)) {
      return(matrix_list_to_seurat(SO_unprocessed, context = "SO_unprocessed"))
    }
    if (all(list_is_path)) {
      supplied_names <- names(SO_unprocessed)
      SO_unprocessed <- vapply(SO_unprocessed, identity, character(1), USE.NAMES = FALSE)
      names(SO_unprocessed) <- supplied_names
    } else {
      stop(
        "SO_unprocessed must be a list containing only Seurat objects, only gene-by-cell UMI matrices, or only single RDS paths.",
        call. = FALSE
      )
    }
  }

  if (!is.character(SO_unprocessed) || !length(SO_unprocessed)) {
    stop(
      "SO_unprocessed must be a Seurat object, a list of Seurat objects, ",
      "a named list of gene-by-cell UMI matrices, a character vector of RDS paths, ",
      "or a list of single RDS paths.",
      call. = FALSE
    )
  }
  if (anyNA(SO_unprocessed) || any(!nzchar(SO_unprocessed))) {
    stop("SO_unprocessed contains a missing or empty RDS path.", call. = FALSE)
  }

  invalid_extensions <- SO_unprocessed[!grepl("\\.rds$", SO_unprocessed, ignore.case = TRUE)]
  if (length(invalid_extensions)) {
    stop(
      "All SO_unprocessed paths must end in .rds. Invalid paths: ",
      paste(invalid_extensions, collapse = ", "),
      call. = FALSE
    )
  }

  missing_files <- SO_unprocessed[!file.exists(SO_unprocessed)]
  if (length(missing_files)) {
    stop(
      "SO_unprocessed files not found: ", paste(missing_files, collapse = ", "),
      call. = FALSE
    )
  }

  supplied_names <- names(SO_unprocessed)
  if (is.null(supplied_names)) {
    supplied_names <- rep("", length(SO_unprocessed))
  }
  loaded <- Map(read_seurat_rds, unname(SO_unprocessed), supplied_names)
  loaded <- do.call(c, unname(loaded))
  set_missing_names(loaded)
}

subset_SO_unprocessed <- function(SO_unprocessed,
                                  cells,
                                  cells_invert = F,
                                  downsample,
                                  min_cells,
                                  downsample_method) {


  if (!is.null(cells)) {
    SO_unprocessed <- purrr::map(SO_unprocessed, function(x) {
      objcells <- cells2(x)

      if (cells_invert) {
        cells_select <- setdiff(objcells, cells)
      } else {
        cells_select <- cells
      }

      if (length(which(objcells %in% cells_select)) == 0) {
        return(NULL)
      }
      return(subset2(x, cells = objcells[which(objcells %in% cells_select)]))
    })
  }

  isnull <- purrr::map_lgl(SO_unprocessed, is.null)
  if (any(isnull)) {
    message("No cells found for: ", paste(names(SO_unprocessed)[which(isnull)], collapse = ", "))
    SO_unprocessed <- SO_unprocessed[which(!isnull)]
    if (!length(SO_unprocessed)) {
      stop("No Seurat objects left after filtering for cells.")
    }
  }

  if (downsample > 1 && downsample < min_cells) {
    message("downsample set to min_cells.")
    downsample <- min_cells
  } else if (downsample < 1) {
    # check if downsampling forces samples in SO_unprocessed below min_cells
    if (any(purrr::map(SO_unprocessed, ~as.integer(downsample*length(Seurat::Cells(.x)))) < min_cells)) {
      message("downsampling leads some samples to drop below min_cells.")
    }
  }


  if (downsample_method == "uniform") {
    SO_unprocessed <- purrr::map(SO_unprocessed, ~downsample_seurat(obj = .x, downsample = downsample))
  } else {
    if (downsample < 1) {
      ncells <- purrr::map(SO_unprocessed, ~as.integer(downsample*length(Seurat::Cells(.x))))
    } else if (downsample > 1) {
      ncells <- rep(downsample, length(SO_unprocessed))
    }
    # reduce var feature to avoid error in leverage calc; SketchData caused errors, so do it manually
    # no zero variance columns!
    lvs <- purrr::map(SO_unprocessed, function(x) {
      tryCatch(
        expr = {
          x <- Seurat::FindVariableFeatures(x, nfeatures = 500, verbose = F)
          lvs <- Seurat::LeverageScore(get_layer(
            obj = x,
            assay = "RNA",
            layer = "counts",
            features = Seurat::VariableFeatures(x)
          ), verbose = F)
        },
        error = function(err) {
          x <- Seurat::FindVariableFeatures(x, nfeatures = 200, verbose = F)
          lvs <- Seurat::LeverageScore(get_layer(
            obj = x,
            assay = "RNA",
            layer = "counts",
            features = Seurat::VariableFeatures(x)
          ), verbose = F)
        }
      )
      return(lvs)
    })
    SO_unprocessed <- purrr::pmap(list(SO_unprocessed, ncells, lvs),
                                  function(x, y, z) subset2(
                                    x,
                                    cells = sample(Seurat::Cells(x), size = y, replace = F, prob = z)
                                  ))
  }

  SO_unprocessed <- purrr::discard(SO_unprocessed, is.null)

  # remove samples with insufficient number of cells
  rm.nm <- names(SO_unprocessed[which(purrr::map_lgl(SO_unprocessed, ~length(Seurat::Cells(.x)) < min_cells))])
  if (length(rm.nm)) {
    SO_unprocessed <- SO_unprocessed[which(!names(SO_unprocessed) %in% rm.nm)]
    message("samples removed due to min.cells: ", paste(rm.nm, collapse = ","))
  }

  nsamples <- length(SO_unprocessed)
  message("Samples included (", nsamples, "): ", paste(names(SO_unprocessed), collapse=", "))

  return(SO_unprocessed)
}


check_SCtransform_args <- function(SCtransform_args,
                                   nhvf,
                                   vars.to.regress,
                                   verbose,
                                   seed,
                                   var_feature_set) {
  # prep SCtransform args once for all
  SCtransform_args <- SCtransform_args[which(!names(SCtransform_args) %in% c("object", "assay", "new.assay.name", "seed.use", "verbose"))]

  SCtransform_args[["variable.features.n"]] <- ifelse(is.null(var_feature_set), nhvf, length(var_feature_set))
  # Character vector of genes to compute residuals for. Default NULL (all genes). If set, these become the assay’s variable features.
  SCtransform_args[["residual.features"]] <- var_feature_set
  SCtransform_args[["verbose"]] <- verbose
  SCtransform_args[["seed.use"]] <- seed

  if (!"vst.flavor" %in% names(SCtransform_args)) {
    SCtransform_args <- c(SCtransform_args, list(vst.flavor = "v2"))
  }
  if (!"method" %in% names(SCtransform_args)) {
    SCtransform_args <- c(SCtransform_args, list(method = "glmGamPoi"))
  }
  if (!"vars.to.regress" %in% names(SCtransform_args)) {
    SCtransform_args <- c(SCtransform_args, list(vars.to.regress = vars.to.regress))
  }
  return(SCtransform_args)
}

check_FindVariableFeatures_args <- function(FindVariableFeatures_args,
                                            nhvf,
                                            verbose) {

  # prep FindVariableFeatures args once for all
  FindVariableFeatures_args <- FindVariableFeatures_args[which(!names(FindVariableFeatures_args) %in% c("object", "assay", "verbose"))]
  FindVariableFeatures_args[["nfeatures"]] <- nhvf
  FindVariableFeatures_args[["verbose"]] <- verbose

  return(FindVariableFeatures_args)
}

check_FindIntegrationAnchors_args <- function(FindIntegrationAnchors_args,
                                              anchor.features,
                                              k.filter,
                                              k.score,
                                              npcs) {
  FindIntegrationAnchors_args <- FindIntegrationAnchors_args[which(!names(FindIntegrationAnchors_args) %in% c("object.list", "normalization.method", "verbose"))]
  if (!"anchor.features" %in% names(FindIntegrationAnchors_args)) {
    FindIntegrationAnchors_args <- c(list(anchor.features = anchor.features), FindIntegrationAnchors_args)
  }
  if (!"k.filter" %in% names(FindIntegrationAnchors_args)) {
    FindIntegrationAnchors_args <- c(list(k.filter = k.filter), FindIntegrationAnchors_args)
  }
  if (!"k.score" %in% names(FindIntegrationAnchors_args)) {
    FindIntegrationAnchors_args <- c(list(k.score = k.score), FindIntegrationAnchors_args)
  }
  if (!"reduction" %in% names(FindIntegrationAnchors_args)) {
    FindIntegrationAnchors_args <- c(list(reduction = "rpca"), FindIntegrationAnchors_args)
  }
  # https://github.com/satijalab/seurat/issues/4262
  if (!"dims" %in% names(FindIntegrationAnchors_args)) {
    FindIntegrationAnchors_args <- c(list(dims = 1:npcs), FindIntegrationAnchors_args)
  }
  return(FindIntegrationAnchors_args)
}

run_celltyping <- function(SO,
                           celltype_refs,
                           celltype_ref_clusters,
                           celltype_label) {
  scexpr:::.ensure_package("SingleR")
  if (!is.null(celltype_refs) && !is.null(celltype_ref_clusters) && !celltype_ref_clusters %in% names(SO@meta.data)) {
    message("celltype_ref_clusters not found in SO meta data. Will be set to NULL and SingleR will operate on single cell level.")
    celltype_ref_clusters <- NULL
  }

  if (is.null(celltype_ref_clusters)) {
    refs <- NULL
  } else {
    refs <- SO@meta.data[,celltype_ref_clusters]
  }

  for (i in seq_along(celltype_refs)) {
    for (j in celltype_label[[i]]) {
      out <- labeltransfer_singler(test_obj = SO,
                                   test_clusters = celltype_ref_clusters,
                                   ref_obj = celltype_refs[[i]],
                                   ref_labels = j,
                                   name_prefix = names(celltype_refs)[i])
      SO <- Seurat::AddMetaData(SO, out$metadata)
      Seurat::Misc(SO, paste0(names(celltype_refs)[i], "__", j)) <- out[1:4]
    }
  }
  return(SO)
}


get_numeric_input <- function(prompt = "Enter a number: ") {
  repeat {
    input <- readline(prompt)      # read as string
    num <- suppressWarnings(as.numeric(input))  # try to convert to numeric

    if (!is.na(num)) {
      return(num)                  # return if conversion successful
    } else {
      cat("Invalid input. Please enter a numeric value.\n")
    }
  }
}



chunk_wise_cbind <- function(x, nchunk = 0.2) {
  ## better for memory
  ## and much faster

  if (nchunk < 1) {
    nchunk <- length(x)*nchunk
  }

  x <- make_equal_feature_order(x)

  chunks <- split(x, ceiling(seq_along(x)/nchunk))
  partials <- purrr::map(chunks, ~do.call(cbind, .x))
  result <- do.call(cbind, partials)
  return(result)
}


#' Cluster cells across dimension sets and resolutions
#'
#' Computes nearest-neighbor (NN) and shared nearest-neighbor (SNN) graphs
#' from a dimensional reduction (typically PCA) and performs clustering
#' for each requested set and resolution using Seurat's clustering framework.
#'
#' @param obj A Seurat object containing a dimensional reduction specified by
#'   `red`, or a matrix of cell embeddings/features to be used directly for
#'   neighbor calculation.
#' @param red Character scalar specifying the dimensional reduction to use
#'   when `obj` is a Seurat object. Default is `"pca"`.
#' @param npcs List of integer vectors specifying the component indices for
#'   each dimension set. For example, `list(seq_len(10))` selects the first
#'   ten components together. A bare vector is processed one index at a time.
#'   Use at least two indices per set to keep the input as a matrix. The
#'   signature default `10` selects the tenth component alone, so supply a
#'   list explicitly for clustering.
#' @param FindNeighbors_args Named list of additional arguments passed to
#'   `FindNeighbors2()`. Arguments `object`, `reduction`, and `verbose`
#'   are ignored if supplied. The input columns are selected using `npcs`.
#' @param FindClusters_args Named list of additional arguments passed to
#'   `Seurat::FindClusters()`. Arguments `object` and `verbose`
#'   are ignored if supplied. The default list contains resolutions 0.1, 0.2,
#'   0.3, and 0.4. A custom list without `resolution` uses 0.1. Set
#'   `resolution = NULL` to return the input unchanged.
#' @param verbose Logical indicating whether progress messages should be
#'   printed. Default is `TRUE`.
#' @param mc.cores Maximum number of workers, capped by available cores.
#'   Workers are distributed across dimension sets or, for a single set,
#'   across resolutions. Default is `10`.
#'
#' @details
#' The function first computes nearest-neighbor and shared nearest-neighbor
#' graphs using `FindNeighbors2()`. Clustering is then performed separately
#' for each requested resolution using the SNN graph.
#'
#' Cluster labels are post-processed with
#' `pad_default_cluster_numbers()`. For Seurat objects, metadata column names
#' include the reduction, the minimum and maximum dimension indices, and the
#' clustering resolution.
#'
#' \preformatted{
#' pca_snn1-20_res_0.1
#' pca_snn1-20_res_0.4
#' }
#'
#' @return
#' A Seurat object with cluster assignments added to its metadata, or a data
#' frame of cluster assignments for matrix input. Neighbor graphs and ranked
#' neighbors are discarded after clustering.
#'
#' @seealso
#' \code{\link[Seurat]{FindClusters}},
#' \code{\link[Seurat]{FindNeighbors}}
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Cluster a Seurat object using the first 20 PCs
#' seu <- find_neighbor_and_cluster(
#'   seu,
#'   red = "pca",
#'   npcs = list(seq_len(20))
#' )
#'
#' # Run clustering at custom resolutions
#' seu <- find_neighbor_and_cluster(
#'   seu,
#'   npcs = list(seq_len(20)),
#'   FindClusters_args = list(
#'     resolution = c(0.2, 0.5, 1.0)
#'   )
#' )
#'
#' # Use a matrix of embeddings directly
#' cl <- find_neighbor_and_cluster(
#'   Seurat::Embeddings(seu, "pca"),
#'   npcs = list(seq_len(20))
#' )
#'
#' # https://stats.stackexchange.com/questions/263539/clustering-on-the-output-of-t-sne
#'
#' }
find_neighbor_and_cluster <- function(obj,
                                      red = "pca",
                                      npcs = list(seq_len(10)),
                                      FindNeighbors_args = list(),
                                      FindClusters_args = list(resolution = seq(0.1,0.4,0.1)),
                                      verbose = TRUE,
                                      mc.cores = 10) {

  scexpr:::.ensure_package("brathering")

  FindClusters_args <- FindClusters_args[which(!names(FindClusters_args) %in% c("object", "verbose"))]
  if (!"resolution" %in% names(FindClusters_args)) {
    FindClusters_args[["resolution"]] <- 0.1
  } else {
    if (is.null(FindClusters_args[["resolution"]])) {
      return(obj)
    }
  }

  # see /Volumes/CMS_SSD_2TB/R_scRNAseq/R_scripts/distance_matrices_and_umap.R
  message("FindNeighbors and FindClusters")
  FindNeighbors_args <- FindNeighbors_args[which(!names(FindNeighbors_args) %in% c("object", "reduction", "verbose"))]
  # if (!"dims" %in% names(FindNeighbors_args)) {
  #   FindNeighbors_args <- c(list(dims = 1:npcs), FindNeighbors_args)
  # }
  fun <- FindNeighbors2 # scexpr:::
  # if (use_nn_from_findneighbors_for_umap) {
  #   fun <- Seurat::FindNeighbors
  # } else {
  #   fun <- scexpr::FindNeighbors2
  # }


  if (mc.cores>1 && Seurat::getThreads(verbose = F) > 1) {
    message("setting seurat threads to 1 to avoid error: Seurat::setThreads(1).")
    Seurat::setThreads(1)
  }

  if (methods::is(obj, "Seurat")) {
    if (!red %in% names(obj@reductions)) {
      stop(sprintf("Reduction '%s' was not found in obj.", red), call. = FALSE)
    }
    available_npcs <- ncol(obj@reductions[[red]]@cell.embeddings)
  } else {
    available_npcs <- ncol(obj)
  }

  requested_npcs <- unique(unlist(npcs, use.names = FALSE))
  missing_npcs <- setdiff(requested_npcs, seq_len(available_npcs))

  if (length(missing_npcs) > 0L) {
    stop(
      sprintf(
        "Requested dimensions are unavailable: %s. %s has %d columns.",
        paste(missing_npcs, collapse = ", "),
        if (methods::is(obj, "Seurat")) sprintf("Reduction '%s'", red) else "obj",
        available_npcs
      ),
      call. = FALSE
    )
  }


  worker_budget <- min(mc.cores, parallelly::availableCores(omit = 1L))
  outer_workers <- min(length(npcs), worker_budget) # even with =10 memory pressure was very acceptable at 11600 cells
  inner_workers <- if (length(npcs) == 1L) worker_budget else 1L

  cl <- parallel::mclapply(npcs, function(y) {

    if (methods::is(obj, "Seurat")) {
      object <- obj@reductions[[red]]@cell.embeddings[,y, drop=F]
    } else {
      object <- obj[,y, drop=F]
      if (is.null(rownames(object))) {
        message("adding rownames")
        rownames(object) <- seq(1, nrow(object))
      }
    }

    nn_list <- Gmisc::fastDoCall(fun, args = c(list(object = object,
                                                    verbose = verbose),
                                               FindNeighbors_args))

    if (methods::is(obj, "Seurat")) {
      names(nn_list[["graphs"]]) <- paste0(red, "_", c("nn", "snn"), paste0(min(y), ".", max(y))) # norm, "_",
      obj@graphs <- nn_list[["graphs"]]
      obj@misc[["nn.ranked"]] <- nn_list[["nn.ranked"]]
    }

    # message("set Seurat::setThreads(1). parallel processing of clustering with Seurat::setThreads > 1 caused errors.")
    cl <- parallel::mclapply(X = FindClusters_args[["resolution"]],
                             snn = nn_list[["graphs"]][[2]],
                             args = FindClusters_args,
                             FUN = function(x, snn, args) {
                               args$resolution <- x
                               Gmisc::fastDoCall(Seurat::FindClusters,
                                                 args = c(list(object = snn,
                                                               verbose = F),
                                                          args))
                             }, mc.cores = inner_workers)

    cl <- dplyr::bind_cols(cl)
    cl <- pad_default_cluster_numbers(cl)
    names(cl) <- paste0(names(nn_list[["graphs"]])[2], "_", gsub("res\\.", "res_", names(cl)))
    names(cl) <- sub("(res_[1-9])$", "\\1.0", names(cl))
    return(cl)
  }, mc.cores = outer_workers)

  cl <- dplyr::bind_cols(cl)

  if (methods::is(obj, "Seurat")) {
    obj <- Seurat::AddMetaData(obj, cl)
    return(obj)
  } else {
    return(cl)
  }
}

pad_default_cluster_numbers <- function(x, minlen = 2) {

  padlen <- max(minlen, max(nchar(as.character(unname(unlist(x))))))
  x <- x |>
    dplyr::mutate(dplyr::across(dplyr::everything(), as.character)) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), as.numeric)) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~.x+1)) |>
    dplyr::mutate(dplyr::across(dplyr::everything(), ~brathering::pad_num_in_str(x = .x, len = padlen)))
  return(x)

}


make_equal_feature_order <-  function(x) {
  # x: list of vectors
  feats <- purrr::map(x, rownames)
  lens <- purrr::map_dbl(feats, length)
  if (length(unique(lens)) > 1) {
    # different features
    common_feats <- purrr::reduce(feats, intersect)
    message("different features across input samples. reducing to common: n = ", length(common_feats))
    message("original: ")
    print(lens)
    message("check new global variable: feature_overlap_df")

    featsdf <- purrr::map(names(feats), function(x) data.frame(x = feats[[x]], y = feats[[x]]))
    featsdf <- purrr::reduce(featsdf, dplyr::full_join, by = "x")
    names(featsdf)[-1] <- names(feats)
    feature_overlap_df <<- featsdf

  } else {
    # same lens but also same order?
    if (!all(purrr::map_lgl(feats, ~all(.x == feats[[1]])))) {
      message("different features order across input samples. will equalize order of features.")
    }
    common_feats <- feats[[1]]
  }

  x <- purrr::map(x, ~.x[common_feats,])
  return(x)
}

pkg_checks <- function() {
  scexpr:::.ensure_package("colrr")
}
