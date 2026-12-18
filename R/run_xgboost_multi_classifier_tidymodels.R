#' Train a classifier with tidymodels
#'
#' Works with XGBoost 3.X.X.X
#' Split the data into training and test sets, tune by resampled accuracy, and
#' evaluate the fitted workflow on the test, training, and full data sets.
#' Preprocessing is estimated separately in each training fold.
#' For binary ROC AUC, the second factor level is the event. Multiclass ROC
#' AUC uses the Hand-Till estimator. The fitted workflow uses aliases for
#' empty class labels and the reserved label `"class"`. `label$model_levels`
#' maps the original labels to the workflow levels.
#'
#' @param df A data frame with class labels in the first column and numeric
#'   predictors in the remaining columns.
#' @param split Fraction of observations reserved for training.
#' @param preprocess Recipe steps selected from `"center"`, `"scale"`,
#'   `"nzv"` (near-zero variance), `"zv"` (zero variance), and `"corr"`
#'   (correlation filtering). Use `NULL` to skip preprocessing, or supply a
#'   function that takes and returns a recipe.
#' @param train_iter Number of folds or bootstrap samples, as applicable.
#' @param method_model Modeling engine. `"xgbTree"` uses xgboost, `"rf"`
#'   uses randomForest, and `"glmnet"` fits regularized logistic regression.
#' @param method_train Resampling method. Use `"none"` to fit once or
#'   `"boot632"` to select by the .632 bootstrap estimate of accuracy.
#' @param train_search Use `"grid"` to try every supplied row or generate a
#'   space-filling grid. Use `"random"` to randomly generate or sample rows.
#' @param train_repeat Number of repeats for `"repeatedcv"`.
#' @param tuneGrid Data frame of tuning candidates. Accepts tidymodels column
#'   names and the original caret names for xgboost and glmnet. Omitted columns
#'   use model defaults. With `method_train = "none"`, supply at most one row.
#'   For xgboost, `mtry` and `colsample_bytree` are proportions by default.
#' @param tuneLength Number of candidates to generate or to sample from a
#'   supplied grid during random search.
#' @param seed Random seed for splitting, tuning, and fitting.
#' @param ... Named arguments passed to the modeling engine. For `"rf"`,
#'   `ntree` is also accepted as the fixed number of trees.
#' @param mc.cores
#'
#' @returns A list with the fitted workflow (`trainobj`), feature correlations
#'   and XGBoost feature importance, confusion matrices from yardstick, and
#'   accuracy, macro precision, macro recall, macro F1, and ROC AUC for each
#'   data set. The list also contains full-data labels, misclassified row
#'   indices, the training row indices, tuning results, selected parameters,
#'   and the seed. For bootstrap .632, `best_params` reflects the weighted
#'   accuracy and `tuning` contains the individual bootstrap results.
#' @export
#'
#' @examples
#' \dontrun{
#' # If all(rlang::is_installed(c("parsnip", "recipes", "rsample", "workflows", "tune", "yardstick", "dials", "xgboost")))
#' data <- iris[c("Species", "Sepal.Length", "Petal.Length")]
#' result <- run_xgboost_multi_classifier_tidymodels(
#'   data,
#'   preprocess = NULL,
#'   method_train = "none",
#'   tuneGrid = data.frame(trees = 30),
#'   seed = 42
#' )
#' result$metrics$test
#'
#' data <- datasets::iris[c(
#'   "Species", "Sepal.Length", "Sepal.Width", "Petal.Length", "Petal.Width"
#' )]
#'
#' grid <- expand.grid(
#'   trees = c(100L, 250L),
#'   tree_depth = c(2L, 5L),
#'   learn_rate = c(0.05, 0.15)
#' )
#'
#' result <- run_xgboost_multi_classifier(
#'   data,
#'   method_train = "repeatedcv",
#'   train_iter = 3L,
#'   train_repeat = 2L,
#'   tuneGrid = grid,
#'   seed = 42L
#' )
#'
#' tune::show_best(result$tuning, metric = "accuracy", n = 3L)
#' result$metrics$test[c("accuracy", "auc")]
#' }
run_xgboost_multi_classifier_tidymodels <- function(
    df,
    split = 0.7,
    preprocess = c("center", "scale", "nzv", "corr"),
    train_iter = 3,
    method_model = c("xgbTree", "rf", "glmnet"),
    method_train = c("cv", "groupcv", "repeatedcv", "boot", "boot632", "LOOCV", "none"),
    train_search = c("grid", "random"),
    train_repeat = 1,
    tuneGrid = NULL,
    tuneLength = 3,
    seed = sample.int(.Machine$integer.max, 1),
    mc.cores = 1,
    groupcv_group = NULL,
    ...) {


  method_model <- match.arg(method_model)
  method_train <- match.arg(method_train)
  train_search <- match.arg(train_search)
  engine <- switch(method_model, xgbTree = "xgboost", rf = "randomForest", glmnet = "glmnet")

  packages <- c("parsnip", "recipes", "rsample", "workflows", "tune", "yardstick", "dials", engine)
  missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_packages)) {
    stop("Install the required R packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
  }
  if (utils::packageVersion("parsnip") < "1.4.1") {
    stop("Update parsnip to version 1.4.1 or later.", call. = FALSE)
  }

  if (!is.data.frame(df) || ncol(df) < 2L || nrow(df) < 2L) {
    stop("df must be a data frame with an outcome, numeric predictors, and at least two rows.",
         call. = FALSE)
  }
  if (anyNA(names(df)) || any(!nzchar(names(df))) || anyDuplicated(names(df))) {
    stop("df must have unique, nonempty column names.", call. = FALSE)
  }
  # if (!all(vapply(df[-1L], is.numeric, logical(1)))) {
  #   stop("All columns of df except the first must be numeric.", call. = FALSE)
  # }
  if (anyNA(df[[1L]])) {
    stop("The first column of df must have a class label in every row.", call. = FALSE)
  }
  df[[1L]] <- factor(df[[1L]])
  truth <- df[[1L]]
  class_levels <- levels(truth)
  if (length(class_levels) < 2L) {
    stop("The first column of df must contain at least two classes.", call. = FALSE)
  }
  model_levels <- class_levels
  reserved <- class_levels %in% c("", "class")
  if (any(reserved)) {
    aliases <- make.unique(c(class_levels, rep("class_label", sum(reserved))))
    model_levels[reserved] <- aliases[-seq_along(class_levels)]
    levels(df[[1L]]) <- model_levels
  }
  if (length(split) != 1L || !is.numeric(split) || !is.finite(split) ||
      split <= 0 || split >= 1) {
    stop("split must be a number between zero and one.", call. = FALSE)
  }

  set.seed(seed)
  outcome_name <- names(df)[[1L]]
  if (outcome_name %in% c(".pred_class", ".row")) {
    # Tune uses these column names when it collects resample predictions.
    available_names <- make.unique(c(names(df), "outcome"))
    outcome_name <- available_names[[length(available_names)]]
    names(df)[[1L]] <- outcome_name
  }

  data_split <- if (!is.null(groupcv_group)) {
    rsample::group_initial_split(
      df,
      group = !!rlang::sym(groupcv_group),
      prop = split,
      strata = dplyr::all_of(outcome_name)
    )
  } else {
    rsample::initial_split(
      df,
      prop = split,
      strata = dplyr::all_of(outcome_name)
    )
  }

  train_index <- as.integer(data_split)
  test_index <- as.integer(data_split, data = "assessment")
  train_data <- rsample::training(data_split)
  missing_classes <- setdiff(class_levels, unique(truth[train_index]))
  if (length(missing_classes)) {
    stop("The training split is missing these classes: ",
         paste(missing_classes, collapse = ", "),
         ". Increase split or supply more rows for those classes.", call. = FALSE)
  }
  if (!length(test_index)) {
    stop("The test split is empty. Decrease split or supply more rows.", call. = FALSE)
  }

  recipe <- .tidymodels_classifier_recipe(train_data, preprocess, groupcv_group)
  grid <- .tidymodels_classifier_grid(tuneGrid, method_model)
  if (method_train == "none" && !is.null(grid) && nrow(grid) != 1L) {
    stop("Supply one row in tuneGrid when method_train is 'none'.", call. = FALSE)
  }
  if (method_train != "none" && (is.null(grid) || train_search == "random")) {
    if (length(tuneLength) != 1L || !is.numeric(tuneLength) || !is.finite(tuneLength) ||
        tuneLength < 1 || tuneLength != floor(tuneLength)) {
      stop("tuneLength must be a positive integer.", call. = FALSE)
    }
    if (is.null(grid)) {
      grid <- .tidymodels_classifier_candidates(method_model, ncol(df) - 1L, train_search, tuneLength)
    } else {
      grid <- grid[sample.int(nrow(grid), min(nrow(grid), tuneLength)), , drop = FALSE]
    }
  }

  model <- .tidymodels_classifier_spec(
    method_model, engine, length(class_levels), names(grid), rlang::list2(...)
  )
  workflow <- workflows::workflow() |>
    workflows::add_recipe(recipe) |>
    workflows::add_model(model)

  tuning <- best_params <- NULL
  if (method_train == "none") {
    if (!is.null(grid)) {
      best_params <- tibble::as_tibble(grid)
    }
  } else {
    resamples <- switch(
      method_train,
      cv = rsample::vfold_cv(train_data, v = train_iter, strata = dplyr::all_of(outcome_name)),
      repeatedcv = rsample::vfold_cv(
        train_data, v = train_iter, repeats = train_repeat, strata = dplyr::all_of(outcome_name)
      ),
      groupcv = rsample::group_vfold_cv(
        train_data,
        v = train_iter,
        group = !!rlang::sym(groupcv_group)
        #strata = dplyr::all_of(outcome_name) # optional
      ),
      boot = ,
      boot632 = rsample::bootstraps(
        train_data, times = train_iter, strata = dplyr::all_of(outcome_name),
        apparent = method_train == "boot632"
      ),
      LOOCV = {
        # Accuracy can be evaluated on a one-row assessment set.
        loo <- rsample::loo_cv(train_data)
        rsample::manual_rset(loo$splits, loo$id)
      }
    )

    future::plan(future::multisession, workers = mc.cores)

    tuning <- tune::tune_grid(
      workflow,
      resamples = resamples,
      grid = grid,
      metrics = yardstick::metric_set(yardstick::accuracy),
      control = tune::control_grid(
        allow_par = TRUE,
        parallel_over = "resamples")
    )

    future::plan(future::sequential)

    best_params <- if (method_train == "boot632") {
      .tidymodels_classifier_best_boot632(tuning, names(grid))
    } else {
      tune::select_best(tuning, metric = "accuracy")
    }
  }
  if (!is.null(best_params)) {
    workflow <- tune::finalize_workflow(workflow, best_params)
  }

  fitted <- parsnip::fit(workflow, data = train_data)
  predictors <- df[-1L]
  pred_class <- stats::predict(fitted, new_data = predictors)$.pred_class
  pred_class <- factor(class_levels[match(pred_class, model_levels)], levels = class_levels)
  pred_prob <- stats::predict(fitted, new_data = predictors, type = "prob")
  pred_prob <- pred_prob[, paste0(".pred_", model_levels), drop = FALSE]

  row_sets <- list(test = test_index, train = train_index, full = seq_len(nrow(df)))
  scores <- lapply(row_sets, function(rows) {
    .tidymodels_classifier_scores(truth[rows], pred_class[rows], pred_prob[rows, , drop = FALSE])
  })

  cor_predictors <- predictors[
    , setdiff(names(predictors), groupcv_group),
    drop = FALSE]
  feat_cor_mat <- stats::cor(as.matrix(cor_predictors))

  cor_feat <- as.data.frame(as.table(feat_cor_mat), responseName = "value", stringsAsFactors = FALSE)
  names(cor_feat) <- c("rname", "cname", "value")
  keep <- !is.na(cor_feat$value) & cor_feat$rname != cor_feat$cname & cor_feat$value >= 0.9
  cor_feat <- cor_feat[keep, c("cname", "rname", "value")]

  feat_imp <- NULL
  if (method_model == "xgbTree") {
    booster <- workflows::extract_fit_engine(fitted)
    feature_names <- colnames(workflows::extract_mold(fitted)$predictors)
    # Keep a single feature name as an array for XGBoost's importance API.
    feat_imp <- as.data.frame(xgboost::xgb.importance(model = booster, feature_names = I(feature_names)))
  }

  list(
    trainobj = fitted,
    feat_cor_mat = feat_cor_mat,
    cor_feat = cor_feat,
    feat_imp = feat_imp,
    confmat = lapply(scores, `[[`, "confmat"),
    metrics = lapply(scores, `[[`, "metrics"),
    label = list(
      truth_full = truth,
      pred_full = pred_class,
      mis = which(pred_class != truth),
      train_index = train_index,
      model_levels = stats::setNames(model_levels, class_levels)
    ),
    seed = seed,
    tuning = tuning,
    best_params = best_params
  )
}

.tidymodels_classifier_recipe <- function(data, preprocess, groupcv_group) {
  recipe <- recipes::recipe(
    data,
    roles = c("outcome", rep("predictor", ncol(data) - 1L))
  )

  if (!is.null(groupcv_group)) {
    recipe <- recipes::update_role(
      recipe,
      dplyr::all_of(groupcv_group),
      new_role = "ID"
    )
  }

  if (is.function(preprocess)) {
    recipe <- preprocess(recipe)
    if (!inherits(recipe, "recipe")) {
      stop("The preprocess function must return a recipe.", call. = FALSE)
    }
    return(recipe)
  }

  supported <- c("zv", "nzv", "corr", "center", "scale")
  if (!is.null(preprocess) && (!is.character(preprocess) || !all(preprocess %in% supported))) {
    stop("preprocess must be NULL, a recipe function, or a selection of: ",
         paste(supported, collapse = ", "), call. = FALSE)
  }
  if ("zv" %in% preprocess) {
    recipe <- recipes::step_zv(recipe, recipes::all_numeric_predictors())
  }
  if ("nzv" %in% preprocess) {
    recipe <- recipes::step_nzv(recipe, recipes::all_numeric_predictors())
  }
  if ("corr" %in% preprocess) {
    recipe <- recipes::step_corr(recipe, recipes::all_numeric_predictors())
  }
  if ("center" %in% preprocess) {
    recipe <- recipes::step_center(recipe, recipes::all_numeric_predictors())
  }
  if ("scale" %in% preprocess) {
    recipe <- recipes::step_scale(recipe, recipes::all_numeric_predictors())
  }
  recipe
}

.tidymodels_classifier_grid <- function(grid, method_model) {
  if (is.null(grid)) {
    return(NULL)
  }
  if (!is.data.frame(grid) || !nrow(grid) || !ncol(grid) ||
      !all(vapply(grid, function(x) is.numeric(x) && all(is.finite(x)), logical(1)))) {
    stop("tuneGrid must be a nonempty data frame of finite numeric values.", call. = FALSE)
  }

  aliases <- switch(
    method_model,
    xgbTree = c(nrounds = "trees", max_depth = "tree_depth", eta = "learn_rate",
                gamma = "loss_reduction", subsample = "sample_size", min_child_weight = "min_n"),
    rf = c(ntree = "trees", nodesize = "min_n"),
    glmnet = c(alpha = "mixture", lambda = "penalty")
  )
  name_matches <- names(grid) %in% names(aliases)
  names(grid)[name_matches] <- unname(aliases[names(grid)[name_matches]])
  if (anyDuplicated(names(grid))) {
    stop("tuneGrid contains more than one column for the same parameter.", call. = FALSE)
  }

  supported <- switch(
    method_model,
    xgbTree = c(unname(aliases), "colsample_bytree", "mtry", "stop_iter"),
    rf = c("mtry", "trees", "min_n"),
    glmnet = unname(aliases)
  )
  unknown <- setdiff(names(grid), supported)
  if (length(unknown)) {
    stop("Unrecognized tuneGrid columns: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  unique(grid)
}

.tidymodels_classifier_candidates <- function(method_model, predictors, search, size) {
  parameters <- switch(
    method_model,
    xgbTree = list(
      trees = dials::trees(c(100L, 500L)),
      tree_depth = dials::tree_depth(c(2L, 9L)),
      learn_rate = dials::learn_rate(c(-2, -0.5)),
      loss_reduction = dials::loss_reduction(c(0, 5), trans = NULL),
      sample_size = dials::sample_prop(c(0.5, 1)),
      min_n = dials::min_n(c(1L, 10L)),
      colsample_bytree = dials::sample_prop(c(0.5, 1))
    ),
    rf = list(mtry = dials::mtry(c(1L, predictors))),
    glmnet = list(penalty = dials::penalty(c(-4, -0.5)), mixture = dials::mixture())
  )
  parameters <- dials::parameters(parameters)
  if (search == "random") {
    dials::grid_random(parameters, size = size)
  } else {
    dials::grid_space_filling(parameters, size = size)
  }
}

.tidymodels_classifier_spec <- function(method_model, engine, n_classes, parameters, engine_args) {
  model_function <- switch(
    method_model,
    xgbTree = parsnip::boost_tree,
    rf = parsnip::rand_forest,
    glmnet = if (n_classes == 2L) parsnip::logistic_reg else parsnip::multinom_reg
  )
  args <- list()
  if (method_model == "glmnet") {
    args$penalty <- 0.01
  }
  if (method_model == "rf" && !is.null(engine_args$ntree)) {
    if ("trees" %in% parameters) {
      stop("Supply ntree or tune trees, but do not supply both.", call. = FALSE)
    }
    args$trees <- engine_args$ntree
    engine_args$ntree <- NULL
  }
  if (method_model == "xgbTree") {
    if ("colsample_bytree" %in% parameters) {
      if ("colsample_bytree" %in% names(engine_args)) {
        stop("Set colsample_bytree either in tuneGrid or through the engine arguments.", call. = FALSE)
      }
      engine_args$colsample_bytree <- tune::tune()
    }
    if (is.null(engine_args$counts)) {
      engine_args$counts <- FALSE
    }
  }
  model_parameters <- setdiff(parameters, "colsample_bytree")
  args[model_parameters] <- lapply(model_parameters, function(parameter) tune::tune())
  model <- rlang::inject(model_function(!!!args)) |> parsnip::set_mode("classification")
  rlang::inject(parsnip::set_engine(model, engine, !!!engine_args))
}

.tidymodels_classifier_best_boot632 <- function(tuning, parameters) {
  metrics <- tune::collect_metrics(tuning, summarize = FALSE)
  is_apparent <- metrics$id == "Apparent"
  apparent <- metrics[is_apparent, ]
  out_of_bag <- split(metrics$.estimate[!is_apparent], metrics$.config[!is_apparent])
  accuracy_oob <- vapply(out_of_bag, mean, numeric(1), na.rm = TRUE)
  apparent_weight <- exp(-1)
  accuracy <- apparent_weight * apparent$.estimate +
    (1 - apparent_weight) * accuracy_oob[apparent$.config]
  best <- which.max(accuracy)
  if (!length(best)) {
    stop("No tuning candidate has a valid .632 bootstrap accuracy.", call. = FALSE)
  }
  apparent[best, c(parameters, ".config"), drop = FALSE]
}

.tidymodels_classifier_scores <- function(truth, estimate, probabilities) {
  confusion <- yardstick::conf_mat(data.frame(truth, estimate), truth, estimate)
  counts <- confusion$table
  correct <- diag(counts)
  predicted <- rowSums(counts)
  observed <- colSums(counts)
  by_class <- data.frame(
    Precision = ifelse(predicted > 0, correct / predicted, NA_real_),
    Recall = ifelse(observed > 0, correct / observed, NA_real_),
    F1 = ifelse(predicted + observed > 0, 2 * correct / (predicted + observed), NA_real_)
  )

  auc <- NA_real_
  if (length(unique(truth)) > 1L) {
    auc <- if (nlevels(truth) == 2L) {
      yardstick::roc_auc_vec(truth, probabilities[[2L]], event_level = "second")
    } else {
      auc_truth <- factor(as.integer(truth), levels = seq_len(nlevels(truth)))
      yardstick::roc_auc_vec(auc_truth, as.matrix(probabilities), estimator = "hand_till")
    }
  }

  list(
    confmat = confusion,
    metrics = list(
      accuracy = yardstick::accuracy_vec(truth, estimate),
      precision_macro = mean(by_class$Precision, na.rm = TRUE),
      recall_macro = mean(by_class$Recall, na.rm = TRUE),
      f1_macro = mean(by_class$F1, na.rm = TRUE),
      auc = auc,
      by_class = by_class
    )
  )
}

