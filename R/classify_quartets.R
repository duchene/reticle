#' Classify quartets for a distance matrix using a trained classifier
#'
#' Samples quartets of taxa from a distance matrix (using a pair-covering
#' design), computes quartet geometry statistics, and classifies each
#' quartet into one of the evolutionary process categories using the
#' supplied classification model. Quartets with near-perfect tree-like
#' geometry are assigned the \code{"tree_like"} label directly.
#'
#' @param D A symmetric distance matrix with row and column names (taxon
#'   labels). Must have at least 4 taxa.
#' @param class_model A trained classification model that supports
#'   \code{predict(object, newdata, type = "prob")} (e.g. randomForest,
#'   or an xgboost wrapper with the same interface).
#' @param window_id An identifier for the genomic window (default 1).
#' @param n_sites Total number of alignment sites (columns). Used to
#'   compute the \code{log10_total_sites} feature expected by models
#'   trained with alignment-length variation. If \code{NULL}, the feature
#'   is omitted (backward-compatible with older models).
#' @param Q_tree Threshold on Q below which a quartet is considered
#'   tree-like (default 1e-4).
#' @param g_tree Threshold on g (gap) below which a quartet is considered
#'   tree-like (default 0.01).
#' @param r_tree Threshold on r (range) below which a quartet is considered
#'   tree-like (default 0.02).
#'
#' @return A \code{data.frame} with one row per classified quartet,
#'   containing quartet composition, statistics, predicted scenario,
#'   and per-scenario probabilities.
#'
#' @export
classify_quartets <- function(D, class_model, n_sites = NULL,
                              window_id = 1,
                              Q_tree = 1e-4, g_tree = 0.01,
                              r_tree = 0.02) {
  if (is.null(rownames(D)) || is.null(colnames(D))) {
    stop("Distance matrix must have rownames and colnames (taxon labels).")
  }
  if (!all(rownames(D) == colnames(D))) {
    stop("Row and column names of D must match and be in the same order.")
  }

  taxa <- rownames(D)
  if (length(taxa) < 4) stop("Need at least 4 taxa.")

  quartet_mat <- cover4(taxa)
  eps <- 1e-8
  results_list <- vector("list", nrow(quartet_mat))
  k <- 0

  # compute log10_total_sites if n_sites provided
  log10_total_sites <- if (!is.null(n_sites)) log10(n_sites) else NULL

  # discover RF class labels
  dummy_feat <- data.frame(
    log10_delta_over_Q = 0,
    mean_pairwise_raw  = 0.6,
    delta              = 0.1,
    log10_Q            = -4,
    g                  = 0.01,
    r                  = 0.05,
    mean_sum_norm      = 2
  )
  if (!is.null(log10_total_sites)) {
    dummy_feat$log10_total_sites <- log10_total_sites
  }
  rf_classes <- colnames(predict(class_model, newdata = dummy_feat,
                                  type = "prob"))

  for (i in seq_len(nrow(quartet_mat))) {
    q <- quartet_mat[i, ]
    D4 <- D[q, q, drop = FALSE]

    stats_vec <- quartet_stats(D4, normalize_for_Q = TRUE)
    if (all(is.na(stats_vec))) next

    delta_val         <- as.numeric(stats_vec["delta"])
    Q_val             <- as.numeric(stats_vec["Q"])
    mean_pairwise_raw <- as.numeric(stats_vec["mean_pairwise_raw"])
    g_val             <- as.numeric(stats_vec["g"])
    r_val             <- as.numeric(stats_vec["r"])
    mean_sum_norm     <- as.numeric(stats_vec["mean_sum_norm"])

    if (!all(is.finite(c(delta_val, Q_val, mean_pairwise_raw,
                         g_val, r_val, mean_sum_norm)))) next
    if (Q_val < 0) next

    # tree-like quartets
    if (Q_val < Q_tree && g_val < g_tree && r_val < r_tree) {
      log10_Q            <- log10(Q_val + eps)
      log10_delta_over_Q <- log10((delta_val + eps) / (Q_val + eps))

      prob_other <- as.list(rep(0, length(rf_classes)))
      names(prob_other) <- paste0("prob_", rf_classes)

      row_data <- data.frame(
        window   = window_id,
        quartet  = i,
        taxon1 = q[1], taxon2 = q[2], taxon3 = q[3], taxon4 = q[4],
        delta  = delta_val, Q = Q_val,
        mean_pairwise_raw  = mean_pairwise_raw,
        log10_Q            = log10_Q,
        log10_delta_over_Q = log10_delta_over_Q,
        g = g_val, r = r_val, mean_sum_norm = mean_sum_norm,
        predicted_scenario = "tree_like",
        prob_tree_like     = 1,
        prob_other,
        stringsAsFactors = FALSE
      )
      if (!is.null(log10_total_sites)) {
        row_data$log10_total_sites <- log10_total_sites
      }

      k <- k + 1
      results_list[[k]] <- row_data
      next
    }

    # non-tree-like: classify with RF
    log10_Q            <- log10(Q_val + eps)
    log10_delta_over_Q <- log10(delta_val / (Q_val + eps))
    if (!all(is.finite(c(log10_Q, log10_delta_over_Q)))) next

    feat <- data.frame(
      log10_delta_over_Q = log10_delta_over_Q,
      mean_pairwise_raw  = mean_pairwise_raw,
      delta              = delta_val,
      log10_Q            = log10_Q,
      g                  = g_val,
      r                  = r_val,
      mean_sum_norm      = mean_sum_norm
    )
    if (!is.null(log10_total_sites)) {
      feat$log10_total_sites <- log10_total_sites
    }

    prob  <- predict(class_model, newdata = feat, type = "prob")
    scen  <- colnames(prob)
    class <- scen[which.max(prob[1, ])]

    prob_cols <- as.list(as.numeric(prob[1, ]))
    names(prob_cols) <- paste0("prob_", scen)

    row_data <- data.frame(
      window   = window_id,
      quartet  = i,
      taxon1 = q[1], taxon2 = q[2], taxon3 = q[3], taxon4 = q[4],
      delta  = delta_val, Q = Q_val,
      mean_pairwise_raw  = mean_pairwise_raw,
      log10_Q            = log10_Q,
      log10_delta_over_Q = log10_delta_over_Q,
      g = g_val, r = r_val, mean_sum_norm = mean_sum_norm,
      predicted_scenario = class,
      prob_tree_like     = 0,
      prob_cols,
      stringsAsFactors = FALSE
    )
    if (!is.null(log10_total_sites)) {
      row_data$log10_total_sites <- log10_total_sites
    }

    k <- k + 1
    results_list[[k]] <- row_data
  }

  if (k == 0) {
    warning("No usable quartets (all produced non-finite features).")
    return(NULL)
  }

  do.call(rbind, results_list[1:k])
}

# ---------- internal: quartet cover ---------

cover4 <- function(x) {
  n <- length(x)
  if (n < 4) stop("Need at least 4 taxa for quartets.")

  ps  <- combn(n, 2)
  lab <- apply(ps, 2, paste, collapse = "-")
  seen <- rep(FALSE, length(lab))
  sets <- list()

  while (any(!seen)) {
    s <- sort(sample(n, 4))
    sets[[length(sets) + 1L]] <- x[s]
    p <- combn(s, 2)
    seen[match(apply(p, 2, paste, collapse = "-"), lab)] <- TRUE
  }
  do.call(rbind, sets)
}
