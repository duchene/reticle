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
#' @param class_model A trained classification model. Can be a single
#'   \code{randomForest} object, or a list with \code{$tier1},
#'   \code{$tier2a}, \code{$tier2b} for two-tier classification.
#' @param n_sites Total number of alignment sites (columns). Used to
#'   compute the \code{log10_total_sites} feature expected by models
#'   trained with alignment-length variation. If \code{NULL}, the feature
#'   is omitted (backward-compatible with older models).
#' @param D_hamming Optional Hamming distance matrix (same taxa as \code{D}).
#'   When provided and the model expects it, the ratio
#'   \code{hamming / primary_distance} is computed per quartet as the
#'   \code{hamming_logdet_ratio} feature.
#' @param window_id An identifier for the genomic window (default 1).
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
                              D_hamming = NULL,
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

  # detect whether model expects hamming_logdet_ratio
  use_ratio <- !is.null(D_hamming) && model_expects_feature(class_model,
                                                             "hamming_logdet_ratio")

  # discover RF class labels using a dummy prediction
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
  if (use_ratio) {
    dummy_feat$hamming_logdet_ratio <- 0.8
  }
  rf_classes <- colnames(predict_model(class_model, dummy_feat))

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

    # compute hamming/logdet ratio for this quartet if applicable
    ratio_val <- NA_real_
    if (use_ratio) {
      D4_ham <- D_hamming[q, q, drop = FALSE]
      ham_mean <- mean(D4_ham[upper.tri(D4_ham)])
      d_mean   <- mean(D4[upper.tri(D4)])
      if (is.finite(ham_mean) && is.finite(d_mean) && d_mean > 0) {
        ratio_val <- ham_mean / d_mean
      }
    }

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
      if (use_ratio) {
        row_data$hamming_logdet_ratio <- ratio_val
      }

      k <- k + 1
      results_list[[k]] <- row_data
      next
    }

    # non-tree-like: classify with model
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
    if (use_ratio) {
      feat$hamming_logdet_ratio <- ratio_val
    }

    pred <- predict_model(class_model, feat)
    scen  <- colnames(pred)
    class <- scen[which.max(pred[1, ])]

    prob_cols <- as.list(as.numeric(pred[1, ]))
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
    if (use_ratio) {
      row_data$hamming_logdet_ratio <- ratio_val
    }

    # two-tier metadata
    if (is.list(class_model) && !is.null(class_model$tier1)) {
      row_data$tier1_prediction <- attr(pred, "tier1_prediction")
      row_data$tier1_prob_reticulate <- attr(pred, "tier1_prob_reticulate")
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

# ---------- internal: model helpers ---------

# Check if a model (single RF or two-tier list) expects a given feature
model_expects_feature <- function(model, feature_name) {
  if (is.list(model) && !is.null(model$tier1)) {
    return(feature_name %in% rownames(model$tier1$importance))
  }
  if (inherits(model, "randomForest")) {
    return(feature_name %in% rownames(model$importance))
  }
  FALSE
}

# Unified predict: handles single RF or two-tier model list
# Returns a probability matrix with class columns, like predict(rf, type="prob")
# For two-tier: attaches tier1 info as attributes
predict_model <- function(model, feat) {
  if (is.list(model) && !is.null(model$tier1)) {
    # Two-tier classification
    p1 <- predict(model$tier1, newdata = feat, type = "prob")
    tier1_class <- colnames(p1)[which.max(p1[1, ])]
    tier1_prob_ret <- as.numeric(p1[1, "reticulate"])

    if (tier1_class == "reticulate") {
      p2 <- predict(model$tier2a, newdata = feat, type = "prob")
    } else {
      p2 <- predict(model$tier2b, newdata = feat, type = "prob")
    }

    # Get all class names from model objects (no redundant prediction)
    all_classes <- unique(c(levels(model$tier2a$y), levels(model$tier2b$y)))
    combined <- matrix(0, nrow = 1, ncol = length(all_classes))
    colnames(combined) <- all_classes
    for (cl in colnames(p2)) {
      combined[1, cl] <- as.numeric(p2[1, cl])
    }

    attr(combined, "tier1_prediction") <- tier1_class
    attr(combined, "tier1_prob_reticulate") <- tier1_prob_ret
    return(combined)
  }

  # Single RF model
  predict(model, newdata = feat, type = "prob")
}

# ---------- internal: deterministic quartet cover ---------

cover4 <- function(x) {
  n <- length(x)
  if (n < 4) stop("Need at least 4 taxa for quartets.")

  if (n <= 15) {
    # Exhaustive: enumerate all choose(n,4) quartets (max 1365)
    idx <- combn(n, 4)
    out <- matrix(NA_character_, nrow = ncol(idx), ncol = 4)
    for (j in seq_len(ncol(idx))) {
      out[j, ] <- x[idx[, j]]
    }
    return(out)
  }

  # Deterministic greedy pair-covering for n > 15
  # All pairs in lexicographic order
  all_pairs <- combn(n, 2)
  n_pairs <- ncol(all_pairs)
  covered <- rep(FALSE, n_pairs)

  # Build a lookup: pair (i,j) -> index in all_pairs
  pair_key <- function(i, j) {
    paste(min(i, j), max(i, j), sep = "-")
  }
  pair_map <- new.env(hash = TRUE, parent = emptyenv())
  for (k in seq_len(n_pairs)) {
    assign(pair_key(all_pairs[1, k], all_pairs[2, k]), k, envir = pair_map)
  }

  get_pair_idx <- function(i, j) {
    get(pair_key(i, j), envir = pair_map)
  }

  sets <- list()

  for (p in seq_len(n_pairs)) {
    if (covered[p]) next

    i <- all_pairs[1, p]
    j <- all_pairs[2, p]

    # Find best (k, l) to maximise new pair coverage
    others <- setdiff(seq_len(n), c(i, j))
    best_new <- -1L
    best_k <- others[1]
    best_l <- others[2]

    other_pairs <- combn(others, 2)
    for (cp in seq_len(ncol(other_pairs))) {
      k <- other_pairs[1, cp]
      l <- other_pairs[2, cp]
      # Count how many of the 5 remaining pairs {i,k},{i,l},{j,k},{j,l},{k,l}
      # are not yet covered
      idxs <- c(get_pair_idx(i, k), get_pair_idx(i, l),
                get_pair_idx(j, k), get_pair_idx(j, l),
                get_pair_idx(k, l))
      new_count <- sum(!covered[idxs])
      if (new_count > best_new) {
        best_new <- new_count
        best_k <- k
        best_l <- l
      }
    }

    s <- sort(c(i, j, best_k, best_l))
    sets[[length(sets) + 1L]] <- x[s]

    # Mark all 6 pairs in this quartet as covered
    q_pairs <- combn(s, 2)
    for (qp in seq_len(ncol(q_pairs))) {
      covered[get_pair_idx(q_pairs[1, qp], q_pairs[2, qp])] <- TRUE
    }
  }

  do.call(rbind, sets)
}
