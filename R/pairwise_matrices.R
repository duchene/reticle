#' Build pairwise conflict and process-attribution matrices
#'
#' Aggregates quartet-level classifications into taxon-pair summaries:
#' a conflict matrix (mean conflict per pair), per-process probability
#' matrices, a dominant-process label matrix, and total conflict per taxon.
#'
#' @param quartet_df A \code{data.frame} as returned by
#'   \code{\link{classify_quartets}}.
#' @param conflict_stat Which statistic to use as the conflict measure;
#'   one of \code{"Q"}, \code{"r"}, or \code{"delta"} (default \code{"Q"}).
#'
#' @return A list with components:
#'   \describe{
#'     \item{conflict_matrix}{Symmetric matrix of mean pairwise conflict.}
#'     \item{process_prob_matrices}{Named list of symmetric matrices, one
#'       per process, giving the mean predicted probability.}
#'     \item{process_label_matrix}{Character matrix of the dominant process
#'       label for each pair.}
#'     \item{total_conflict}{Named numeric vector of total conflict per
#'       taxon.}
#'   }
#'
#' @export
build_pairwise_matrices <- function(quartet_df,
                                    conflict_stat = c("Q", "r", "delta")) {
  if (is.null(quartet_df) || nrow(quartet_df) == 0) {
    stop("quartet_df is empty or NULL.")
  }
  conflict_stat <- match.arg(conflict_stat)

  prob_cols_idx <- grep("^prob_", names(quartet_df))
  if (length(prob_cols_idx) == 0) {
    stop("No prob_* columns found in quartet_df.")
  }
  prob_col_names <- names(quartet_df)[prob_cols_idx]
  processes <- sub("^prob_", "", prob_col_names)

  taxa <- sort(unique(unlist(
    quartet_df[, c("taxon1", "taxon2", "taxon3", "taxon4")]
  )))
  nt <- length(taxa)

  conflict_mat   <- matrix(0, nt, nt, dimnames = list(taxa, taxa))
  weight_mat     <- matrix(0, nt, nt, dimnames = list(taxa, taxa))
  proc_prob_mats <- lapply(processes, function(x) {
    matrix(0, nt, nt, dimnames = list(taxa, taxa))
  })
  names(proc_prob_mats) <- processes
  proc_weight_mat <- matrix(0, nt, nt, dimnames = list(taxa, taxa))

  for (i in seq_len(nrow(quartet_df))) {
    row <- quartet_df[i, ]
    qs  <- as.character(unlist(row[c("taxon1", "taxon2", "taxon3", "taxon4")]))

    conf_val <- as.numeric(row[[conflict_stat]])
    if (!is.finite(conf_val)) next

    probs <- sapply(processes, function(p) as.numeric(row[[paste0("prob_", p)]]))

    pair_combs <- combn(qs, 2, simplify = FALSE)
    for (p in pair_combs) {
      i1 <- match(p[1], taxa)
      i2 <- match(p[2], taxa)
      if (any(is.na(c(i1, i2)))) next

      conflict_mat[i1, i2] <- conflict_mat[i1, i2] + conf_val
      conflict_mat[i2, i1] <- conflict_mat[i2, i1] + conf_val
      weight_mat[i1, i2]   <- weight_mat[i1, i2] + 1
      weight_mat[i2, i1]   <- weight_mat[i2, i1] + 1

      for (pname in processes) {
        proc_prob_mats[[pname]][i1, i2] <-
          proc_prob_mats[[pname]][i1, i2] + probs[pname]
        proc_prob_mats[[pname]][i2, i1] <-
          proc_prob_mats[[pname]][i2, i1] + probs[pname]
      }
      proc_weight_mat[i1, i2] <- proc_weight_mat[i1, i2] + 1
      proc_weight_mat[i2, i1] <- proc_weight_mat[i2, i1] + 1
    }
  }

  # average conflict
  ok_conf <- weight_mat > 0
  conflict_mat[ok_conf] <- conflict_mat[ok_conf] / weight_mat[ok_conf]
  conflict_mat <- (conflict_mat + t(conflict_mat)) / 2

  # average process probabilities
  ok_proc <- proc_weight_mat > 0
  for (pname in processes) {
    m <- proc_prob_mats[[pname]]
    m[ok_proc] <- m[ok_proc] / proc_weight_mat[ok_proc]
    proc_prob_mats[[pname]] <- (m + t(m)) / 2
  }

  # dominant process label per pair
  process_label_matrix <- matrix(NA_character_, nt, nt,
                                 dimnames = list(taxa, taxa))
  for (i in seq_len(nt)) {
    for (j in seq_len(nt)) {
      if (i == j) next
      probs_ij <- sapply(proc_prob_mats, function(m) m[i, j])
      if (all(is.na(probs_ij))) next
      best <- names(probs_ij)[which.max(probs_ij)]
      process_label_matrix[i, j] <- best
      process_label_matrix[j, i] <- best
    }
  }

  total_conflict <- rowSums(conflict_mat, na.rm = TRUE)
  names(total_conflict) <- taxa

  list(
    conflict_matrix       = conflict_mat,
    process_prob_matrices = proc_prob_mats,
    process_label_matrix  = process_label_matrix,
    total_conflict        = total_conflict
  )
}
