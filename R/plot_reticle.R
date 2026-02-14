#' Diagnostic visualisation of quartet-based process attribution
#'
#' Produces a 6-panel figure summarising pairwise conflict and process
#' classification across taxa: (1) conflict heatmap, (2) dominant-process
#' heatmap, (3) uncertainty heatmap, (4) per-taxon mean certainty,
#' (5) per-taxon process composition, and (6) per-taxon total conflict.
#'
#' @param mats A list as returned by \code{\link{build_pairwise_matrices}}.
#' @param sort_by_conflict Logical; if \code{TRUE} (default), taxa are
#'   sorted by descending total conflict.
#' @param bootstrap_sd Optional matrix of bootstrap SD values (from
#'   \code{\link{bootstrap_pairwise}}). If provided, replaces panel 3
#'   (uncertainty) with a bootstrap SD heatmap.
#'
#' @return Invisible \code{NULL}; called for its side effect (plotting).
#'
#' @export
plot_reticle <- function(mats, sort_by_conflict = TRUE, bootstrap_sd = NULL) {
  conflict_mat         <- mats$conflict_matrix
  proc_prob_mats       <- mats$process_prob_matrices
  process_label_matrix <- mats$process_label_matrix
  total_conflict       <- mats$total_conflict

  taxa <- names(total_conflict)
  nt   <- length(taxa)

  if (sort_by_conflict) {
    ord  <- order(total_conflict, decreasing = TRUE)
    taxa <- taxa[ord]
    conflict_mat         <- conflict_mat[taxa, taxa]
    process_label_matrix <- process_label_matrix[taxa, taxa]
    proc_prob_mats       <- lapply(proc_prob_mats, function(m) m[taxa, taxa])
    total_conflict       <- total_conflict[taxa]
  }

  processes <- names(proc_prob_mats)

  # colour map
  base_proc_cols <- c(
    deep_ILS                = "black",
    reticulation            = "red",
    rate_var                = "blue",
    saturation              = "darkgreen",
    ILS_reticulation        = "orange",
    reticulation_rate_var   = "purple",
    reticulation_saturation = "brown",
    tree_like               = "grey50"
  )
  missing <- setdiff(processes, names(base_proc_cols))
  if (length(missing) > 0) {
    extra <- colorRampPalette(c("grey20", "grey80"))(length(missing))
    names(extra) <- missing
    base_proc_cols <- c(base_proc_cols, extra)
  }
  proc_cols <- base_proc_cols[processes]

  # per-pair max probability & best process
  max_prob_mat  <- matrix(NA_real_, nt, nt, dimnames = list(taxa, taxa))
  best_proc_mat <- matrix(NA_character_, nt, nt, dimnames = list(taxa, taxa))
  for (i in seq_len(nt)) {
    for (j in seq_len(nt)) {
      if (i == j) next
      probs_ij <- sapply(proc_prob_mats, function(m) m[i, j])
      if (all(is.na(probs_ij))) next
      best_proc_mat[i, j] <- processes[which.max(probs_ij)]
      max_prob_mat[i, j]  <- probs_ij[which.max(probs_ij)]
    }
  }
  uncert_mat <- 1 - max_prob_mat
  diag(uncert_mat) <- NA

  # per-taxon mean certainty
  mean_certainty <- vapply(seq_len(nt), function(i) {
    vals <- max_prob_mat[i, -i]
    vals <- vals[is.finite(vals)]
    if (length(vals) == 0) NA_real_ else mean(vals)
  }, numeric(1))
  names(mean_certainty) <- taxa

  # per-taxon process fractions
  proc_counts <- array(0, dim = c(nt, length(processes)),
                       dimnames = list(taxa, processes))
  for (i in seq_len(nt)) {
    for (j in seq_len(nt)) {
      if (i == j) next
      bp <- best_proc_mat[i, j]
      if (!is.na(bp)) proc_counts[i, bp] <- proc_counts[i, bp] + 1
    }
  }
  row_totals <- rowSums(proc_counts)
  row_totals[row_totals == 0] <- 1
  proc_frac <- sweep(proc_counts, 1, row_totals, "/")

  # ------ plot ------
  n <- nt
  op <- par(mfrow = c(2, 3), mar = c(6, 5, 4, 2))
  on.exit(par(op))

  # 1. Conflict heatmap
  conf_plot <- conflict_mat; diag(conf_plot) <- NA
  pal_conf <- colorRampPalette(
    RColorBrewer::brewer.pal(9, "Reds")
  )(100)
  image(1:n, 1:n, t(conf_plot[n:1, ]), col = pal_conf, axes = FALSE,
        xlab = "", ylab = "", main = "Pairwise conflict")
  axis(1, at = 1:n, labels = colnames(conf_plot), las = 2, cex.axis = 0.7)
  axis(2, at = n:1, labels = rownames(conf_plot), las = 2, cex.axis = 0.7)

  # 2. Dominant-process heatmap
  code_mat <- matrix(NA_integer_, nt, nt, dimnames = list(taxa, taxa))
  for (k in seq_along(processes)) {
    code_mat[process_label_matrix == processes[k]] <- k
  }
  diag(code_mat) <- NA
  image(1:n, 1:n, t(code_mat[n:1, ]), col = proc_cols,
        zlim = c(1, length(processes)), axes = FALSE,
        xlab = "", ylab = "", main = "Dominant process per pair")
  axis(1, at = 1:n, labels = colnames(code_mat), las = 2, cex.axis = 0.7)
  axis(2, at = n:1, labels = rownames(code_mat), las = 2, cex.axis = 0.7)
  legend("topright", legend = processes, col = proc_cols,
         pch = 15, pt.cex = 1.1, bty = "n")

  # 3. Uncertainty heatmap (bootstrap SD if available, else 1 - max prob)
  pal_unc <- colorRampPalette(
    RColorBrewer::brewer.pal(9, "Blues")
  )(100)
  if (!is.null(bootstrap_sd)) {
    bs_mat <- bootstrap_sd[taxa, taxa]
    diag(bs_mat) <- NA
    image(1:n, 1:n, t(bs_mat[n:1, ]), col = pal_unc, axes = FALSE,
          xlab = "", ylab = "", main = "Bootstrap SD (conflict)")
    axis(1, at = 1:n, labels = colnames(bs_mat), las = 2, cex.axis = 0.7)
    axis(2, at = n:1, labels = rownames(bs_mat), las = 2, cex.axis = 0.7)
  } else {
    image(1:n, 1:n, t(uncert_mat[n:1, ]), col = pal_unc, axes = FALSE,
          xlab = "", ylab = "", main = "Uncertainty (1 - max prob)")
    axis(1, at = 1:n, labels = colnames(uncert_mat), las = 2, cex.axis = 0.7)
    axis(2, at = n:1, labels = rownames(uncert_mat), las = 2, cex.axis = 0.7)
  }

  # 4. Per-taxon mean certainty
  barplot(mean_certainty, ylim = c(0, 1), ylab = "Mean max process prob",
          main = "Per-taxon certainty", las = 2, cex.names = 0.7)
  abline(h = c(0.5, 0.75), lty = 2, col = "grey60")

  # 5. Per-taxon process composition
  barplot(t(proc_frac), beside = FALSE, col = proc_cols[processes],
          border = NA, ylab = "Fraction of pairs",
          main = "Per-taxon process composition", las = 2, cex.names = 0.7)
  legend("topright", legend = processes, fill = proc_cols[processes], bty = "n")

  # 6. Per-taxon total conflict
  barplot(total_conflict, ylab = "Total conflict",
          main = "Per-taxon total conflict", las = 2, cex.names = 0.7)

  invisible(NULL)
}
