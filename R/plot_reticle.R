#' Diagnostic visualisation of quartet-based process attribution
#'
#' Produces a 6-panel figure summarising pairwise conflict and process
#' classification across taxa: (a) conflict heatmap, (b) dominant-process
#' heatmap, (c) uncertainty heatmap, (d) per-taxon mean certainty,
#' (e) per-taxon process composition, and (f) per-taxon total conflict.
#'
#' @param mats A list as returned by \code{\link{build_pairwise_matrices}}.
#' @param sort_by_conflict Logical; if \code{TRUE} (default), taxa are
#'   sorted by descending total conflict.
#' @param bootstrap_sd Optional matrix of bootstrap SD values (from
#'   \code{\link{bootstrap_pairwise}}). If provided, replaces panel (c)
#'   (uncertainty) with a bootstrap SD heatmap.
#' @param conflict_stat Character label for the conflict statistic used
#'   when building \code{mats}. One of \code{"r"}, \code{"Q"}, or
#'   \code{"delta"}. Used in axis and panel labels. Default \code{"r"}.
#' @param cex_taxa Numeric scaling factor for taxon name labels on axes.
#'   Default is automatically calculated from the number of taxa.
#'
#' @return Invisible \code{NULL}; called for its side effect (plotting).
#'
#' @export
plot_reticle <- function(mats, sort_by_conflict = TRUE, bootstrap_sd = NULL,
                         conflict_stat = "r", cex_taxa = NULL) {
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

  # conflict stat display names
  stat_labels <- c(
    r     = "range (r)",
    Q     = "Q-residual",
    delta = expression(delta ~ "statistic")
  )
  stat_label <- if (conflict_stat %in% names(stat_labels)) {
    stat_labels[[conflict_stat]]
  } else {
    conflict_stat
  }
  stat_symbol <- c(r = "r", Q = "Q", delta = "delta")
  stat_sym <- if (conflict_stat %in% names(stat_symbol)) {
    stat_symbol[[conflict_stat]]
  } else {
    conflict_stat
  }

  # auto-scale taxon label size
  if (is.null(cex_taxa)) {
    cex_taxa <- min(0.75, max(0.35, 18 / nt))
  }

  # colour map — publication-friendly palette
  base_proc_cols <- c(
    deep_ILS                = "#2C2C2C",
    reticulation            = "#D62728",
    rate_var                = "#1F77B4",
    saturation              = "#2CA02C",
    ILS_reticulation        = "#FF7F0E",
    reticulation_rate_var   = "#9467BD",
    reticulation_saturation = "#8C564B",
    tree_like               = "#AAAAAA"
  )
  # human-readable process names for legends
  proc_display <- c(
    deep_ILS                = "Deep ILS",
    reticulation            = "Reticulation",
    rate_var                = "Rate variation",
    saturation              = "Saturation",
    ILS_reticulation        = "ILS + reticulation",
    reticulation_rate_var   = "Retic. + rate var.",
    reticulation_saturation = "Retic. + saturation",
    tree_like               = "Tree-like"
  )
  missing <- setdiff(processes, names(base_proc_cols))
  if (length(missing) > 0) {
    extra <- colorRampPalette(c("grey30", "grey70"))(length(missing))
    names(extra) <- missing
    base_proc_cols <- c(base_proc_cols, extra)
    extra_disp <- setNames(missing, missing)
    proc_display <- c(proc_display, extra_disp)
  }
  proc_cols <- base_proc_cols[processes]
  proc_labs <- proc_display[processes]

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

  # ------ plot layout ------
  n <- nt
  op <- par(mfrow = c(2, 3),
            mar = c(5.5, 5.5, 3.5, 2),
            oma = c(5, 0, 0, 0),
            family = "")
  on.exit(par(op))

  panel_label <- function(letter, line = 1.8, adj = -0.05) {
    mtext(letter, side = 3, line = line, adj = adj, font = 2, cex = 1.05)
  }

  # Helper: add colour bar to heatmap
  add_colorbar <- function(pal, vmin, vmax, label, n_ticks = 5) {
    usr <- par("usr")
    x0 <- usr[2] + (usr[2] - usr[1]) * 0.02
    x1 <- usr[2] + (usr[2] - usr[1]) * 0.05
    n_cols <- length(pal)
    y_vals <- seq(usr[3], usr[4], length.out = n_cols + 1)
    for (k in seq_len(n_cols)) {
      rect(x0, y_vals[k], x1, y_vals[k + 1], col = pal[k],
           border = NA, xpd = TRUE)
    }
    rect(x0, usr[3], x1, usr[4], border = "grey30", xpd = TRUE)
    tick_at <- seq(usr[3], usr[4], length.out = n_ticks)
    tick_lab <- round(seq(vmin, vmax, length.out = n_ticks), 3)
    for (k in seq_along(tick_at)) {
      segments(x1, tick_at[k], x1 + (usr[2] - usr[1]) * 0.01,
               tick_at[k], xpd = TRUE, col = "grey30")
      text(x1 + (usr[2] - usr[1]) * 0.02, tick_at[k],
           labels = tick_lab[k], cex = 0.5, adj = 0, xpd = TRUE)
    }
  }

  # ---- (a) Conflict heatmap ----
  conf_plot <- conflict_mat; diag(conf_plot) <- NA
  pal_conf <- colorRampPalette(c("#FFF5F0", "#FEE0D2", "#FCBBA1",
                                  "#FC9272", "#FB6A4A", "#EF3B2C",
                                  "#CB181D", "#99000D"))(100)
  conf_vals <- conf_plot[!is.na(conf_plot)]
  conf_range <- if (length(conf_vals) > 0) range(conf_vals, na.rm = TRUE) else c(0, 1)
  image(1:n, 1:n, t(conf_plot[n:1, ]), col = pal_conf, axes = FALSE,
        xlab = "", ylab = "",
        main = paste0("Pairwise conflict (mean ", stat_sym, ")"))
  axis(1, at = 1:n, labels = colnames(conf_plot), las = 2,
       cex.axis = cex_taxa, tick = FALSE, line = -0.5)
  axis(2, at = n:1, labels = rownames(conf_plot), las = 2,
       cex.axis = cex_taxa, tick = FALSE, line = -0.5)
  box(col = "grey40")
  panel_label("(a)")

  # ---- (b) Dominant-process heatmap ----
  code_mat <- matrix(NA_integer_, nt, nt, dimnames = list(taxa, taxa))
  for (k in seq_along(processes)) {
    code_mat[process_label_matrix == processes[k]] <- k
  }
  diag(code_mat) <- NA
  image(1:n, 1:n, t(code_mat[n:1, ]), col = proc_cols,
        zlim = c(1, length(processes)), axes = FALSE,
        xlab = "", ylab = "",
        main = "Dominant process (max mean probability)")
  axis(1, at = 1:n, labels = colnames(code_mat), las = 2,
       cex.axis = cex_taxa, tick = FALSE, line = -0.5)
  axis(2, at = n:1, labels = rownames(code_mat), las = 2,
       cex.axis = cex_taxa, tick = FALSE, line = -0.5)
  box(col = "grey40")
  panel_label("(b)")

  # ---- (c) Uncertainty heatmap ----
  pal_unc <- colorRampPalette(c("#F7FBFF", "#DEEBF7", "#C6DBEF",
                                 "#9ECAE1", "#6BAED6", "#4292C6",
                                 "#2171B5", "#084594"))(100)
  if (!is.null(bootstrap_sd)) {
    bs_mat <- bootstrap_sd[taxa, taxa]
    diag(bs_mat) <- NA
    image(1:n, 1:n, t(bs_mat[n:1, ]), col = pal_unc, axes = FALSE,
          xlab = "", ylab = "",
          main = paste0("Bootstrap SD (", stat_sym, ")"))
    axis(1, at = 1:n, labels = colnames(bs_mat), las = 2,
         cex.axis = cex_taxa, tick = FALSE, line = -0.5)
    axis(2, at = n:1, labels = rownames(bs_mat), las = 2,
         cex.axis = cex_taxa, tick = FALSE, line = -0.5)
  } else {
    image(1:n, 1:n, t(uncert_mat[n:1, ]), col = pal_unc, axes = FALSE,
          xlab = "", ylab = "",
          main = "Uncertainty (1 - max P(scenario))")
    axis(1, at = 1:n, labels = colnames(uncert_mat), las = 2,
         cex.axis = cex_taxa, tick = FALSE, line = -0.5)
    axis(2, at = n:1, labels = rownames(uncert_mat), las = 2,
         cex.axis = cex_taxa, tick = FALSE, line = -0.5)
  }
  box(col = "grey40")
  panel_label("(c)")

  # ---- (d) Per-taxon mean certainty ----
  bar_col <- "#6BAED6"
  bp4 <- barplot(mean_certainty, ylim = c(0, 1.05),
                 ylab = expression("Mean max" ~ P(scenario)),
                 main = "Per-taxon classification certainty",
                 las = 2, cex.names = cex_taxa, col = bar_col,
                 border = NA)
  abline(h = c(0.5, 0.75), lty = 2, col = "grey60", lwd = 0.8)
  text(par("usr")[2], 0.5, "0.5", adj = c(1.2, -0.3),
       cex = 0.55, col = "grey50")
  text(par("usr")[2], 0.75, "0.75", adj = c(1.2, -0.3),
       cex = 0.55, col = "grey50")
  panel_label("(d)")

  # ---- (e) Per-taxon process composition ----
  barplot(t(proc_frac), beside = FALSE, col = proc_cols[processes],
          border = NA,
          ylab = "Fraction of pairs per process",
          main = "Per-taxon process composition",
          las = 2, cex.names = cex_taxa)
  panel_label("(e)")

  # ---- (f) Per-taxon total conflict ----
  bar_col_f <- "#FC9272"
  barplot(total_conflict,
          ylab = paste0("Total conflict (sum pairwise ", stat_sym, ")"),
          main = "Per-taxon total conflict",
          las = 2, cex.names = cex_taxa, col = bar_col_f, border = NA)
  panel_label("(f)")

  # ---- shared legend (outer bottom margin) ----
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0),
      new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n",
       xlab = "", ylab = "")
  legend("bottom", legend = proc_labs, fill = proc_cols[processes],
         border = NA, ncol = min(length(processes), 4),
         bty = "n", cex = 0.9, pt.cex = 1.4,
         x.intersp = 0.6, y.intersp = 1.2,
         xpd = TRUE, inset = c(0, 0))

  invisible(NULL)
}
