#' Compute quartet geometry statistics from a 4x4 distance matrix
#'
#' Given a symmetric 4x4 distance matrix for a quartet of taxa, computes
#' the Holland et al. delta statistic, the Q-residual, and related summary
#' statistics used for process classification.
#'
#' @param D A 4x4 symmetric distance matrix.
#' @param normalize_for_Q Logical; if \code{TRUE} (default), distances are
#'   divided by the mean pairwise distance before computing delta and Q.
#'
#' @return A named numeric vector of length 11: \code{m1}, \code{m2},
#'   \code{m3} (sorted quartet path-length sums), \code{delta}, \code{Q},
#'   \code{g} (gap = m1 - m2), \code{r} (range = m1 - m3),
#'   \code{ratio_delta_over_Q}, \code{ratio_Q_over_delta},
#'   \code{mean_pairwise_raw}, and \code{mean_sum_norm}.
#'   Returns all \code{NA} if the matrix is degenerate.
#'
#' @export
quartet_stats <- function(D, normalize_for_Q = TRUE) {
  stopifnot(all(dim(D) == c(4, 4)))

  upper_vals_raw <- D[upper.tri(D)]
  mean_pairwise_raw <- mean(upper_vals_raw)
  if (is.na(mean_pairwise_raw) || mean_pairwise_raw <= 0) {
    return(c(m1 = NA_real_, m2 = NA_real_, m3 = NA_real_,
             delta = NA_real_, Q = NA_real_,
             g = NA_real_, r = NA_real_,
             ratio_delta_over_Q = NA_real_, ratio_Q_over_delta = NA_real_,
             mean_pairwise_raw = NA_real_, mean_sum_norm = NA_real_))
  }

  D_norm <- D
  if (normalize_for_Q) {
    D_norm <- D_norm / mean_pairwise_raw
  }

  d12 <- D_norm[1, 2]; d13 <- D_norm[1, 3]; d14 <- D_norm[1, 4]
  d23 <- D_norm[2, 3]; d24 <- D_norm[2, 4]; d34 <- D_norm[3, 4]

  S1 <- d12 + d34  # (1,2 | 3,4)
  S2 <- d13 + d24  # (1,3 | 2,4)
  S3 <- d14 + d23  # (1,4 | 2,3)

  if (any(is.na(c(S1, S2, S3)))) {
    return(c(m1 = NA_real_, m2 = NA_real_, m3 = NA_real_,
             delta = NA_real_, Q = NA_real_,
             g = NA_real_, r = NA_real_,
             ratio_delta_over_Q = NA_real_, ratio_Q_over_delta = NA_real_,
             mean_pairwise_raw = NA_real_, mean_sum_norm = NA_real_))
  }

  sums <- sort(c(S1, S2, S3), decreasing = TRUE)
  m1 <- sums[1]; m2 <- sums[2]; m3 <- sums[3]

  if (abs(m1 - m3) < .Machine$double.eps) {
    delta <- 0
  } else {
    delta <- (m1 - m2) / (m1 - m3)
  }
  Q <- (m1 - m2)^2

  g <- m1 - m2
  r <- m1 - m3
  ratio_delta_over_Q <- if (Q == 0) NA_real_ else delta / Q
  ratio_Q_over_delta <- if (delta == 0) NA_real_ else Q / delta
  mean_sum_norm <- mean(c(S1, S2, S3))

  c(m1 = m1, m2 = m2, m3 = m3,
    delta = delta, Q = Q,
    g = g, r = r,
    ratio_delta_over_Q = ratio_delta_over_Q,
    ratio_Q_over_delta = ratio_Q_over_delta,
    mean_pairwise_raw = mean_pairwise_raw,
    mean_sum_norm = mean_sum_norm)
}
