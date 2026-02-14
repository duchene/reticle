#' Simulate alignments under seven evolutionary scenarios
#'
#' Each function simulates concatenated DNA alignments on quartet trees
#' under a specific evolutionary process. Scenarios are: pure reticulation,
#' deep ILS, substitution saturation, among-lineage rate variation, and
#' three mixed scenarios (ILS + reticulation, reticulation + rate variation,
#' reticulation + saturation).
#'
#' @param n_genes Number of gene partitions (default 50).
#' @param L Mean alignment length per gene (default 300).
#' @param noise Noise regime: \code{"low"}, \code{"medium"}, or
#'   \code{"high"}, controlling variance in branch lengths, gene lengths,
#'   and the fraction of conserved genes.
#' @param rate_conserved Substitution rate for conserved gene partitions
#'   (default 0.1).
#' @param probs Gene-tree probability vector for ILS (length 3; default
#'   equal).
#'
#' @return A \code{phyDat} alignment object.
#'
#' @name simulate_scenario
NULL

# ---- internal helpers ----

enforce_min_edge <- function(tree, minlen = 1e-4) {
  tree$edge.length <- pmax(tree$edge.length, minlen)
  tree
}

draw_terminals <- function(noise) {
  base_t <- runif(4, 0.6, 0.7)
  names(base_t) <- c("A", "B", "C", "D")
  scale_global <- 10^runif(1, -2, 0.2)
  list(terminals = base_t * scale_global, scale_global = scale_global)
}

draw_terminals_saturation <- function(noise) {
  base_t <- runif(4, 0.6, 0.7)
  names(base_t) <- c("A", "B", "C", "D")
  scale_global <- runif(1, 0.5, 1.5)
  list(terminals = base_t * scale_global, scale_global = scale_global)
}

draw_L <- function(noise, L0) {
  if (noise == "low") {
    L0
  } else if (noise == "medium") {
    max(10, rpois(1, L0))
  } else {
    max(10, rpois(1, L0 * 1.5))
  }
}

p_conserved_by_noise <- function(noise) {
  switch(noise, low = 0.4, medium = 0.6, high = 0.7)
}

alignment_to_dist <- function(aln) {
  as.matrix(phangorn::dist.hamming(aln, ratio = TRUE))
}

# ---- tree builders ----

make_reticulation_trees <- function(noise) {
  info <- draw_terminals(noise)
  t    <- info$terminals
  sc   <- info$scale_global

  b_back <- (if (noise == "low") runif(1, 0.3, 0.4) else runif(1, 0.25, 0.5)) * sc

  base_str <- sprintf("((A:%f,B:%f):%f,(C:%f,D:%f):%f);",
                       t["A"], t["B"], b_back, t["C"], t["D"], b_back)
  tree_base <- enforce_min_edge(ape::read.tree(text = base_str))

  b1 <- runif(1, 0.1, 0.3) * sc
  b2 <- runif(1, 0.1, 0.3) * sc
  ret_str <- sprintf("((A:%f,(B:%f,C:%f):%f):%f,D:%f);",
                      t["A"], t["B"], t["C"], b2, b1, t["D"])
  tree_ret <- enforce_min_edge(ape::read.tree(text = ret_str))

  list(base = tree_base, ret = tree_ret)
}

make_ILS_trees <- function(noise) {
  info <- draw_terminals(noise)
  t    <- info$terminals
  sc   <- info$scale_global

  b_short <- (if (noise == "low") runif(1, 0.02, 0.04)
               else if (noise == "medium") runif(1, 0.01, 0.05)
               else runif(1, 0.005, 0.07)) * sc

  t1 <- enforce_min_edge(ape::read.tree(text = sprintf(
    "((A:%f,B:%f):%f,(C:%f,D:%f):%f);", t["A"], t["B"], b_short,
    t["C"], t["D"], b_short)))
  t2 <- enforce_min_edge(ape::read.tree(text = sprintf(
    "((A:%f,C:%f):%f,(B:%f,D:%f):%f);", t["A"], t["C"], b_short,
    t["B"], t["D"], b_short)))
  t3 <- enforce_min_edge(ape::read.tree(text = sprintf(
    "((A:%f,D:%f):%f,(B:%f,C:%f):%f);", t["A"], t["D"], b_short,
    t["B"], t["C"], b_short)))
  list(t1, t2, t3)
}

# ---- pure scenarios ----

#' @rdname simulate_scenario
#' @export
simulate_reticulation <- function(n_genes = 50, L = 300, noise = "medium",
                                  rate_conserved = 0.1) {
  trees <- make_reticulation_trees(noise)
  frac_ret <- switch(noise,
    low    = runif(1, 0.3, 0.4),
    medium = runif(1, 0.2, 0.6),
    high   = runif(1, 0.1, 0.8)
  )
  n_ret  <- round(n_genes * frac_ret)
  n_base <- n_genes - n_ret
  p_cons <- p_conserved_by_noise(noise)

  seqs <- vector("list", n_genes)
  idx <- 1
  for (g in seq_len(n_base)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[idx]] <- phangorn::simSeq(trees$base, l = Lg, type = "DNA",
                                     model = NULL, rate = rate_g)
    idx <- idx + 1
  }
  for (g in seq_len(n_ret)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[idx]] <- phangorn::simSeq(trees$ret, l = Lg, type = "DNA",
                                     model = NULL, rate = rate_g)
    idx <- idx + 1
  }
  do.call(cbind, seqs)
}

#' @rdname simulate_scenario
#' @export
simulate_deep_ILS <- function(n_genes = 50, L = 300, noise = "medium",
                               probs = c(1/3, 1/3, 1/3),
                               rate_conserved = 0.1) {
  trees   <- make_ILS_trees(noise)
  choices <- sample(1:3, size = n_genes, replace = TRUE, prob = probs)
  p_cons  <- p_conserved_by_noise(noise)

  seqs <- vector("list", n_genes)
  for (g in seq_len(n_genes)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[g]] <- phangorn::simSeq(trees[[choices[g]]], l = Lg, type = "DNA",
                                   model = NULL, rate = rate_g)
  }
  do.call(cbind, seqs)
}

#' @rdname simulate_scenario
#' @export
simulate_saturation <- function(n_genes = 50, L = 300, noise = "medium",
                                 rate_conserved = 0.1) {
  info <- draw_terminals_saturation(noise)
  t  <- info$terminals
  sc <- info$scale_global

  b_back <- (if (noise == "low") runif(1, 0.3, 0.4) else runif(1, 0.25, 0.5)) * sc
  base_str <- sprintf("((A:%f,B:%f):%f,(C:%f,D:%f):%f);",
                       t["A"], t["B"], b_back, t["C"], t["D"], b_back)
  tree_base <- ape::read.tree(text = base_str)

  factor <- switch(noise,
    low    = runif(1, 1.8, 2.2),
    medium = runif(1, 2.0, 3.0),
    high   = runif(1, 2.5, 4.0)
  )
  tree_sat <- tree_base
  tree_sat$edge.length <- tree_base$edge.length * factor
  tree_sat <- enforce_min_edge(tree_sat)

  p_cons <- p_conserved_by_noise(noise)
  seqs   <- vector("list", n_genes)
  for (g in seq_len(n_genes)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[g]] <- phangorn::simSeq(tree_sat, l = Lg, type = "DNA",
                                   model = NULL, rate = rate_g)
  }
  do.call(cbind, seqs)
}

#' @rdname simulate_scenario
#' @export
simulate_ratevar <- function(n_genes = 50, L = 300, noise = "medium",
                              rate_conserved = 0.1) {
  info <- draw_terminals(noise)
  t  <- info$terminals
  sc <- info$scale_global

  b_back <- (if (noise == "low") runif(1, 0.3, 0.4) else runif(1, 0.25, 0.5)) * sc
  base_str <- sprintf("((A:%f,B:%f):%f,(C:%f,D:%f):%f);",
                       t["A"], t["B"], b_back, t["C"], t["D"], b_back)
  tree_base <- enforce_min_edge(ape::read.tree(text = base_str))

  sdlog <- switch(noise, low = 0.2, medium = 0.5, high = 1.0)
  p_cons <- p_conserved_by_noise(noise)
  seqs   <- vector("list", n_genes)

  for (g in seq_len(n_genes)) {
    k    <- length(tree_base$edge.length)
    mult <- rlnorm(k, meanlog = 0, sdlog = sdlog)
    mult <- mult / median(mult)

    tree_g <- tree_base
    tree_g$edge.length <- tree_base$edge.length * mult
    tree_g <- enforce_min_edge(tree_g)

    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[g]] <- phangorn::simSeq(tree_g, l = Lg, type = "DNA",
                                   model = NULL, rate = rate_g)
  }
  do.call(cbind, seqs)
}

# ---- mixed scenarios ----

#' @rdname simulate_scenario
#' @export
simulate_ILS_reticulation <- function(n_genes = 50, L = 300, noise = "medium",
                                       rate_conserved = 0.1) {
  trees_ils <- make_ILS_trees(noise)
  trees_ret <- make_reticulation_trees(noise)

  frac_ret <- switch(noise,
    low    = runif(1, 0.2, 0.3),
    medium = runif(1, 0.3, 0.6),
    high   = runif(1, 0.4, 0.8)
  )
  n_ret <- round(n_genes * frac_ret)
  n_ils <- n_genes - n_ret
  p_cons <- p_conserved_by_noise(noise)

  seqs <- vector("list", n_genes)
  idx  <- 1
  choices <- sample(1:3, size = n_ils, replace = TRUE)
  for (g in seq_len(n_ils)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[idx]] <- phangorn::simSeq(trees_ils[[choices[g]]], l = Lg,
                                     type = "DNA", model = NULL, rate = rate_g)
    idx <- idx + 1
  }
  for (g in seq_len(n_ret)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[idx]] <- phangorn::simSeq(trees_ret$ret, l = Lg, type = "DNA",
                                     model = NULL, rate = rate_g)
    idx <- idx + 1
  }
  do.call(cbind, seqs)
}

#' @rdname simulate_scenario
#' @export
simulate_reticulation_ratevar <- function(n_genes = 50, L = 300,
                                           noise = "medium",
                                           rate_conserved = 0.1) {
  trees_ret <- make_reticulation_trees(noise)
  tree_rrv  <- trees_ret$ret

  factor <- switch(noise,
    low    = runif(1, 1.3, 1.8),
    medium = runif(1, 1.7, 2.7),
    high   = runif(1, 2.0, 3.5)
  )
  tip_idx     <- sample(tree_rrv$tip.label, 1)
  tip_id      <- which(tree_rrv$tip.label == tip_idx)
  edge_to_tip <- which(tree_rrv$edge[, 2] == tip_id)
  tree_rrv$edge.length[edge_to_tip] <-
    tree_rrv$edge.length[edge_to_tip] * factor
  tree_rrv <- enforce_min_edge(tree_rrv)

  frac_rrv <- switch(noise,
    low    = runif(1, 0.3, 0.5),
    medium = runif(1, 0.4, 0.7),
    high   = runif(1, 0.5, 0.8)
  )
  n_rrv <- round(n_genes * frac_rrv)
  n_ret <- n_genes - n_rrv
  p_cons <- p_conserved_by_noise(noise)

  seqs <- vector("list", n_genes)
  idx  <- 1
  for (g in seq_len(n_ret)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[idx]] <- phangorn::simSeq(trees_ret$ret, l = Lg, type = "DNA",
                                     model = NULL, rate = rate_g)
    idx <- idx + 1
  }
  for (g in seq_len(n_rrv)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[idx]] <- phangorn::simSeq(tree_rrv, l = Lg, type = "DNA",
                                     model = NULL, rate = rate_g)
    idx <- idx + 1
  }
  do.call(cbind, seqs)
}

#' @rdname simulate_scenario
#' @export
simulate_reticulation_saturation <- function(n_genes = 50, L = 300,
                                              noise = "medium",
                                              rate_conserved = 0.1) {
  trees_ret <- make_reticulation_trees(noise)
  tree_ret  <- trees_ret$ret

  factor <- switch(noise,
    low    = runif(1, 1.8, 2.2),
    medium = runif(1, 2.0, 3.0),
    high   = runif(1, 2.5, 4.0)
  )
  tree_rsat <- tree_ret
  tree_rsat$edge.length <- tree_ret$edge.length * factor
  tree_rsat <- enforce_min_edge(tree_rsat)

  frac_rsat <- switch(noise,
    low    = runif(1, 0.3, 0.5),
    medium = runif(1, 0.4, 0.7),
    high   = runif(1, 0.5, 0.8)
  )
  n_rsat <- round(n_genes * frac_rsat)
  n_ret  <- n_genes - n_rsat
  p_cons <- p_conserved_by_noise(noise)

  seqs <- vector("list", n_genes)
  idx  <- 1
  for (g in seq_len(n_ret)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[idx]] <- phangorn::simSeq(tree_ret, l = Lg, type = "DNA",
                                     model = NULL, rate = rate_g)
    idx <- idx + 1
  }
  for (g in seq_len(n_rsat)) {
    Lg <- draw_L(noise, L)
    rate_g <- if (runif(1) < p_cons) rate_conserved else 1
    seqs[[idx]] <- phangorn::simSeq(tree_rsat, l = Lg, type = "DNA",
                                     model = NULL, rate = rate_g)
    idx <- idx + 1
  }
  do.call(cbind, seqs)
}

#' Run replicate simulations and compute quartet statistics
#'
#' Wrapper that runs a simulation function \code{n_reps} times, computes
#' a distance matrix from each replicate alignment, and returns a
#' \code{data.frame} of quartet statistics.
#'
#' @param sim_fun One of the \code{simulate_*} functions.
#' @param noise Noise regime.
#' @param n_reps Number of replicate simulations (default 100).
#' @param n_genes Number of gene partitions per replicate.
#' @param L Mean gene length.
#' @param scenario_name Character label for the scenario.
#' @param rate_conserved Substitution rate for conserved partitions.
#'
#' @return A \code{data.frame} with one row per replicate.
#'
#' @export
simulate_scenario_stats <- function(sim_fun, noise = "medium",
                                     n_reps = 100, n_genes = 50, L = 300,
                                     scenario_name = "unknown",
                                     rate_conserved = 0.1) {
  out <- vector("list", n_reps)
  for (r in seq_len(n_reps)) {
    aln <- sim_fun(n_genes = n_genes, L = L, noise = noise,
                   rate_conserved = rate_conserved)
    n_sites <- sum(attr(aln, "weight"))
    D_ham <- alignment_to_dist(aln)
    D_ham <- D_ham[c("A", "B", "C", "D"), c("A", "B", "C", "D")]

    D_log <- tryCatch(
      as.matrix(phangorn::dist.logDet(aln))[c("A", "B", "C", "D"),
                                             c("A", "B", "C", "D")],
      error = function(e) NULL
    )

    ham_mean <- mean(D_ham[upper.tri(D_ham)])
    log_mean <- if (!is.null(D_log)) mean(D_log[upper.tri(D_log)]) else NA
    hamming_logdet_ratio <- if (!is.na(log_mean) && is.finite(log_mean) &&
                                log_mean > 0) {
      ham_mean / log_mean
    } else {
      NA
    }

    stats_vec <- quartet_stats(D_ham, normalize_for_Q = TRUE)
    out[[r]] <- data.frame(
      scenario = scenario_name,
      noise    = noise,
      n_sites  = n_sites,
      log10_total_sites = log10(n_sites),
      hamming_logdet_ratio = hamming_logdet_ratio,
      rep      = r,
      t(stats_vec),
      row.names = NULL,
      check.names = FALSE
    )
  }
  do.call(rbind, out)
}
