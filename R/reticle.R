#' Run the full reticle pipeline from a sequence alignment
#'
#' Wrapper that takes a sequence alignment (DNA, amino acid, or binary),
#' automatically detects the data type, computes a pairwise distance
#' matrix, classifies quartets using the supplied classifier, and builds
#' pairwise conflict and process-attribution matrices.
#'
#' @param x A sequence alignment. Can be a \code{phyDat} object, a
#'   \code{DNAbin} or \code{AAbin} object (ape), a file path to a FASTA
#'   file, or a character matrix of sequences.
#' @param class_model A trained \code{randomForest} classification model,
#'   or a two-tier list with \code{$tier1}, \code{$tier2a}, \code{$tier2b}.
#'   If \code{NULL} (default), the bundled pre-trained model is loaded
#'   via \code{\link{load_rf_model}}.
#' @param distance_method How to compute the distance matrix. One of:
#'   \describe{
#'     \item{\code{"logDet"}}{(Default) Log-determinant distance; robust to
#'       composition bias and rate heterogeneity without model fitting.
#'       Works for DNA, amino acid, and binary data.}
#'     \item{\code{"model_test"}}{Select the best-fitting substitution
#'       model by BIC and compute pairwise distances under that model.
#'       For DNA: selects among JC69, K80, F81, F84, TN93 (via
#'       \code{ape::dist.dna}). For AA: selects among JTT, WAG, LG
#'       (via \code{phangorn::dist.ml}). For binary: falls back to
#'       logDet.}
#'     \item{\code{"hamming"}}{Uncorrected p-distance (proportion of
#'       differing sites). Available for all data types.}
#'   }
#' @param conflict_stat Conflict statistic for pairwise aggregation;
#'   passed to \code{\link{build_pairwise_matrices}}.
#' @param tree Optional reference tree (class \code{phylo}) for
#'   tree-guided quartet selection (not yet implemented; reserved for
#'   future use).
#' @param n_boot Number of bootstrap replicates for uncertainty
#'   estimation (default \code{NULL} = no bootstrap). When provided,
#'   the result includes a \code{$bootstrap} element with SD and CI
#'   matrices from \code{\link{bootstrap_pairwise}}.
#' @param quiet Logical; if \code{TRUE}, suppress progress messages.
#'
#' @return A list with components:
#'   \describe{
#'     \item{quartets}{Data frame of per-quartet classifications (from
#'       \code{\link{classify_quartets}}).}
#'     \item{pairwise}{List of pairwise matrices (from
#'       \code{\link{build_pairwise_matrices}}).}
#'     \item{distance_matrix}{The computed distance matrix.}
#'     \item{data_type}{Detected data type (\code{"DNA"}, \code{"AA"},
#'       or \code{"USER"}).}
#'     \item{distance_method}{Distance method used.}
#'     \item{model_selected}{Name of the selected substitution model
#'       (only when \code{distance_method = "model_test"}).}
#'   }
#'
#' @examples
#' \dontrun{
#' # From a FASTA file
#' result <- reticle("my_alignment.fasta")
#' plot_reticle(result$pairwise)
#'
#' # With model testing
#' result <- reticle(my_phydat, distance_method = "model_test")
#'
#' # With a custom classifier
#' result <- reticle(my_phydat, class_model = my_custom_model)
#' }
#'
#' @export
reticle <- function(x,
                    class_model = NULL,
                    distance_method = c("logDet", "model_test", "hamming"),
                    conflict_stat = c("Q", "r", "delta"),
                    tree = NULL,
                    n_boot = NULL,
                    quiet = FALSE) {

  distance_method <- match.arg(distance_method)
  conflict_stat   <- match.arg(conflict_stat)

  if (is.null(class_model)) {
    class_model <- load_rf_model()
  }

  # --- read alignment if file path ---
  dat <- read_alignment(x)

  # --- detect type ---
  data_type <- detect_type(dat)
  if (!quiet) message("Detected data type: ", data_type)

  # --- ensure phyDat ---
  pd <- to_phydat(dat, data_type)

  if (length(pd) < 4) stop("Need at least 4 taxa.")

  # --- compute distance matrix ---
  dist_result <- compute_distance(pd, data_type, distance_method, quiet)
  D              <- dist_result$D
  model_selected <- dist_result$model

  if (!quiet) {
    message("Distance method: ", distance_method)
    if (!is.null(model_selected)) {
      message("Selected model: ", model_selected)
    }
    message("Computing quartet classifications for ", nrow(D), " taxa...")
  }

  # --- alignment length for the classifier ---
  n_sites <- sum(attr(pd, "weight"))

  # --- compute Hamming distance for ratio feature ---
  D_hamming <- tryCatch(
    as.matrix(phangorn::dist.hamming(pd, ratio = TRUE)),
    error = function(e) NULL
  )

  # --- classify quartets ---
  qdf <- classify_quartets(D, class_model, n_sites = n_sites,
                            D_hamming = D_hamming, window_id = 1)

  if (is.null(qdf)) {
    warning("No usable quartets were found.")
    return(list(
      quartets        = NULL,
      pairwise        = NULL,
      distance_matrix = D,
      data_type       = data_type,
      distance_method = distance_method,
      model_selected  = model_selected
    ))
  }

  # --- build pairwise matrices ---
  mats <- build_pairwise_matrices(qdf, conflict_stat = conflict_stat)

  # --- bootstrap uncertainty ---
  boot_result <- NULL
  if (!is.null(n_boot) && n_boot > 0) {
    if (!quiet) message("Running ", n_boot, " bootstrap replicates...")
    boot_result <- bootstrap_pairwise(qdf, conflict_stat, n_boot)
    if (!quiet) message("Bootstrap done.")
  }

  if (!quiet) message("Done. Classified ", nrow(qdf), " quartets.")

  result <- list(
    quartets        = qdf,
    pairwise        = mats,
    distance_matrix = D,
    data_type       = data_type,
    distance_method = distance_method,
    model_selected  = model_selected
  )

  if (!is.null(boot_result)) {
    result$bootstrap <- boot_result
  }

  result
}


# ----------------------------------------------------------------
# Internal helpers
# ----------------------------------------------------------------

read_alignment <- function(x) {
  if (is.character(x) && length(x) == 1 && file.exists(x)) {
    ext <- tolower(tools::file_ext(x))
    if (ext %in% c("fasta", "fas", "fst", "fa")) {
      return(ape::read.FASTA(x))
    } else if (ext %in% c("nex", "nexus", "nxs")) {
      return(ape::read.nexus.data(x))
    } else {
      return(ape::read.FASTA(x))
    }
  }
  x
}

detect_type <- function(dat) {
  if (inherits(dat, "phyDat")) {
    tp <- attr(dat, "type")
    if (!is.null(tp)) return(tp)
  }
  if (inherits(dat, "DNAbin")) return("DNA")
  if (inherits(dat, "AAbin"))  return("AA")

  if (is.matrix(dat) || is.list(dat)) {
    if (is.matrix(dat)) {
      chars <- unique(tolower(as.vector(dat)))
    } else {
      chars <- unique(tolower(unlist(dat)))
    }
    chars <- chars[!chars %in% c("-", "?", "n", "x")]

    if (all(chars %in% c("a", "c", "g", "t", "u"))) return("DNA")
    if (all(chars %in% c("0", "1")))                 return("USER")
    return("AA")
  }

  stop("Cannot detect data type. Supply a phyDat, DNAbin, AAbin, ",
       "character matrix, or file path.")
}

to_phydat <- function(dat, data_type) {
  if (inherits(dat, "phyDat")) return(dat)
  if (inherits(dat, "DNAbin")) return(phangorn::as.phyDat(dat))
  if (inherits(dat, "AAbin"))  return(phangorn::as.phyDat(dat))

  if (data_type == "DNA") {
    if (is.list(dat) && !is.matrix(dat)) dat <- ape::as.DNAbin(dat)
    else if (is.matrix(dat))             dat <- ape::as.DNAbin(dat)
    return(phangorn::as.phyDat(dat))
  }
  if (data_type == "AA") {
    if (is.matrix(dat)) dat <- ape::as.AAbin(dat)
    return(phangorn::as.phyDat(dat))
  }
  if (data_type == "USER") {
    if (is.matrix(dat)) {
      return(phangorn::phyDat(dat, type = "USER", levels = c("0", "1")))
    }
  }
  stop("Could not convert alignment to phyDat for type: ", data_type)
}

compute_distance <- function(pd, data_type, distance_method, quiet) {
  model_selected <- NULL

  if (distance_method == "logDet") {
    D <- as.matrix(phangorn::dist.logDet(pd))

  } else if (distance_method == "hamming") {
    D <- as.matrix(phangorn::dist.hamming(pd, ratio = TRUE))

  } else if (distance_method == "model_test") {
    if (data_type == "DNA") {
      result         <- model_test_dna(pd, quiet)
      D              <- result$D
      model_selected <- result$model
    } else if (data_type == "AA") {
      result         <- model_test_aa(pd, quiet)
      D              <- result$D
      model_selected <- result$model
    } else {
      if (!quiet) message("Model testing not available for binary data; ",
                          "using logDet.")
      D <- as.matrix(phangorn::dist.logDet(pd))
    }
  }

  D[!is.finite(D)] <- NA
  list(D = D, model = model_selected)
}


# ----------------------------------------------------------------
# Model testing: DNA
#
# Uses phangorn::modelTest to select the best model by BIC, then
# maps it to the closest analytical pairwise distance formula in
# ape::dist.dna. This gives genuine pairwise distances (not tree-
# based cophenetic distances), preserving any non-tree-like signal.
#
# Mapping from modelTest names to dist.dna models:
#   JC  -> JC69    (equal rates, equal freqs)
#   F81 -> F81     (equal rates, unequal freqs)
#   K80 -> K80     (ti/tv, equal freqs)
#   HKY -> F84     (ti/tv + unequal freqs; F84 ~ HKY)
#   TrN -> TN93    (two ti rates + tv rate)
#   SYM -> K81     (3 substitution types, equal freqs)
#   GTR -> TN93    (best available analytical approximation)
# ----------------------------------------------------------------

model_test_dna <- function(pd, quiet) {
  dm <- phangorn::dist.hamming(pd, ratio = TRUE)
  tree_init <- ape::nj(dm)

  candidates <- c("JC", "F81", "K80", "HKY", "TrN", "SYM", "GTR")
  if (!quiet) message("Testing DNA models: ",
                      paste(candidates, collapse = ", "))

  mt <- phangorn::modelTest(pd, tree = tree_init,
                             model = candidates,
                             control = phangorn::pml.control(
                               maxit = 10, trace = 0))

  best_row   <- mt[which.min(mt$BIC), ]
  best_model <- as.character(best_row$Model)
  # strip +G / +I suffixes for the mapping
  base_model <- sub("\\+.*", "", best_model)
  if (!quiet) message("Best model (BIC): ", best_model)

  # map to dist.dna model
  model_map <- c(
    JC  = "JC69",
    F81 = "F81",
    K80 = "K80",
    HKY = "F84",
    TrN = "TN93",
    SYM = "K81",
    GTR = "TN93"
  )
  dist_model <- unname(model_map[base_model])
  if (is.na(dist_model)) dist_model <- "TN93"  # safe fallback
  if (!quiet) message("Using dist.dna model: ", dist_model)

  # convert to DNAbin for dist.dna
  dnabin <- ape::as.DNAbin(pd)
  D <- as.matrix(ape::dist.dna(dnabin, model = dist_model,
                                pairwise.deletion = TRUE))

  list(D = D, model = paste0(best_model, " -> ", dist_model))
}


# ----------------------------------------------------------------
# Model testing: AA
#
# Uses phangorn::dist.ml which computes ML pairwise distances
# directly from sequences under empirical rate matrices (JTT, WAG,
# LG). These are genuine pairwise distances, not cophenetic.
# Model selection is done via modelTest (BIC on a quick NJ tree),
# used only to choose which rate matrix gives the best fit.
# ----------------------------------------------------------------

model_test_aa <- function(pd, quiet) {
  dm <- phangorn::dist.hamming(pd, ratio = TRUE)
  tree_init <- ape::nj(dm)

  candidates <- c("JTT", "WAG", "LG")
  if (!quiet) message("Testing AA models: ",
                      paste(candidates, collapse = ", "))

  mt <- phangorn::modelTest(pd, tree = tree_init,
                             model = candidates,
                             control = phangorn::pml.control(
                               maxit = 10, trace = 0))

  best_row   <- mt[which.min(mt$BIC), ]
  best_model <- as.character(best_row$Model)
  base_model <- sub("\\+.*", "", best_model)
  if (!quiet) message("Best model (BIC): ", best_model)
  if (!quiet) message("Computing ML pairwise distances under ", base_model)

  D <- as.matrix(phangorn::dist.ml(pd, model = base_model))

  list(D = D, model = best_model)
}
