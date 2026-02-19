#' Pre-trained random forest model for quartet process classification
#'
#' A \code{randomForest} object trained on simulated quartet statistics
#' under seven evolutionary scenarios: \code{deep_ILS}, \code{reticulation},
#' \code{rate_var}, \code{saturation}, \code{ILS_reticulation},
#' \code{reticulation_rate_var}, and \code{reticulation_saturation}.
#'
#' The model uses the following features: \code{log10_delta_over_Q},
#' \code{mean_pairwise_raw}, \code{delta}, \code{log10_Q}, \code{g},
#' \code{r}, \code{log10_total_sites}, and \code{hamming_logdet_ratio}.
#'
#' @format A \code{randomForest} object with 600 trees, or a two-tier
#'   list with \code{$tier1}, \code{$tier2a}, \code{$tier2b}.
#' @source Trained from simulations in \code{inst/scripts/}.
"rf_model"

#' Load the pre-trained random forest model
#'
#' Convenience function to load the bundled random forest classifier
#' from the installed package. Loads the two-tier model if available,
#' otherwise falls back to the single 7-class model.
#'
#' @return A \code{randomForest} object or a list with \code{$tier1},
#'   \code{$tier2a}, and \code{$tier2b} randomForest objects.
#' @export
load_rf_model <- function() {
  twotier_path <- system.file("extdata", "rf_quartet_model_twotier.rds",
                               package = "reticle")
  if (nzchar(twotier_path) && file.exists(twotier_path)) {
    return(readRDS(twotier_path))
  }
  readRDS(system.file("extdata", "rf_quartet_process_model_7scen.rds",
                       package = "reticle"))
}
