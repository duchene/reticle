#' Pre-trained random forest model for quartet process classification
#'
#' A \code{randomForest} object trained on simulated quartet statistics
#' under seven evolutionary scenarios: \code{deep_ILS}, \code{reticulation},
#' \code{rate_var}, \code{saturation}, \code{ILS_reticulation},
#' \code{reticulation_rate_var}, and \code{reticulation_saturation}.
#'
#' The model uses the following features: \code{log10_delta_over_Q},
#' \code{mean_pairwise_raw}, \code{delta}, \code{log10_Q}, \code{g},
#' \code{r}, and \code{mean_sum_norm}.
#'
#' @format A \code{randomForest} object with 600 trees.
#' @source Trained from simulations in \code{inst/scripts/}.
"rf_model"

#' Load the pre-trained random forest model
#'
#' Convenience function to load the bundled random forest classifier
#' from the installed package.
#'
#' @return A \code{randomForest} object.
#' @export
load_rf_model <- function() {
  readRDS(system.file("extdata", "rf_quartet_process_model_7scen.rds",
                       package = "reticle"))
}
