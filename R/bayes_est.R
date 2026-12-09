# Bayesian estimation of joint 24-week health and mortality probabilities.
#
# Uses a logistic model for survival and an ordered probit model for IPOS
# among survivors. The Stan model estimates treatment-specific joint
# probabilities across IPOS thresholds by standardizing over baseline IPOS.
#
# Requires a compiled CmdStanR model named mod (created in example.R).

library(data.table)
library(cmdstanr)

# Initialize ordered-probit cutpoints using empirical category frequencies.
# Adding a pseudocount to every score category gives strictly increasing
# cutpoints, including when some scores are unobserved.
#
# y:      Observed IPOS scores; missing values are excluded.
# scores: Possible score values in increasing order (default 0:45).
# pseudo: Pseudocount added to each category (default 0.25).
# Returns: One initial cutpoint per boundary between adjacent categories.

init_cuts <- function(y, scores = 0:45, pseudo = 0.25) {
  
  counts <- tabulate(
    match(y[!is.na(y)], scores),
    nbins = length(scores)
  )
  
  probs <- (counts + pseudo) /
    (sum(counts) + pseudo * length(scores))
  
  qnorm(head(cumsum(probs), -1))
}

# Fit the Bayesian joint health and mortality model.
#
# dd: Patient-level data with A (0 = usual care, 1 = KSC), ipos0,
#     alive24 (1 = alive), and ipos24 for survivors.
#
# Returns a list containing:
#   fit:         CmdStanMCMC fit with posterior draws.
#   estimates:   Posterior summaries of joint probabilities, mortality,
#                and treatment differences (95% credible intervals).
#   diagnostics: Sampler diagnostics.
#   convergence: R-hat and effective sample size summaries for selected
#                model parameters.
#
# This function is intended for complete IPOS ascertainment among survivors.
# Use bayes_est_mar() for the example with missing 24-week IPOS.

bayes_est <- function(dd) {
  
  surv_idx <- which(dd$alive24 == 1L & !is.na(dd$ipos24))
  scores <- 0:45
  
  # Stan uses category numbers 1:46 for IPOS scores 0:45. Baseline IPOS
  # is centered and divided by 5; its empirical distribution is used for
  # standardization in the generated quantities.
  
  stan_data <- list(
    N = nrow(dd),
    Ns = length(surv_idx),
    K = length(scores),
    A = as.integer(dd$A),
    S = as.integer(dd$alive24),
    x = (dd$ipos0 - mean(dd$ipos0)) / 5,
    surv_idx = as.integer(surv_idx),
    y_ord = as.integer(match(dd$ipos24[surv_idx], scores)),
    cut_idx = as.integer(findInterval(0:45, scores))
  )
  
  # A single random offset is added to all cutpoints within each chain,
  # preserving their ordering; regression coefficients are jittered separately.
  
  init_bayes <- function() {
    list(
      alpha_s = qlogis(mean(stan_data$S)) + rnorm(1, 0, 0.1),
      beta_s_A = rnorm(1, 0, 0.1),
      beta_s_x = rnorm(1, 0, 0.1),
      beta_y_A = rnorm(1, 0, 0.1),
      beta_y_x = rnorm(1, 0, 0.1),
      cuts = init_cuts(dd$ipos24[surv_idx]) + rnorm(1, 0, 0.1)
    )
  }
  
  fit <- mod$sample(
    data = stan_data,
    chains = 4,
    parallel_chains = 4,
    iter_warmup = 1000,
    iter_sampling = 1000,
    seed = 2026,
    adapt_delta = 0.95,
    refresh = 0,
    show_messages = FALSE,
    show_exceptions = FALSE,
    init = init_bayes
  )
  
  # eta_0 and eta_1 are P(alive at 24 weeks, IPOS <= y) under each arm;
  # delta is their difference (KSC minus usual care) at each threshold.
  
  res <- as.data.table(
    fit$summary(
      variables = c(
        "eta_0",
        "eta_1",
        "delta",
        "death_0",
        "death_1",
        "delta_death"
      ),
      mean = mean,
      sd = sd,
      lower = ~ quantile(.x, 0.025),
      upper = ~ quantile(.x, 0.975)
    )
  )
  
  diag <- as.data.table(fit$diagnostic_summary())
  
  param <- as.data.table(fit$summary(
    variables = c(
      "alpha_s", "beta_s_A", "beta_s_x",
      "beta_y_A", "beta_y_x", "cuts"
    )
  ))
  
  diag_summary <- param[, .(
    max_rhat = max(rhat),
    min_ess_bulk = min(ess_bulk),
    min_ess_tail = min(ess_tail)
  )]
  
  return(list(
    fit = fit,
    estimates = res,
    diagnostics = diag,
    convergence = diag_summary
  ))
  
}
