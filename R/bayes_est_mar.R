# Bayesian estimation of joint health and mortality probabilities when
# 24-week IPOS is missing for some participants known to be alive.
#
# Dependencies: data.table, cmdstanr.
# Main function: bayes_est_mar().
# Requires a compiled CmdStanR model named mod_mar.

library(data.table)
library(cmdstanr)

# Initialize ordered-probit cutpoints from empirical score frequencies.
# A small pseudocount keeps the cutpoints strictly ordered even when
# some IPOS categories are absent from the observed data.

init_cuts <- function(y, scores = 0:45, pseudo = 0.25) {
  
  counts <- tabulate(
    match(y[!is.na(y)], scores),
    nbins = length(scores)
  )
  
  probs <- (counts + pseudo) /
    (sum(counts) + pseudo * length(scores))
  
  qnorm(head(cumsum(probs), -1))
}

# Estimate joint survival--IPOS probabilities under MAR using 12-week IPOS
# to inform missing 24-week outcomes among participants alive at 24 weeks.
#
# Arguments:
#   dd: Patient-level data with A (0 = usual care, 1 = KSC), alive24,
#       ipos0, ipos12, and ipos24. The 12-week IPOS must be observed
#       for participants alive at 24 weeks; ipos24 may be missing.
#
# Returns:
#   fit:         CmdStanMCMC object containing posterior draws.
#   estimates:   Posterior means, SDs, and 95% credible intervals for
#                joint probabilities, contrasts, and mortality.
#   diagnostics: HMC diagnostic summary.
#   convergence: R-hat and effective sample size summaries for selected
#                parameters.
#
# Notes:
#   Missing 24-week IPOS values are assumed MAR conditional on treatment,
#   baseline IPOS, and observed 12-week IPOS. Estimates are standardized
#   over the empirical baseline IPOS distribution.

bayes_est_mar <- function(dd) {
  
  # All 24-week survivors contribute intermediate IPOS information;
  # only those with observed 24-week IPOS contribute final scores.

  surv_idx <- which(dd$alive24 == 1L)
  
  obs_idx <- which(
    dd$alive24 == 1L & !is.na(dd$ipos24)
  )
  
  scores <- 0:45
  
  x <- (dd$ipos0 - mean(dd$ipos0)) / 5
  
  # The distinct baseline values and their empirical frequencies are used
  # for posterior standardization rather than assuming a covariate model.

  dx <- data.table(x = x)[, .N, keyby = x]
  
  stan_data <- list(
    N = nrow(dd),
    Ns = length(surv_idx),
    No = length(obs_idx),
    K = length(scores),
    
    A = as.integer(dd$A),
    S = as.integer(dd$alive24),
    x = x,
    
    surv_idx = as.integer(surv_idx),
    obs_idx = as.integer(obs_idx),
    
    l_ord = as.integer(
      match(dd$ipos12[surv_idx], scores)
    ),
    
    y_ord = as.integer(
      match(dd$ipos24[obs_idx], scores)
    ),
    
    l_obs = (dd$ipos12[obs_idx] - 12) / 5,
    l_grid = (scores - 12) / 5,
    
    Nx = nrow(dx),
    x_grid = dx$x,
    x_weight = dx$N / nrow(dd)
  )
  
  # Separate empirical cutpoint initializations are used for 12- and
  # 24-week IPOS; a common random shift preserves each set's ordering.

  init_mar <- function() {
    list(
      alpha_s = qlogis(mean(stan_data$S)) + rnorm(1, 0, 0.1),
      beta_s_A = rnorm(1, 0, 0.1),
      beta_s_x = rnorm(1, 0, 0.1),
      
      beta_l_A = rnorm(1, 0, 0.1),
      beta_l_x = rnorm(1, 0, 0.1),
      cuts_l = init_cuts(dd$ipos12[surv_idx]) + rnorm(1, 0, 0.1),
      
      beta_y_A = rnorm(1, 0, 0.1),
      beta_y_x = rnorm(1, 0, 0.1),
      beta_y_l = rnorm(1, 0, 0.1),
      cuts = init_cuts(dd$ipos24[obs_idx]) + rnorm(1, 0, 0.1)
    )
  }
  
  fit <- mod_mar$sample(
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
    init = init_mar
  )
  
  # eta_0 and eta_1 are the probabilities of being alive with IPOS <= y;
  # delta is the KSC-minus-usual-care contrast at each threshold.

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
