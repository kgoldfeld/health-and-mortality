library(data.table)
library(cmdstanr)

file.exists("stan/health_mortality_mar.stan")
mod_mar <- cmdstan_model("stan/health_mortality_mar.stan")

init_cuts <- function(y, scores = 0:45, pseudo = 0.25) {
  
  counts <- tabulate(
    match(y[!is.na(y)], scores),
    nbins = length(scores)
  )
  
  probs <- (counts + pseudo) /
    (sum(counts) + pseudo * length(scores))
  
  qnorm(head(cumsum(probs), -1))
}

bayes_est_mar <- function(dd) {
  
  surv_idx <- which(dd$alive24 == 1L)
  
  obs_idx <- which(
    dd$alive24 == 1L & !is.na(dd$ipos24)
  )
  
  scores <- 0:45
  
  x <- (dd$ipos0 - mean(dd$ipos0)) / 5
  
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



