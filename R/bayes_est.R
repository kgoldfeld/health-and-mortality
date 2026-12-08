library(data.table)
library(cmdstanr)

file.exists("stan/health_mortality.stan")
mod <- cmdstan_model("stan/health_mortality.stan")

init_cuts <- function(y, scores = 0:45, pseudo = 0.25) {
  
  counts <- tabulate(
    match(y[!is.na(y)], scores),
    nbins = length(scores)
  )
  
  probs <- (counts + pseudo) /
    (sum(counts) + pseudo * length(scores))
  
  qnorm(head(cumsum(probs), -1))
}

bayes_est <- function(dd) {
  
  surv_idx <- which(dd$alive24 == 1L & !is.na(dd$ipos24))
  scores <- 0:45
  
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




