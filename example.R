library(simstudy)
library(data.table)
library(cmdstanr)
library(posterior)
library(ggplot2)
library(patchwork)

mod <- cmdstan_model("stan/health_mortality.stan")
mod_mar <- cmdstan_model("stan/health_mortality_mar.stan")

source("R/dgp_definitions.R")
source("R/bayes_est.R")
source("R/bayes_est_mar.R")
source("R/four_panel_plot.R")

# scenario: competing

args_competing <- list(
  n_per_arm = 250,
  trt_surv12 = -0.20,
  trt_surv24 = -0.45,
  trt_ipos12 = -1.0,
  trt_ipos24 = -2.0,
  seed = 1234
)

# scenario: aligned

args_aligned <- list(
  n_per_arm = 250,
  trt_surv12 = 0.35,
  trt_surv24 = 0.70,
  trt_ipos12 = -1.0,
  trt_ipos24 = -3.0,
  seed = 1234
)

scenarios <- list(
  aligned = args_aligned,
  competing = args_competing
)

type <- "aligned"  # "aligned" or "competing"

args <- scenarios[[type]]

dx_full <- do.call(
  sim_survival_pro,
  c(args, list(missingness = FALSE))
)

dx_miss <- do.call(
  sim_survival_pro,
  c(args, list(missingness = TRUE))
)

fit_full <- bayes_est(dx_full)
four_panel(fit_full$fit)

fit_miss <- bayes_est_mar(dx_miss)
four_panel(fit_miss$fit)



