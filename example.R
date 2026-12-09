# Reproduce the joint health and mortality examples.
# Run from the root of the health-and-mortality RStudio project.
# Requires CmdStan and the R packages loaded below.

library(simstudy)
library(data.table)
library(cmdstanr)
library(posterior)
library(ggplot2)
library(patchwork)

# Compile the complete-outcome and MAR Stan models.

mod <- cmdstan_model("stan/health_mortality.stan")
mod_mar <- cmdstan_model("stan/health_mortality_mar.stan")

source("R/dgp_definitions.R")
source("R/bayes_est.R")
source("R/bayes_est_mar.R")
source("R/four_panel_plot.R")

# Competing scenario: treatment improves IPOS but reduces survival.

args_competing <- list(
  n_per_arm = 250,
  trt_surv12 = -0.20,
  trt_surv24 = -0.45,
  trt_ipos12 = -1.0,
  trt_ipos24 = -2.0,
  seed = 1234
)

# Aligned scenario: treatment improves IPOS and survival.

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

# Select which scenario to illustrate.

type <- "competing"  # "aligned" or "competing"

args <- scenarios[[type]]

# Generate the same underlying trial with complete and MAR-missing
# 24-week IPOS outcomes; missingness is imposed only among survivors.

dx_full <- do.call(
  sim_survival_pro,
  c(args, list(missingness = FALSE))
)

dx_miss <- do.call(
  sim_survival_pro,
  c(args, list(missingness = TRUE))
)

# Fit each model to its corresponding dataset and draw the four panels.

fit_full <- bayes_est(dx_full)
four_panel(fit_full$fit)

fit_miss <- bayes_est_mar(dx_miss)
four_panel(fit_miss$fit)



