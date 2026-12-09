# Data-generating process for the joint health and mortality examples.
#
# Simulates a two-arm randomized trial with IPOS scores at baseline, 12 weeks,
# and 24 weeks, and vital status at 12 and 24 weeks. An optional missingness
# mechanism removes some 24-week IPOS observations among survivors.
#
# Dependencies: simstudy, data.table.
# Main function: sim_survival_pro().

library(simstudy)
library(data.table)

# Outcome-generating definitions (simstudy).
# A is assigned 1:1. Higher severity worsens both survival and baseline IPOS.
# IPOS values are rounded and restricted to the integer range 0--45.
# Treatment effects on survival are specified on the log-odds scale;
# treatment effects on follow-up IPOS are additive (before rounding).

def <-
  defData(varname = "A", formula = "1;1", dist = "trtAssign") |>
  defData(varname = "severity", formula = 0, variance = 1, dist = "normal") |>
  defData(
    varname = "ipos_raw", 
    formula = "15 + 5 * severity",
    variance = 16
  ) |>
  defData(
    varname = "ipos0", 
    formula = "round(pmin(45, pmax(0, ipos_raw)), 0)", 
    dist = "nonrandom"
  ) |>
  
  # Survival at 12 weeks, followed by an additional survival indicator
  # used to construct 24-week vital status. The product ensures that
  # someone who dies before 12 weeks cannot be alive at 24 weeks.
  
  defData(
    varname = "alive12",
    formula = "2.9 + ..trt_surv12 * A - 0.45 * severity",
    dist = "binary",
    link = "logit"
  ) |>
  defData(
    varname = "alive24_u",
    formula = "1.75 + ..trt_surv24 * A - 0.5 * severity",
    dist = "binary",
    link = "logit"
  ) |>
  defData(
    varname = "alive24",
    formula = "alive12 * alive24_u",
    dist = "nonrandom"
  ) |>
  
  # A shared patient-level effect induces correlation between the
  # 12- and 24-week IPOS outcomes. Scores are undefined after death.

  defData(varname = "b", formula = 0, variance = 36) |>
  defData(
    varname = "ipos12_raw", 
    formula = " 12 + 0.50 * (ipos0 - 15) + ..trt_ipos12 * A + b",
    variance = 16
  ) |>
  defData(
    varname = "ipos12", 
    formula = "ifelse(alive12 == 0, NA_real_, round(pmin(45, pmax(0, ipos12_raw)), 0))",
    dist = "nonrandom"
  ) |>
  defData(
    varname = "ipos24_raw", 
    formula = " 12 + 0.50 * (ipos0 - 15) + ..trt_ipos24 * A + b",
    variance = 16
  ) |>
  defData(
    varname = "ipos24",
    formula = "ifelse(alive24 == 0, NA_real_, round(pmin(45, pmax(0, ipos24_raw)), 0))",
    dist = "nonrandom"
  )

# Missingness mechanism for 24-week IPOS among patients alive at week 24.
# The probability of missingness depends on treatment, observed 12-week IPOS,
# and their interaction; conditional on these observed quantities, it does
# not depend on the unobserved 24-week IPOS (a MAR mechanism).

def_r <- defMiss(
  varname = "ipos24",
  formula = paste(
    "-1.6",
    "+ 0.40 * (ipos12 - 12)",
    "- 0.35 * A * (ipos12 - 12)"
  ),
  logit.link = TRUE
)

# Simulate a two-arm trial with mortality and longitudinal IPOS outcomes.
#
# Arguments:
#   n_per_arm:   Number of randomized participants per treatment arm.
#   trt_surv12:  Treatment coefficient in the week-12 survival logit model.
#   trt_surv24:  Treatment coefficient in the second survival indicator's
#                logit model (combined with alive12 to obtain alive24).
#   trt_ipos12:  Additive treatment effect on latent week-12 IPOS score.
#   trt_ipos24:  Additive treatment effect on latent week-24 IPOS score.
#   missingness: If TRUE, impose MAR missingness on IPOS at 24 weeks
#                among participants alive at that time (default FALSE).
#   seed:        Optional random seed for reproducibility.
#
# Returns:
#   data.table with id, treatment assignment A (0 = usual care, 1 = KSC),
#   descriptive arm label, severity, baseline IPOS (ipos0), survival indicators
#   alive12 and alive24, and follow-up scores ipos12 and ipos24. IPOS after
#   death is NA; with missingness = TRUE, additional ipos24 values are NA.
#
# Notes:
#   Survival and IPOS depend on a common baseline severity variable.
#   Repeated IPOS scores also share the individual random effect b.

sim_survival_pro <- function(
    n_per_arm,
    trt_surv12,
    trt_surv24,
    trt_ipos12,
    trt_ipos24,
    missingness = FALSE,
    seed = NULL
) {
  
  if (!is.null(seed)) set.seed(seed)
  
  n <- 2L * n_per_arm
  dd <- genData(n, def)
  
  dd <- dd[, .(
    id, A,
    arm = ifelse(A == 1, "KSC", "Usual care"),
    severity, ipos0,
    alive12, alive24,
    ipos12, ipos24
  )]
  
  # Apply missingness only to survivors, without changing vital status.
  
  if (missingness == TRUE) {
    
    dd_alive <- dd[alive24 == 1]
    missMat <- genMiss(dd_alive, def_r, idvars = "id")
    
    dd[missMat[ipos24 == 1], on = "id", ipos24 := NA_real_]
  }
  
  dd[]
}

