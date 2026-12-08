library(simstudy)
library(data.table)

### DGP definitions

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
  # defData(varname = "b", formula = 0, variance = 9) |>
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

def_r <- defMiss(
  varname = "ipos24",
  formula = paste(
    "-1.6",
    "+ 0.40 * (ipos12 - 12)",
    "- 0.35 * A * (ipos12 - 12)"
  ),
  logit.link = TRUE
)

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
  
  if (missingness == TRUE) {
    
    dd_alive <- dd[alive24 == 1]
    missMat <- genMiss(dd_alive, def_r, idvars = "id")
    
    dd[missMat[ipos24 == 1], on = "id", ipos24 := NA_real_]
  }
  
  dd[]
}

