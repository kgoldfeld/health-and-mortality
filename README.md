# Health and Mortality

**Bayesian estimation and visualization of joint mortality and health outcomes**

This repository illustrates a practical approach to comparing treatment strategies when a health outcome is defined only for participants who survive to a specified assessment time. A survivor-only comparison can be difficult to interpret when treatment also influences mortality. Rather than assigning a score to death, we estimate the probability of **being alive with a health outcome at or below a specified threshold**.

The example uses IPOS (Integrated Palliative Care Outcome Scale) scores at 24 weeks, for which lower scores represent less symptom burden. The conceptual approach applies more broadly to ordered health outcomes, but the **current implementation is specific to IPOS scores 0–45 and the supplied trial structure**. This is research code accompanying a methodological manuscript, **not an R package**.

## Estimand

Let \(S^a=1\) indicate being alive at the assessment time under treatment strategy \(a\), and let \(Y^a\) denote the health outcome among survivors. The target quantity at threshold \(y\) is

$$
\eta_a(y)=\Pr(S^a=1,\,Y^a\le y),
\qquad
\Delta(y)=\eta_1(y)-\eta_0(y).
$$

At the maximum possible score, the joint probability equals the probability of survival. Treatment contrasts are defined for the randomized population; the cumulative health-outcome distributions among survivors are descriptive and do not generally identify causal effects among a common survivor population.

## What the code does

- **Simulates** two-arm trials with baseline, 12-week, and 24-week IPOS scores and binary mortality at each follow-up.
- **Fits** a baseline-adjusted Bayesian model for 24-week survival and ordinal IPOS among observed survivors.
- **Fits** a longitudinal Bayesian model that uses 12-week IPOS to account for missing 24-week IPOS under a missing-at-random (MAR) assumption among survivors.
- **Summarizes** posterior joint probabilities, treatment contrasts, mortality probabilities, and sampler diagnostics.
- **Plots** four complementary views: (A) mortality by strategy, (B) symptom burden among survivors, (C) joint probability of survival and IPOS ≤ threshold, and (D) the treatment difference in the joint probability.

## Repository contents

```text
health-and-mortality/
├── README.md
├── example.R
├── R/
│   ├── dgp_definitions.R
│   ├── bayes_est.R
│   ├── bayes_est_mar.R
│   └── four_panel_plot.R
└── stan/
    ├── health_mortality.stan
    └── health_mortality_mar.stan
```

The two `.stan` source files should be placed in the `stan/` directory; **compiled Stan executables are not needed in Git**. The Stan source files are not included in the accompanying documentation-only bundle and are intentionally left unchanged for later documentation.

## Requirements

- R and an installed CmdStan toolchain
- R packages: `cmdstanr`, `posterior`, `data.table`, `simstudy`, `ggplot2`, `patchwork`

Install the ordinary CRAN packages with:

```r
install.packages(c("posterior", "data.table", "simstudy", "ggplot2", "patchwork"))
```

For CmdStanR and CmdStan installation, follow the [CmdStanR documentation](https://mc-stan.org/cmdstanr/). Verify that `cmdstanr::cmdstan_path()` points to your installation. Compilation requires an appropriate C++ toolchain.

## Run the example

Open the `health-and-mortality` RStudio project, or set the working directory to the repository root, and run:

```r
source("example.R")
```

The example sources the R functions, compiles both Stan programs, simulates a trial, and produces four-panel plots for (1) complete outcome ascertainment and (2) an analysis with incomplete final IPOS under MAR. It defaults to the **competing-outcomes** scenario; change `scenario <- "competing"` to `scenario <- "aligned"` to explore the second illustration.

The default simulations use 250 participants per arm. Each Bayesian fit runs four chains with 1,000 warmup and 1,000 post-warmup iterations per chain; sampling can take time and requires CmdStan installation. The code fixes the sampler seed and simulation seed for illustration, although empirical cutpoint initializations receive chain-specific random perturbations.

You can also call the steps individually:

```r
source("R/dgp_definitions.R")
source("R/bayes_est.R")
source("R/bayes_est_mar.R")
source("R/four_panel_plot.R")

d <- sim_survival_pro(
  n_per_arm = 250,
  trt_surv12 = -0.20,
  trt_surv24 = -0.45,
  trt_ipos12 = -1,
  trt_ipos24 = -2,
  missingness = FALSE,
  seed = 1234
)

result <- bayes_est(d)
result$estimates
result$convergence
four_panel(result$fit)
```

## Inputs and outputs

`sim_survival_pro()` returns a `data.table` containing treatment assignment (`A`, coded 0/1), survival indicators (`alive12`, `alive24`), baseline IPOS (`ipos0`), and follow-up IPOS (`ipos12`, `ipos24`). IPOS is undefined after death and represented as `NA`. With `missingness = TRUE`, additional final IPOS observations are set to missing among survivors.

`bayes_est()` expects `A`, `alive24`, `ipos0`, and `ipos24`. Its complete-data interpretation requires final IPOS for all 24-week survivors; with missing final outcomes it produces an **available-case analysis**, which can be biased under informative missingness.

`bayes_est_mar()` additionally uses `ipos12` and requires that the intermediate score be observed for all 24-week survivors. It models the intermediate score and marginalizes over its treatment-specific distribution to recover the marginal final-outcome estimand under the stated MAR and positivity assumptions.

Both fitting functions return:

| Element | Contents |
| --- | --- |
| `fit` | CmdStanMCMC object, including posterior draws |
| `estimates` | Posterior summaries of joint curves, contrasts, and mortality quantities |
| `diagnostics` | Per-chain divergences, maximum-treedepth hits, and E-BFMI |
| `convergence` | Maximum R-hat and minimum bulk/tail ESS among selected model parameters (the MAR script currently checks the survival and final-outcome parameters, not the intermediate-outcome parameters) |

The `four_panel()` function takes the returned `fit` and produces a `patchwork` figure; its credible intervals for the contrast are **pointwise**, not simultaneous bands.

## Notes and limitations

- The illustrated outcome scale is **46 categories (IPOS 0–45)**, with 45 ordered-probit cutpoints; this version is not yet a general-purpose framework for arbitrary health scales.
- The Bayesian estimators are model-based and depend on the conditional survival and ordinal-outcome specifications and their priors.
- MAR is an untestable assumption. The longitudinal model also assumes complete ascertainment of the intermediate outcome among final-assessment survivors.
- A joint probability display does not itself assign patient preferences to mortality versus levels of health or functioning.
- The four-panel figures demonstrate interpretation; they have not been formally evaluated for communication effectiveness.
- The included scripts demonstrate individual examples; they do **not** reproduce the complete HPC operating-characteristics simulation study.

## Citation

Manuscript details and citation will be added when available.
