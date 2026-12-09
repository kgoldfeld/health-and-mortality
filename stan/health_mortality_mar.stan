
// Joint health and mortality model with missing 24-week IPOS outcomes.
// Survival at 24 weeks is modeled for all participants. Among survivors,
// ordered-probit models describe IPOS at 12 and 24 weeks. The 24-week
// model conditions on 12-week IPOS, supporting inference under MAR
// when 24-week outcomes are missing among survivors.
//
// Generated quantities report baseline-standardized probabilities of
// being alive at 24 weeks with IPOS at or below each score threshold,
// along with treatment differences and mortality probabilities.

data {

  int<lower=1> N;
  int<lower=1> Ns;
  int<lower=1> No;
  int<lower=2> K;

  array[N] int<lower=0, upper=1> A;
  array[N] int<lower=0, upper=1> S;

  vector[N] x;

  // All 24-week survivors versus those with observed 24-week IPOS.
  array[Ns] int<lower=1, upper=N> surv_idx;
  array[No] int<lower=1, upper=N> obs_idx;

  array[Ns] int<lower=1, upper=K> l_ord;
  array[No] int<lower=1, upper=K> y_ord;

  // Centered/scaled 12-week IPOS for observed outcomes and the full
  // score grid used to integrate over 12-week IPOS for missing outcomes.
  vector[No] l_obs;
  vector[K] l_grid;

  // Empirical baseline-IPOS distribution used for standardization.
  int<lower=1> Nx;
  vector[Nx] x_grid;
  simplex[Nx] x_weight;
}

parameters {

  // Survival model

  real alpha_s;
  real beta_s_A;
  real beta_s_x;

  // 12-week IPOS model

  real beta_l_A;
  real beta_l_x;

  ordered[K - 1] cuts_l;

  // 24-week IPOS model

  real beta_y_A;
  real beta_y_x;
  real beta_y_l;

  ordered[K - 1] cuts;
}

model {

  // Survival priors

  alpha_s  ~ normal(0, 2);
  beta_s_A ~ normal(0, 1);
  beta_s_x ~ normal(0, 1);

  // 12-week IPOS priors

  beta_l_A ~ normal(0, 1);
  beta_l_x ~ normal(0, 1);

  cuts_l ~ normal(0, 5);

  // 24-week IPOS priors

  beta_y_A ~ normal(0, 1);
  beta_y_x ~ normal(0, 1);
  beta_y_l ~ normal(0, 1);

  cuts ~ normal(0, 5);

  // Survival likelihood: everyone

  for (i in 1:N) {

    S[i] ~ bernoulli_logit(
      alpha_s +
      beta_s_A * A[i] +
      beta_s_x * x[i]
    );
  }

  // 12-week IPOS likelihood among those alive at 24 weeks.
  // This models the intermediate score distribution in the survivor group.

  for (j in 1:Ns) {

    int i = surv_idx[j];

    l_ord[j] ~ ordered_probit(
      beta_l_A * A[i] +
      beta_l_x * x[i],
      cuts_l
    );
  }

  // Observed 24-week IPOS depends on 12-week IPOS, treatment, and baseline.
  // MAR requires missingness at 24 weeks to be independent of the unobserved
  // outcome conditional on these observed predictors among survivors.

  for (j in 1:No) {

    int i = obs_idx[j];

    y_ord[j] ~ ordered_probit(
      beta_y_A * A[i] +
      beta_y_x * x[i] +
      beta_y_l * l_obs[j],
      cuts
    );
  }
}

generated quantities {

  // eta_a[k] = P(alive at 24 weeks, IPOS <= threshold k | arm a).
  // delta is the KSC-minus-usual-care contrast at each threshold.

  vector[K] eta_0 = rep_vector(0, K);
  vector[K] eta_1 = rep_vector(0, K);
  vector[K] delta;

  real death_0;
  real death_1;
  real delta_death;

  for (a in 0:1) {

    vector[K] eta = rep_vector(0, K);

    for (i in 1:Nx) {

      real xi = x_grid[i];

      real ps;
      real ml;
      real my;

      vector[K] cdf_l;
      vector[K] pmf_l;

      vector[K] cdf_y = rep_vector(0, K);

      // Probability of survival

      ps = inv_logit(
        alpha_s +
        beta_s_A * a +
        beta_s_x * xi
      );

      // 12-week IPOS linear predictor

      ml = beta_l_A * a + beta_l_x * xi;

      // 12-week IPOS cumulative probabilities

      for (k in 1:(K - 1)) {
        cdf_l[k] = Phi(cuts_l[k] - ml);
      }

      cdf_l[K] = 1;

      // Convert CDF to probability mass function

      pmf_l[1] = cdf_l[1];

      for (k in 2:K) {
        pmf_l[k] = cdf_l[k] - cdf_l[k - 1];
      }

      // Average the predicted 24-week IPOS CDF over the modeled distribution
      // of 12-week IPOS among 24-week survivors (rather than imputing a
      // single intermediate score).

      for (l in 1:K) {

        my = beta_y_A * a +
             beta_y_x * xi +
             beta_y_l * l_grid[l];

        for (k in 1:(K - 1)) {

          cdf_y[k] += pmf_l[l] *
                      Phi(cuts[k] - my);
        }
      }

      cdf_y[K] = 1;

      // Multiply the conditional IPOS CDF by survival probability,
      // then average over the empirical baseline-IPOS distribution.

      eta += x_weight[i] * ps * cdf_y;
    }

    if (a == 0) {
      eta_0 = eta;
    } else {
      eta_1 = eta;
    }
  }

  delta = eta_1 - eta_0;

  // At the maximum IPOS threshold, the joint probability equals survival.
  death_0 = 1 - eta_0[K];
  death_1 = 1 - eta_1[K];

  delta_death = death_1 - death_0;
}

