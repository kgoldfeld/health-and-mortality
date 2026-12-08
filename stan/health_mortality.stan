data {
  int<lower=1> N;
  int<lower=1> Ns;
  int<lower=2> K;
  array[N] int<lower=0, upper=1> A;
  array[N] int<lower=0, upper=1> S;
  vector[N] x;                    // centered baseline IPOS / 5
  array[Ns] int<lower=1, upper=N> surv_idx;
  array[Ns] int<lower=1, upper=K> y_ord;
  array[K] int<lower=0, upper=K> cut_idx;
}

parameters {
  real alpha_s;
  real beta_s_A;
  real beta_s_x;
  real beta_y_A;
  real beta_y_x;
  ordered[K-1] cuts;
}

model {
  // Moderately regularizing working priors; inspect sensitivity later.
  
  alpha_s  ~ normal(1, 2);
  beta_s_A ~ normal(0, 1);
  beta_s_x ~ normal(0, 1);
  beta_y_A ~ normal(0, 1);
  beta_y_x ~ normal(0, 1);
  cuts     ~ normal(0, 5);

  for (i in 1:N) {
    S[i] ~ bernoulli_logit(alpha_s + beta_s_A * A[i] + beta_s_x * x[i]);
  }
  for (j in 1:Ns) {
    int i = surv_idx[j];
    y_ord[j] ~ ordered_probit(beta_y_A * A[i] + beta_y_x * x[i], cuts);
  }
}
generated quantities {
  vector[46] eta_0;
  vector[46] eta_1;
  vector[46] delta;
  vector[46] alive_above_0;
  vector[46] alive_above_1;
  real death_0;
  real death_1;
  real survival_0;
  real survival_1;
  real delta_death;

  // For category k, joint[k+1] = Pr(alive, ordinal Y <= k).
  // joint[1] is below the smallest observed score.
  
  vector[K+1] joint_0 = rep_vector(0, K+1);
  vector[K+1] joint_1 = rep_vector(0, K+1);
  real sum_s0 = 0;
  real sum_s1 = 0;

  for (i in 1:N) {
    real ps0 = inv_logit(alpha_s + beta_s_x * x[i]);
    real ps1 = inv_logit(alpha_s + beta_s_A + beta_s_x * x[i]);
    real my0 = beta_y_x * x[i];
    real my1 = beta_y_A + beta_y_x * x[i];
    sum_s0 += ps0;
    sum_s1 += ps1;

    for (k in 1:(K-1)) {
      joint_0[k+1] += ps0 * Phi(cuts[k] - my0);
      joint_1[k+1] += ps1 * Phi(cuts[k] - my1);
    }
  }

  survival_0 = sum_s0 / N;
  survival_1 = sum_s1 / N;
  death_0 = 1 - survival_0;
  death_1 = 1 - survival_1;
  joint_0[K+1] = sum_s0;
  joint_1[K+1] = sum_s1;
  joint_0 /= N;
  joint_1 /= N;

  for (j in 1:46) {
    // cut_idx[j] counts the observed score categories <= j - 1.
    eta_0[j] = joint_0[cut_idx[j] + 1];
    eta_1[j] = joint_1[cut_idx[j] + 1];
    delta[j] = eta_1[j] - eta_0[j];
    alive_above_0[j] = survival_0 - eta_0[j];
    alive_above_1[j] = survival_1 - eta_1[j];
  }
  
  delta_death = death_1 - death_0;
}
