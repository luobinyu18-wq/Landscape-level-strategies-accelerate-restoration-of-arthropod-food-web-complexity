data {
  int<lower=1> N;
  int<lower=1> J;
  int<lower=1> G;
  int<lower=1> K;
  int<lower=1,upper=J> attribute[N];
  int<lower=1,upper=G> landscape[N];
  int<lower=1,upper=K> county[N];
  vector<lower=0>[N] age;
  vector[N] y;
  matrix[G,J] c;
  matrix<lower=0>[G,J] reference_location;
  matrix<lower=0>[G,J] reference_scale;
  vector<lower=1>[G] reference_df;
  int<lower=0,upper=1> inverse[J];
  real<lower=0> county_prior_scale;
  int<lower=1> F;
  int<lower=0,upper=F> free_index[G,J];
  matrix<lower=0>[G,J] fixed_U;
}
transformed data {
  int used[F];
  for (f in 1:F) used[f] = 0;
  for (g in 1:G) {
    for (j in 1:J) {
      if (free_index[g,j] == 0) {
        if (reference_scale[g,j] != 0)
          reject("Only zero-scale targets can be fixed.");
        if (fixed_U[g,j] <= c[g,j])
          reject("Fixed target must exceed its own initial value.");
      } else {
        if (reference_scale[g,j] <= 0)
          reject("Every free target must have positive reference scale.");
        used[free_index[g,j]] += 1;
      }
    }
  }
  for (f in 1:F) {
    if (used[f] != 1) reject("Every free target parameter must be mapped once.");
  }
}
parameters {
  matrix<lower=0,upper=1>[G,J] b_unit;
  vector<lower=0>[G] mu_b;
  vector<lower=0>[G] sigma_b;
  matrix<lower=0>[G,J] sigma_y;
  real<lower=0> tau;
  vector[K] county_z;
  vector<lower=0>[F] delta_U_free;
}
transformed parameters {
  matrix<lower=0>[G,J] b;
  vector[K] county_u = tau * county_z;
  matrix[G,J] U;
  matrix<lower=0>[G,J] theta;
  vector[N] mu;
  vector<lower=0>[N] observation_sd;
  for (g in 1:G) {
    for (j in 1:J) {
      if (free_index[g,j] == 0) U[g,j] = fixed_U[g,j];
      else U[g,j] = c[g,j] + delta_U_free[free_index[g,j]];
      if (inverse[j] == 1) theta[g,j] = 100 / U[g,j];
      else theta[g,j] = U[g,j] / 100;
      b[g,j] = mu_b[g] - sigma_b[g] * inv_Phi(Phi(mu_b[g]/sigma_b[g]) * b_unit[g,j]);
    }
  }
  for (n in 1:N) {
    real rate = b[landscape[n],attribute[n]] * exp(county_u[county[n]]);
    mu[n] = c[landscape[n],attribute[n]]
      + (U[landscape[n],attribute[n]] - c[landscape[n],attribute[n]]) * (-expm1(-rate * age[n]));
    observation_sd[n] = sigma_y[landscape[n],attribute[n]];
  }
}
model {
  for (g in 1:G) target += J * normal_lcdf(mu_b[g]/sigma_b[g] | 0,1);
  mu_b ~ normal(0.05,0.02);
  sigma_b ~ cauchy(0,0.01);
  to_vector(sigma_y) ~ normal(0,30);
  tau ~ normal(0,county_prior_scale);
  county_z ~ std_normal();
  for (g in 1:G) {
    for (j in 1:J) {
      if (free_index[g,j] > 0) {
        target += student_t_lpdf(theta[g,j] | reference_df[g], reference_location[g,j], reference_scale[g,j]);
        if (inverse[j] == 1) target += log(100.0) - 2 * log(U[g,j]);
        else target += -log(100.0);
      }
    }
  }
  y ~ normal(mu,observation_sd);
}
