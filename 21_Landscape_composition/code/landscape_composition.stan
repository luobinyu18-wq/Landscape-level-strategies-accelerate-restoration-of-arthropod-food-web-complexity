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
  vector[J] c;
  vector[N] cover10;
  vector[N] shrub_share_z;
  vector[N] river_share_z;
  vector[N] elevation_z;
  int<lower=0,upper=1> use_composition;
  matrix[G,J] reference_location;
  matrix<lower=0>[G,J] reference_scale;
  vector<lower=1>[G] reference_df;
  int<lower=0,upper=1> inverse[J];
}
parameters {
  vector[J] alpha;
  vector[J] beta_cover;
  vector[J] beta_shrub;
  vector[J] beta_river;
  vector[J] beta_elevation;
  matrix<lower=0>[G,J] sigma_y;
  real<lower=0> tau;
  vector[K] county_z;
  matrix<lower=0>[G,J] delta_U;
}
transformed parameters {
  vector[K] county_u = tau * county_z;
  matrix[G,J] U;
  matrix<lower=0>[G,J] theta;
  vector[N] mu;
  vector<lower=0>[N] observation_sd;
  for (g in 1:G) for (j in 1:J) {
    U[g,j] = c[j] + delta_U[g,j];
    if (inverse[j] == 1) theta[g,j] = 100 / U[g,j];
    else theta[g,j] = U[g,j] / 100;
  }
  for (n in 1:N) {
    int j = attribute[n];
    real rate = exp(alpha[j] + beta_cover[j] * cover10[n]
      + use_composition * (beta_shrub[j] * shrub_share_z[n]
      + beta_river[j] * river_share_z[n])
      + beta_elevation[j] * elevation_z[n] + county_u[county[n]]);
    mu[n] = c[j] + (U[landscape[n],j] - c[j]) * (-expm1(-rate * age[n]));
    observation_sd[n] = sigma_y[landscape[n],j];
  }
}
model {
  alpha ~ normal(log(0.03),1.5);
  beta_cover ~ normal(0,0.5);
  beta_shrub ~ normal(0,0.5);
  beta_river ~ normal(0,0.5);
  beta_elevation ~ normal(0,0.5);
  to_vector(sigma_y) ~ normal(0,30);
  tau ~ normal(0,0.5);
  county_z ~ std_normal();
  for (g in 1:G) for (j in 1:J) {
    target += student_t_lpdf(theta[g,j] | reference_df[g],reference_location[g,j],reference_scale[g,j]);
    if (inverse[j] == 1) target += log(100.0) - 2*log(U[g,j]);
    else target += -log(100.0);
  }
  y ~ normal(mu,observation_sd);
}
