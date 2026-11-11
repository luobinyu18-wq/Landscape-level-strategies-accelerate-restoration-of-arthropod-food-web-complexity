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
  matrix[G,J] a;
  matrix[G,J] c;
  real<lower=0> county_prior_scale;
}
parameters {
  matrix<lower=0,upper=1>[G,J] b_unit;
  vector<lower=0>[G] mu_b;
  vector<lower=0>[G] sigma_b;
  matrix<lower=0>[G,J] sigma_y;
  real<lower=0> tau;
  vector[K] county_z;
}
transformed parameters {
  matrix<lower=0>[G,J] b;
  vector[K] county_u = tau * county_z;
  vector[N] mu;
  vector<lower=0>[N] observation_sd;
  for (g in 1:G) {
    for (j in 1:J) {
      b[g,j] = mu_b[g] - sigma_b[g] * inv_Phi(Phi(mu_b[g]/sigma_b[g]) * b_unit[g,j]);
    }
  }
  for (n in 1:N) {
    real rate = b[landscape[n],attribute[n]] * exp(county_u[county[n]]);
    mu[n] = c[landscape[n],attribute[n]] + a[landscape[n],attribute[n]] * (-expm1(-rate * age[n]));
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
  y ~ normal(mu,observation_sd);
}
