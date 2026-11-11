data {
  int<lower=1> N;
  int<lower=1> K;
  int<lower=1,upper=K> county[N];
  vector<lower=0>[N] age;
  vector[N] cover10;
  vector[N] y;
  real c;
  int<lower=1> G;
  int<lower=1,upper=G> landscape[N];
  vector[G] reference_location;
  vector<lower=0>[G] reference_scale;
  vector<lower=1>[G] reference_df;
  int<lower=0,upper=1> inverse;
  int<lower=0,upper=1> use_cover;
  real alpha_mean;
  real<lower=0> alpha_sd;
  real<lower=0> beta_sd;
  real<lower=0> county_sd_prior;
  real<lower=0> sigma_prior;
}
parameters {
  real alpha;
  real beta_raw;
  real<lower=0> county_sd;
  vector[K] county_z;
  real<lower=0> sigma;
  vector<lower=0>[G] delta_U;
}
transformed parameters {
  real beta = use_cover * beta_raw;
  vector[K] county_u = county_sd * county_z;
  vector[N] mu;
  vector[G] U = rep_vector(c,G) + delta_U;
  vector<lower=0>[G] theta;
  for(g in 1:G) {
    if(inverse == 1) theta[g] = 100/U[g];
    else theta[g] = U[g]/100;
  }
  for (n in 1:N) {
    real rate = exp(alpha + beta * cover10[n] + county_u[county[n]]);
    mu[n] = c + (U[landscape[n]]-c) * (-expm1(-rate * age[n]));
  }
}
model {
  alpha ~ normal(alpha_mean, alpha_sd);
  beta_raw ~ normal(0, beta_sd);
  county_sd ~ normal(0, county_sd_prior);
  county_z ~ std_normal();
  sigma ~ normal(0, sigma_prior);
  for(g in 1:G) {
    target += student_t_lpdf(theta[g] | reference_df[g],reference_location[g],reference_scale[g]);
    if(inverse == 1) target += log(100.0)-2*log(U[g]);
    else target += -log(100.0);
  }
  y ~ normal(mu, sigma);
}
generated quantities {
  vector[N] log_lik;
  for (n in 1:N) log_lik[n] = normal_lpdf(y[n] | mu[n], sigma);
}
