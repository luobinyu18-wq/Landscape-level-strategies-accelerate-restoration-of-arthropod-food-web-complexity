data {
  int<lower=1> N;
  int<lower=1> K;
  int<lower=1> J;
  array[N] int<lower=1,upper=J> county;
  matrix[N,K] X;
  vector[N] y;
  real<lower=0> beta_sd;
}
parameters {
  vector[K] beta;
  vector[J] county_raw;
  real<lower=0> sigma;
  real<lower=0> tau;
}
transformed parameters {
  vector[J] county_intercept = tau * county_raw;
}
model {
  beta ~ normal(0,beta_sd);
  county_raw ~ std_normal();
  sigma ~ normal(0,1);
  tau ~ normal(0,1);
  y ~ normal(X * beta + county_intercept[county],sigma);
}
