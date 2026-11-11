data {
  int<lower=1> N;
  int<lower=1> G;
  array[N] int<lower=1, upper=G> group;
  vector[N] y;
}
parameters {
  vector[G] b;
  real<lower=0> total_sd;
  real<lower=0, upper=pi()/2> angle;
}
transformed parameters {
  real<lower=0> plot_sd = total_sd * sin(angle);
  real<lower=0> residual_sd = total_sd * cos(angle);
}
model {
                                                                    
  target += cauchy_lpdf(plot_sd | 0, 1) + log(2);
  target += student_t_lpdf(residual_sd | 3, 0, 2.5) + log(2);
                                                              
  target += log(total_sd);
                                                                       
                                                                           
  for (i in 1:N) y[i] ~ normal(b[group[i]], total_sd);
}
generated quantities {
  real high_minus_low = b[2] - b[1];
}
