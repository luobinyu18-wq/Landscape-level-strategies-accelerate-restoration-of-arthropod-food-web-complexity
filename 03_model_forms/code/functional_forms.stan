data {
 int<lower=1> N; int<lower=1> J; int<lower=1> G; int<lower=1> K;
 int<lower=1,upper=J> attribute[N];
 int<lower=1,upper=G> landscape[N];
 int<lower=1,upper=K> county[N];
 vector<lower=0>[N] age; vector[N] y;
 matrix[G,J] c;
 matrix<lower=0>[G,J] reference_location;
 matrix<lower=0>[G,J] reference_scale;
 vector<lower=1>[G] reference_df;
 int<lower=0,upper=1> inverse[J];
 real<lower=0> county_prior_scale;
 int<lower=1,upper=3> curve;
}
parameters {
 matrix<lower=0,upper=1>[G,J] b_unit;
 vector<lower=0>[G] mu_b; vector<lower=0>[G] sigma_b;
 matrix<lower=0>[G,J] sigma_y;
 real<lower=0> tau; vector[K] county_z; matrix<lower=0>[G,J] delta_U;
}
transformed parameters {
 matrix<lower=0>[G,J] b;
 vector[K] county_u = tau * county_z;
 matrix[G,J] U = c + delta_U;
 matrix<lower=0>[G,J] theta;
 vector[N] mu; vector<lower=0>[N] observation_sd;
 for(g in 1:G) for(j in 1:J) {
  if(inverse[j]==1) theta[g,j]=100/U[g,j]; else theta[g,j]=U[g,j]/100;
 }
 for(g in 1:G) for(j in 1:J)
  b[g,j]=mu_b[g]-sigma_b[g]*inv_Phi(Phi(mu_b[g]/sigma_b[g])*b_unit[g,j]);
 for(n in 1:N) {
  int g=landscape[n]; int j=attribute[n];
  real rate=b[g,j]*exp(county_u[county[n]]);
  real z=rate*age[n];
  if(curve==1) mu[n]=c[g,j]+(U[g,j]-c[g,j])*(-expm1(-z));
  else if(curve==2) {
   z=z*log((U[g,j]+c[g,j])/c[g,j])/log(2.0);
   mu[n]=U[g,j]*inv_logit(log(c[g,j]/(U[g,j]-c[g,j]))+z);
  } else {
   z=z/log(2.0);
   mu[n]=c[g,j]+(U[g,j]-c[g,j])*z/(1+z);
  }
  observation_sd[n]=sigma_y[g,j];
 }
}
model {
 for(g in 1:G) target += J*normal_lcdf(mu_b[g]/sigma_b[g]|0,1);
 mu_b~normal(0.05,0.02); sigma_b~cauchy(0,0.01);
 to_vector(sigma_y)~normal(0,30);
 tau~normal(0,county_prior_scale); county_z~std_normal();
 for(g in 1:G) for(j in 1:J) {
  target+=student_t_lpdf(theta[g,j]|reference_df[g],reference_location[g,j],reference_scale[g,j]);
  if(inverse[j]==1) target+=log(100.0)-2*log(U[g,j]); else target+=-log(100.0);
 }
 y~normal(mu,observation_sd);
}

