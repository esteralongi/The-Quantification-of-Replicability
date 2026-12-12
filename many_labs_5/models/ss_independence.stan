// RepliBayes independence-limit model (model_independence.stan) written on the
// sufficient statistics of a two-group design (x = 0/1), intercepts unconstrained,
// as ss_hierarchical.stan. The between-study scales are fixed (passed as data),
// so the study-specific effects are (almost) independent.
data {
  int<lower=1> S;
  vector<lower=0>[S] n0;
  vector<lower=0>[S] n1;
  vector[S] ybar0;
  vector[S] ybar1;
  vector<lower=0>[S] ss;
  real<lower=1> nu;

  real prior_mu_beta;   real<lower=0> prior_scale_beta;
  real prior_mu_alpha;  real<lower=0> prior_scale_alpha;
  real prior_mu_sig;    real<lower=0> prior_scale_sig;

  real<lower=0> prior_tau_beta_fixed;
  real<lower=0> prior_tau_alpha_fixed;
  real<lower=0> prior_tau_sig_fixed;
}
parameters {
  real          mu_beta;
  real          mu_alpha;
  real<lower=0> mu_sig;
  vector[S]          z_beta;
  vector[S]          alpha;
  vector<lower=0>[S] sigma;
}
transformed parameters {
  vector[S] beta = mu_beta + prior_tau_beta_fixed * z_beta;
}
model {
  mu_beta  ~ student_t(nu, prior_mu_beta,  prior_scale_beta);
  mu_alpha ~ student_t(nu, prior_mu_alpha, prior_scale_alpha);
  mu_sig   ~ student_t(nu, prior_mu_sig,   prior_scale_sig);

  z_beta ~ student_t(nu, 0, 1);
  alpha  ~ student_t(nu, mu_alpha, prior_tau_alpha_fixed);
  sigma  ~ student_t(nu, mu_sig, prior_tau_sig_fixed);
  target += -S * student_t_lccdf(0 | nu, mu_sig, prior_tau_sig_fixed);

  for (s in 1:S)
    target += -(n0[s] + n1[s]) * log(sigma[s])
              - (ss[s] + n0[s] * square(ybar0[s] - alpha[s])
                       + n1[s] * square(ybar1[s] - alpha[s] - beta[s])) / (2 * square(sigma[s]));
}
