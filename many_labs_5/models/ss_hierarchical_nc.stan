// NON-CENTRED version of ss_hierarchical.stan for the intercepts: alpha_s = mu_alpha +
// tau_alpha * z_alpha_s. Same statistical model, different parametrization (only to help
// the sampler when tau_alpha is close to zero). Everything else is identical.
//
// RepliBayes hierarchical model (model_hierarchical.stan) written on the
// sufficient statistics of a two-group design (x = 0/1): the likelihood
// sum_i log N(y_i | alpha_s + beta_s x_i, sigma_s) is written with
// (n0, n1, ybar0, ybar1, ss), ss = within-group sum of squares.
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

  real prior_mu_tau_beta;   real<lower=0> prior_scale_tau_beta;
  real prior_mu_tau_alpha;  real<lower=0> prior_scale_tau_alpha;
  real prior_mu_tau_sig;    real<lower=0> prior_scale_tau_sig;
}
parameters {
  real          mu_beta;
  real          mu_alpha;
  real<lower=0> mu_sig;
  real<lower=0> tau_beta;
  real<lower=0> tau_alpha;
  real<lower=0> tau_sig;
  vector[S]          z_beta;
  vector[S]          z_alpha;
  vector<lower=0>[S] sigma;
}
transformed parameters {
  vector[S] beta  = mu_beta  + tau_beta  * z_beta;
  vector[S] alpha = mu_alpha + tau_alpha * z_alpha;
}
model {
  mu_beta  ~ student_t(nu, prior_mu_beta,  prior_scale_beta);
  mu_alpha ~ student_t(nu, prior_mu_alpha, prior_scale_alpha);
  mu_sig   ~ student_t(nu, prior_mu_sig,   prior_scale_sig);

  tau_beta  ~ student_t(nu, prior_mu_tau_beta,  prior_scale_tau_beta);
  tau_alpha ~ student_t(nu, prior_mu_tau_alpha, prior_scale_tau_alpha);
  tau_sig   ~ student_t(nu, prior_mu_tau_sig,   prior_scale_tau_sig);

  z_beta ~ student_t(nu, 0, 1);
  z_alpha ~ student_t(nu, 0, 1);
  sigma  ~ student_t(nu, mu_sig, tau_sig);
  target += -S * student_t_lccdf(0 | nu, mu_sig, tau_sig);

  for (s in 1:S)
    target += -(n0[s] + n1[s]) * log(sigma[s])
              - (ss[s] + n0[s] * square(ybar0[s] - alpha[s])
                       + n1[s] * square(ybar1[s] - alpha[s] - beta[s])) / (2 * square(sigma[s]));
}
