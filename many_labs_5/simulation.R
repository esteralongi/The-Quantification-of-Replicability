# payne_simulation_calibration.R

library(RepliBayes); library(rstan); library(dplyr); library(metafor); library(ggplot2)
options(mc.cores = parallel::detectCores()); rstan_options(auto_write = TRUE)

EPS <- 0.2; K <- 3; M <- 2; SEED <- 42
ITER_FIT <- 3000                      # ground-truth fit
ITER_SIM <- 4000                      # each simulated refit
R        <- 30                        # replicates per level
LEVELS   <- c(low = 0.10, medium = 0.50, high = 0.90)
VARY     <- c("tau_beta", "tau_alpha", "tau_sig")
OUT_CSV  <- "results/payne_simulation_calibration.csv"
TAX      <- "results/payne_direct_taxonomy_tau-italy_mu-sceptical.csv"   # real-data prior + posterior
RUN_SIM  <- TRUE     # set TRUE to (re)run the simulation; FALSE just redraws the figure

# data, Italian prior, model: exactly as payne_direct_taxonomy.R
raw <- read.csv("data/ml5_single_effects.csv", stringsAsFactors = FALSE)
to_r <- function(metric, value, reverse) {
  r <- case_when(metric %in% c("pseudo R2", "eta sq") ~ sqrt(value),
                 metric %in% c("d", "g") ~ value / sqrt(value^2 + 4), TRUE ~ value)
  ifelse(reverse == "yes", -r, r)
}
all_ml5 <- raw %>% mutate(r = to_r(ES.Metric, Value, Reverse),
                          t = r * sqrt(N - 2) / sqrt(1 - r^2), d = 2 * t / sqrt(N))
dat <- all_ml5 %>% filter(Study == "Payne", Version %in% c("Original", "Revised")) %>%
  mutate(study = ifelse(Version == "Original", "Original", Site)) %>%
  arrange(Version != "Original", Site) %>% select(study, r, N, d)
S <- nrow(dat)

ita   <- all_ml5 %>% filter(Study == "Payne", Version %in% c("RP:P", "RP:P2015")) %>% mutate(vd = 4 / N)
tau_it <- sqrt(rma(d, vd, data = ita, method = "REML")$tau2)
S_TAU <- tau_it / qt(0.75, 3)
pr <- list(nu = 3, mu_beta = 0, scale_beta = 0.5, mu_alpha = 0, scale_alpha = 1,
           mu_sig = 1, scale_sig = 0.5, mu_tau_beta = 0, scale_tau_beta = S_TAU,
           mu_tau_alpha = 0, scale_tau_alpha = 0.1, mu_tau_sig = 0, scale_tau_sig = 0.1)


if (RUN_SIM) {
  cat("Payne studies (O=1 ...", S, "):\n"); print(dat)
  mod_h <- stan_model("models/ss_hierarchical.stan")
  ss_data <- function(stats) c(
    list(S = stats$S, n0 = as.array(stats$n0), n1 = as.array(stats$n1),
         ybar0 = as.array(stats$ybar0), ybar1 = as.array(stats$ybar1), ss = as.array(stats$ss),
         nu = pr$nu, prior_mu_beta = pr$mu_beta, prior_scale_beta = pr$scale_beta,
         prior_mu_alpha = pr$mu_alpha, prior_scale_alpha = pr$scale_alpha,
         prior_mu_sig = pr$mu_sig, prior_scale_sig = pr$scale_sig),
    list(prior_mu_tau_beta = pr$mu_tau_beta, prior_scale_tau_beta = pr$scale_tau_beta,
         prior_mu_tau_alpha = pr$mu_tau_alpha, prior_scale_tau_alpha = pr$scale_tau_alpha,
         prior_mu_tau_sig = pr$mu_tau_sig, prior_scale_tau_sig = pr$scale_tau_sig))
  beta_list <- function(fit, n) { arr <- rstan::extract(fit, pars = "beta", permuted = FALSE)
  lapply(seq_len(n), function(s) arr[, , sprintf("beta[%d]", s)]) }
  par_lab <- function(b_new) { b_new <- as.vector(b_new)
  tibble::tibble(metric = c("P_pos_par", "P_neg_par", "P_null_par"),
                 estimate = c(mean(b_new > EPS), mean(b_new < -EPS), mean(abs(b_new) <= EPS))) }
  
  is_ok <- function(fit) { sm <- summary(fit)$summary
  rstan::get_num_divergent(fit) == 0 &&
    max(sm[, "Rhat"], na.rm = TRUE) < 1.02 && min(sm[, "n_eff"], na.rm = TRUE) > 100 }
  fit_sim <- function(stats, seed) {
    for (it in c(ITER_SIM, 2 * ITER_SIM)) {
      fitr <- sampling(mod_h, data = ss_data(stats), chains = 4, iter = it, seed = seed,
                       refresh = 0, control = list(adapt_delta = 0.99, max_treedepth = 18))
      if (is_ok(fitr)) return(list(fit = fitr, ok = TRUE))
    }
    list(fit = fitr, ok = FALSE)
  }
  
  obs_stats <- list(S = S, n0 = dat$N %/% 2, n1 = dat$N - dat$N %/% 2,
                    ybar0 = rep(0, S), ybar1 = dat$d, ss = dat$N - 2)
  fh0  <- sampling(mod_h, data = ss_data(obs_stats), chains = 4, iter = ITER_FIT, seed = SEED,
                   refresh = 0, control = list(adapt_delta = 0.99, max_treedepth = 18))
  post <- rstan::extract(fh0)
  mu_b_real <- mean(post$mu_beta); b_s_real <- colMeans(post$beta)
  mu_a_real <- mean(post$mu_alpha); a_s_real <- colMeans(post$alpha)
  mu_s_real <- mean(post$mu_sig);  sig_s_real <- colMeans(post$sigma)
  nu <- pr$nu
  placement <- seq(0.10, 0.90, length.out = S)
  tau_prior <- list(tau_beta  = c(pr$mu_tau_beta,  pr$scale_tau_beta),
                    tau_alpha = c(pr$mu_tau_alpha, pr$scale_tau_alpha),
                    tau_sig   = c(pr$mu_tau_sig,   pr$scale_tau_sig))
  
  truth_for <- function(vary, tau_val) {
    a_s <- a_s_real; b_s <- b_s_real; sig_s <- sig_s_real
    if (vary == "tau_beta")  b_s   <- mu_b_real + tau_val * qt(placement, df = nu)
    if (vary == "tau_alpha") a_s   <- mu_a_real + tau_val * qt(placement, df = nu)
    if (vary == "tau_sig")   sig_s <- qt_trunc_scaled_vec(placement, nu, mu_s_real, tau_val)
    list(a_s = a_s, b_s = b_s, sig_s = sig_s)
  }
  simulate_ss <- function(a_s, b_s, sig_s) {
    n0 <- dat$N %/% 2; n1 <- dat$N - n0
    ybar0 <- ybar1 <- ssq <- numeric(S)
    for (s in seq_len(S)) {
      y0 <- rnorm(n0[s], a_s[s], sig_s[s]); y1 <- rnorm(n1[s], a_s[s] + b_s[s], sig_s[s])
      ybar0[s] <- mean(y0); ybar1[s] <- mean(y1)
      ssq[s]   <- sum((y0 - mean(y0))^2) + sum((y1 - mean(y1))^2)
    }
    list(S = S, n0 = n0, n1 = n1, ybar0 = ybar0, ybar1 = ybar1, ss = ssq)
  }
  
  run_cell <- function(vary, lvl, p) {
    tau_val <- qt_trunc_scaled_vec(p, nu, tau_prior[[vary]][1], tau_prior[[vary]][2])
    tr <- truth_for(vary, tau_val)
    message(sprintf("[%s] vary=%s level=%s: tau_val=%.4g ; %d replicates",
                    format(Sys.time(), "%H:%M:%S"), vary, lvl, tau_val, R))
    mats <- vector("list", R); ok <- logical(R); nm <- NULL
    for (r in seq_len(R)) {
      set.seed(SEED + r)
      fc <- fit_sim(simulate_ss(tr$a_s, tr$b_s, tr$sig_s), SEED + r)
      fitr <- fc$fit; ok[r] <- fc$ok
      mu_r <- rstan::extract(fitr, pars = "mu_beta", permuted = FALSE)[, , "mu_beta"]
      met  <- replication_ess(beta_list(fitr, S), generative_beta = mu_r, eps = EPS,
                              consensus_level = K, min_corroborating = M)
      b_new <- RepliBayes:::.predict_new_study_ic(fitr, nu = pr$nu, seed = SEED + 1000L + r)
      par   <- par_lab(b_new)                                  # prediction P_{r,S+1}
      ms    <- setNames(c(met$estimate, par$estimate), c(met$metric, par$metric))
      if (is.null(nm)) nm <- names(ms)
      mats[[r]] <- ms[nm]
    }
    mats_ok <- mats[ok]; n_used <- length(mats_ok)
    if (n_used == 0) { value <- rep(NA_real_, length(nm)); mcse <- rep(NA_real_, length(nm)) }
    else { Mok <- do.call(rbind, mats_ok)
    value <- colMeans(Mok, na.rm = TRUE); mcse <- apply(Mok, 2, sd, na.rm = TRUE) / sqrt(n_used) }
    tibble::tibble(vary = vary, level = lvl, pctl = p, tau_val = tau_val, metric = nm,
                   value = as.numeric(value), mcse = as.numeric(mcse), n_used = n_used)
  }
  
  dir.create("results", showWarnings = FALSE)
  simrun <- tibble::tibble()
  for (vary in VARY) {
    for (li in seq_along(LEVELS)) simrun <- bind_rows(simrun, run_cell(vary, names(LEVELS)[li], LEVELS[[li]]))
    write.csv(simrun, OUT_CSV, row.names = FALSE)             # incremental save after each component
    message(sprintf("  -> wrote %s after vary=%s", OUT_CSV, vary))
  }
}

# figure
ord <- c("P_overall_3","P_pos_3","P_neg_3","P_null_3","P_non_null_3",
         "P_cond_O1_m2","P_cond_O2_m2","P_cond_O3_m2","P_cond_O4_m2","P_cond_O5_m2",
         "P_beta",
         "P_gen_overall_3","P_gen_pos_3","P_gen_neg_3","P_gen_null_3","P_gen_non_null_3",
         "P_c_pos_3","P_c_neg_3","P_c_null_3",
         "P_pos_par","P_neg_par","P_null_par")              
nice <- c(
  P_overall_3="P['overall,'*3]", P_pos_3="P['pos,'*3]", P_neg_3="P['neg,'*3]",
  P_null_3="P['null,'*3]", P_non_null_3="P['non-null,'*3]",
  P_cond_O1_m2="P['cond|O=1,k=3']", P_cond_O2_m2="P['cond|O=2,k=3']", P_cond_O3_m2="P['cond|O=3,k=3']",
  P_cond_O4_m2="P['cond|O=4,k=3']", P_cond_O5_m2="P['cond|O=5,k=3']",
  P_beta="P[beta]",
  P_gen_overall_3="P['gen,overall,'*3]", P_gen_pos_3="P['gen,pos,'*3]", P_gen_neg_3="P['gen,neg,'*3]",
  P_gen_null_3="P['gen,null,'*3]", P_gen_non_null_3="P['gen,non-null,'*3]",
  P_c_pos_3="P['c,pos,'*3]", P_c_neg_3="P['c,neg,'*3]", P_c_null_3="P['c,null,'*3]",
  P_pos_par="P['pos,S+1']", P_neg_par="P['neg,S+1']", P_null_par="P['null,S+1']")

sim <- read.csv(OUT_CSV, stringsAsFactors = FALSE)
lev <- c(low = "Low heterogeneity", medium = "Medium heterogeneity", high = "High heterogeneity")
sim2 <- sim %>% filter(level %in% names(lev)) %>%
  transmute(vary, series = unname(lev[level]), metric,
            value, lo = value - 1.96 * mcse, hi = value + 1.96 * mcse)

tax <- read.csv(TAX, stringsAsFactors = FALSE) %>%
  filter(branch %in% c("hierarchical", "prospective (parameter)"))   # posterior + prior, incl. prediction
pp0 <- bind_rows(
  tax %>% transmute(series = "Prior",     metric, value = prior,    lo = prior,    hi = prior),
  tax %>% transmute(series = "Posterior", metric, value = estimate, lo = estimate, hi = estimate))
pp <- bind_rows(lapply(VARY, function(v) mutate(pp0, vary = v)))      # same in every panel

df <- bind_rows(sim2, pp) %>% filter(metric %in% ord)
df$metric <- factor(df$metric, levels = ord)
df$series <- factor(df$series, levels = c(unname(lev), "Prior", "Posterior"))
df$vary   <- factor(df$vary,   levels = VARY)
df <- df %>% arrange(vary, series, metric)      

cols <- c("Low heterogeneity" = "#9ecae1", "Medium heterogeneity" = "#4292c6",
          "High heterogeneity" = "#08519c", "Prior" = "grey60", "Posterior" = "black")
het  <- names(cols)[1:3]
panel_lab <- c(tau_beta  = "bold(A)*':'~'effect heterogeneity'~(tau[beta])",
               tau_alpha = "bold(B)*':'~'intercept heterogeneity'~(tau[alpha])",
               tau_sig   = "bold(C)*':'~'residual-scale heterogeneity'~(tau[sigma])")

g <- ggplot(df, aes(metric, value, colour = series, group = series)) +
  geom_ribbon(data = subset(df, series %in% het),
              aes(ymin = lo, ymax = hi, fill = series), colour = NA, alpha = 0.25) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.1) +
  facet_grid(vary ~ ., labeller = labeller(vary = as_labeller(panel_lab, label_parsed))) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_fill_manual(values = cols[het], guide = "none") +
  scale_x_discrete(labels = function(b) parse(text = nice[b])) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1)) +
  labs(x = NULL, y = "probability of replication") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top",
        legend.text  = element_text(size = 11),
        axis.title   = element_text(size = 12),
        axis.text.y  = element_text(size = 10),
        axis.text.x  = element_text(angle = 45, hjust = 1, size = 10),
        strip.text   = element_text(hjust = 0, size = 11),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95", colour = NA),
        plot.margin = margin(5, 10, 10, 5))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/simulation_combined.pdf", g, width = 10.5, height = 8.2)
ggsave("figures/simulation_combined.png", g, width = 10.5, height = 8.2, dpi = 200)
cat("Written figures/simulation_combined.{pdf,png}\n")
