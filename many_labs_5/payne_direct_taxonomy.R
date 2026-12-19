# payne_direct_taxonomy.R

library(RepliBayes)
library(rstan)
library(dplyr)
library(metafor)
source("fit_cache.R")   # shared fit cache: fit each (study,prior) once, reuse everywhere
options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)

EPS  <- 0.2
K    <- 3
M    <- 2
ITER <- 3000; SEED <- 42   # Payne main (italy) converges at 3000 (R-hat<=1.02); the loo column reuses Table 1's 6000 fit from the cache

# data
raw <- read.csv("data/ml5_single_effects.csv",
                stringsAsFactors = FALSE)
to_r <- function(metric, value, reverse) {
  r <- case_when(metric %in% c("pseudo R2", "eta sq") ~ sqrt(value),
                 metric %in% c("d", "g") ~ value / sqrt(value^2 + 4),
                 TRUE ~ value)
  ifelse(reverse == "yes", -r, r)
}
all_ml5 <- raw %>% mutate(r = to_r(ES.Metric, Value, Reverse),
                          t = r * sqrt(N - 2) / sqrt(1 - r^2), d = 2 * t / sqrt(N))
dat <- all_ml5 %>% filter(Study == "Payne", Version %in% c("Original", "Revised")) %>%
  mutate(study = ifelse(Version == "Original", "Original", Site)) %>%
  arrange(Version != "Original", Site) %>% select(study, r, N, d)
S <- nrow(dat)
cat("Study order (O = 1 ...", S, "):\n"); print(dat)

# prior   (main column = loo_ml5, same as Table 1; override with PRIOR <- "italy"/"weak"/"holzmeister" for the SI sensitivity columns)
PRIOR <- if (exists("PRIOR")) PRIOR else "italy"
ita <- all_ml5 %>% filter(Study == "Payne", Version %in% c("RP:P", "RP:P2015")) %>% mutate(vd = 4 / N)
tau_it <- sqrt(rma(d, vd, data = ita, method = "REML")$tau2)
tau_ml5 <- all_ml5 %>% filter(Version %in% c("RP:P", "Revised"), Study != "Payne") %>%
  mutate(vd = 4 / N) %>% group_by(Study) %>%
  group_modify(~ tibble(tau = sqrt(rma(d, vd, data = .x, method = "REML")$tau2))) %>% ungroup()
S_TAU <- switch(PRIOR,
                italy   = tau_it / qt(0.75, 3),
                loo_ml5 = unname(quantile(tau_ml5$tau[tau_ml5$Study != "Payne"], 0.9)) / qt(0.95, 3),
                weak    = 0.5,
                holzmeister = 0.06 / qt(0.75, 3))
cat("Prior on tau_beta:", PRIOR, "-> half-t_3(0,", round(S_TAU, 3), "); tau_IT =", round(tau_it, 3), "\n")
# prior on the generative parameter
PRIOR_MU <- if (exists("PRIOR_MU")) PRIOR_MU else "sceptical"
mu_it <- unname(rma(d, vd, data = ita, method = "REML")$b[1])
MU_LOC   <- switch(PRIOR_MU, sceptical = 0, wide = 0, italy = mu_it)
MU_SCALE <- switch(PRIOR_MU, sceptical = 0.5, wide = 1, italy = 0.5)
cat("Prior on mu_beta:", PRIOR_MU, "-> t_3(", round(MU_LOC, 3), ",", MU_SCALE, "); mu_IT =", round(mu_it, 3), "\n")
pr <- list(nu = 3, mu_beta = MU_LOC, scale_beta = MU_SCALE, mu_alpha = 0, scale_alpha = 1,
           mu_sig = 1, scale_sig = 0.5,
           mu_tau_beta = 0, scale_tau_beta = S_TAU,
           mu_tau_alpha = 0, scale_tau_alpha = 0.1, mu_tau_sig = 0, scale_tau_sig = 0.1)
tau_fixed <- c(beta  = qt_trunc_scaled_vec(0.999, 3, 0, 0.5),
               alpha = qt_trunc_scaled_vec(0.999, 3, 0, 0.1),
               sig   = qt_trunc_scaled_vec(0.999, 3, 0, 0.1))
cat("tau_beta prior scale (hierarchical):", round(pr$scale_tau_beta, 3),
    "; tau fixed in the independence limit:", round(tau_fixed, 2), "\n")

# models
mod_h <- stan_model("models/ss_hierarchical.stan")
mod_i <- stan_model("models/ss_independence.stan")
sd_base <- function(dd) list(S = nrow(dd), n0 = as.array(dd$N / 2), n1 = as.array(dd$N / 2),
                             ybar0 = as.array(rep(0, nrow(dd))), ybar1 = as.array(dd$d),
                             ss = as.array(dd$N - 2), nu = pr$nu,
                             prior_mu_beta = pr$mu_beta, prior_scale_beta = pr$scale_beta,
                             prior_mu_alpha = pr$mu_alpha, prior_scale_alpha = pr$scale_alpha,
                             prior_mu_sig = pr$mu_sig, prior_scale_sig = pr$scale_sig)
fit_h <- function(dd) sampling(mod_h, data = c(sd_base(dd), list(
  prior_mu_tau_beta = pr$mu_tau_beta, prior_scale_tau_beta = pr$scale_tau_beta,
  prior_mu_tau_alpha = pr$mu_tau_alpha, prior_scale_tau_alpha = pr$scale_tau_alpha,
  prior_mu_tau_sig = pr$mu_tau_sig, prior_scale_tau_sig = pr$scale_tau_sig)),
  chains = 4, iter = ITER, seed = SEED, refresh = 0,
  control = list(adapt_delta = 0.99, max_treedepth = 18))
fit_i <- function(dd) sampling(mod_i, data = c(sd_base(dd), list(
  prior_tau_beta_fixed = tau_fixed[["beta"]], prior_tau_alpha_fixed = tau_fixed[["alpha"]],
  prior_tau_sig_fixed = tau_fixed[["sig"]])),
  chains = 4, iter = ITER, seed = SEED, refresh = 0,
  control = list(adapt_delta = 0.99, max_treedepth = 15))
beta_list <- function(fit, n) {
  arr <- rstan::extract(fit, pars = "beta", permuted = FALSE)
  lapply(seq_len(n), function(s) arr[, , sprintf("beta[%d]", s)])
}

# hierarchical model and independence limit
fh <- fit_or_load(fit_key("Payne", PRIOR, PRIOR_MU), function() fit_h(dat))
fi <- fit_or_load(fit_key("Payne-indep", "fixed", PRIOR_MU), function() fit_i(dat))
mu <- rstan::extract(fh, pars = "mu_beta", permuted = FALSE)[, , "mu_beta"]
met_h <- replication_ess(beta_list(fh, S), generative_beta = mu, eps = EPS,
                         consensus_level = K, min_corroborating = M)
met_i <- replication_ess(beta_list(fi, S), generative_beta = NULL, eps = EPS,
                         consensus_level = K, min_corroborating = M)
# prediction of a new study: conclusion of a new laboratory
n_new      <- round(median(dat$N[-1]))
PROB_CONCL <- 0.8
new_lab <- function(b_new, n = n_new, seed = SEED + 5L) {
  b_new <- as.vector(b_new); se <- 2 / sqrt(n)
  set.seed(seed)
  b_hat <- b_new + rnorm(length(b_new), 0, se)
  p_pos <- pt((b_hat - EPS) / se, n - 2); p_neg <- pt((-EPS - b_hat) / se, n - 2)
  p_nul <- 1 - p_pos - p_neg
  ev <- list(P_pos_p = p_pos >= PROB_CONCL, P_null_p = p_nul >= PROB_CONCL,
             P_neg_p = p_neg >= PROB_CONCL)
  N <- length(b_new)
  dplyr::bind_rows(lapply(names(ev), function(m) {
    k <- sum(ev[[m]]); p <- k / N
    tibble::tibble(metric = m, estimate = p, mcse = sqrt(p * (1 - p) / N),
                   n_event = k, n_draws = N)
  }))
}
b_new_draws <- RepliBayes:::.predict_new_study_ic(fh, nu = pr$nu, seed = SEED + 1L)
met_pro <- new_lab(b_new_draws)
# prediction of a new study: effect of a new laboratory
par_lab <- function(b_new) {
  b_new <- as.vector(b_new); N <- length(b_new)
  ev <- list(P_pos_par = b_new > EPS, P_null_par = abs(b_new) <= EPS, P_neg_par = b_new < -EPS)
  dplyr::bind_rows(lapply(names(ev), function(m) {
    k <- sum(ev[[m]]); p <- k / N
    tibble::tibble(metric = m, estimate = p, mcse = sqrt(p * (1 - p) / N),
                   n_event = k, n_draws = N)
  }))
}
met_par <- par_lab(b_new_draws)
cat("\nNew laboratory, parameter level: probability that its true effect is in each region\n")
print(as.data.frame(met_par[, c("metric", "estimate")]), digits = 2, row.names = FALSE)
write.csv(new_lab(RepliBayes:::.predict_new_study_ic(fh, nu = pr$nu, seed = SEED + 1L), n = 400),
          "results/payne_new_lab_n400.csv", row.names = FALSE)
cat("\nNew laboratory with n =", n_new, ": probability of each conclusion\n")
print(as.data.frame(met_pro[, c("metric", "estimate")]), digits = 2, row.names = FALSE)
f_ev  <- fit_or_load(fit_key("Payne-rep", PRIOR, PRIOR_MU), function() fit_h(dat[-1, ]))
f_obs <- fit_or_load(fit_key("Payne-orig-indep", "fixed", PRIOR_MU), function() fit_i(dat[1, , drop = FALSE]))
a_hat <- RepliBayes:::.predict_new_study_ic(f_ev, nu = pr$nu, seed = SEED)
a_obs <- rstan::extract(f_obs, pars = "beta", permuted = FALSE)[, , "beta[1]"]
met_retro <- predictive_retro(a_obs, a_hat, EPS)
# prediction of a new study from the replications only
met_par_rep <- par_lab(a_hat)
cat("\nNew laboratory, parameter level, from the replications only (y_{-1}):\n")
print(as.data.frame(met_par_rep[, c("metric", "estimate")]), digits = 2, row.names = FALSE)
dir.create("results", showWarnings = FALSE)
write.csv(met_par_rep, sprintf("results/payne_new_lab_param_replications_tau-%s_mu-%s.csv", PRIOR, PRIOR_MU),
          row.names = FALSE)

cat("max Rhat (hierarchical):", round(max(summary(fh)$summary[, "Rhat"], na.rm = TRUE), 3),
    "; divergent:", sum(rstan::get_divergent_iterations(fh)), "\n")

# table for the figure
fmt <- function(tab, branch) {
  tab %>% mutate(
    branch = branch,
    conditional = grepl("^P_cond|^P_c_", metric),
    report = case_when(n_event == 0 & n_draws > 0 ~ paste0("<", format(signif(3 / n_draws, 1), scientific = FALSE)),
                       n_event == n_draws & n_draws > 0 ~ sprintf(">%.3f", floor((1 - 3 / n_draws) * 1000) / 1000),
                       estimate >= 0.995 ~ sprintf("%.3f", estimate),
                       estimate >= 0.01 ~ sprintf("%.2f", estimate),
                       TRUE ~ sapply(estimate, function(e) format(signif(e, 2), scientific = FALSE))),
    dagger = conditional & n_draws < 30,
    report = ifelse(dagger, paste0(report, "$^{\\dagger}$"), report),
    tikz_fill = pmax(8, round(100 * ifelse(is.na(estimate), 0, estimate))),
    tikz_text = ifelse(!is.na(estimate) & estimate >= 0.55, "heatW", "heatB")) %>%
    select(branch, metric, estimate, mcse, n_event, n_draws, report, dagger, tikz_fill, tikz_text)
}
tree <- bind_rows(fmt(met_i, "independence"), fmt(met_h, "hierarchical"),
                  fmt(met_pro, "prospective"), fmt(met_par, "prospective (parameter)"),
                  fmt(met_retro, "retrospective (target: original)"))
options(width = 200)
print(as.data.frame(tree), row.names = FALSE, digits = 3)

dir.create("results", showWarnings = FALSE)
write.csv(tree, sprintf("results/payne_direct_taxonomy_tau-%s_mu-%s.csv", PRIOR, PRIOR_MU), row.names = FALSE)

# probabilities under the prior alone
NP <- 50000L; set.seed(SEED)
draw_mu  <- function(n) pr$mu_beta + pr$scale_beta * rt(n, df = pr$nu)
draw_tau <- function(n) rtrunc_t_pos(n, pr$nu, pr$mu_tau_beta, pr$scale_tau_beta)
col1 <- function(x) matrix(x, ncol = 1L)
mu_p <- draw_mu(NP); tau_p <- draw_tau(NP)
pri_h <- replication_ess(lapply(seq_len(S), function(s) col1(mu_p + tau_p * rt(NP, pr$nu))),
                         generative_beta = col1(mu_p), eps = EPS,
                         consensus_level = K, min_corroborating = M)
mu_q <- draw_mu(NP)
pri_i <- replication_ess(lapply(seq_len(S), function(s) col1(mu_q + tau_fixed[["beta"]] * rt(NP, pr$nu))),
                         generative_beta = NULL, eps = EPS,
                         consensus_level = K, min_corroborating = M)
# leave-one-out replicability
b_pred <- col1(draw_mu(NP) + draw_tau(NP) * rt(NP, pr$nu))
b_obs  <- col1(draw_mu(NP) + tau_fixed[["beta"]] * rt(NP, pr$nu))
pri_retro <- predictive_retro(b_obs, b_pred, EPS)
# prediction of a new study
b_new_prior <- draw_mu(NP) + draw_tau(NP) * rt(NP, pr$nu)
pri_pro <- new_lab(b_new_prior)
pri_par <- par_lab(b_new_prior)
prior_tab <- bind_rows(fmt(pri_i, "independence"), fmt(pri_h, "hierarchical"),
                       fmt(pri_pro, "prospective"), fmt(pri_par, "prospective (parameter)"),
                       fmt(pri_retro, "retrospective (target: original)")) %>%
  select(branch, metric, prior = estimate, prior_report = report)
tree <- left_join(tree, prior_tab, by = c("branch", "metric"))
write.csv(tree, sprintf("results/payne_direct_taxonomy_tau-%s_mu-%s.csv", PRIOR, PRIOR_MU), row.names = FALSE)

# fill the figure template
key   <- c(independence = "ind", hierarchical = "hier", prospective = "pro",
           "prospective (parameter)" = "par",
           "retrospective (target: original)" = "retro")
undag <- function(x) gsub("$^{\\dagger}$", "^{\\dagger}", x, fixed = TRUE)
txt <- paste(readLines("templates/fig5_taxonomy_payne_template.tex"), collapse = "\n")
for (i in seq_len(nrow(tree))) {
  id  <- paste0(key[[tree$branch[i]]], ":", tree$metric[i])
  sty <- if (is.na(tree$estimate[i]))
    "fill=black!3, text=black!55, postaction={pattern=north east lines, pattern color=black!22}"
  else sprintf("text=%s, fill=DeepBlue!%d", ifelse(tree$tikz_text[i] == "heatW", "white", "black"),
               as.integer(tree$tikz_fill[i]))
  txt <- gsub(paste0("@@", id, "@@"), sty, txt, fixed = TRUE)
  if (!is.na(tree$estimate[i]) && startsWith(tree$report[i], "<"))
    txt <- gsub(paste0("=##", id, "##"), undag(tree$report[i]), txt, fixed = TRUE)
  txt <- gsub(paste0("##", id, "##"), ifelse(is.na(tree$estimate[i]), "\\text{n.a.}", undag(tree$report[i])), txt, fixed = TRUE)
  txt <- gsub(paste0("!!", id, "!!"), undag(tree$prior_report[i]), txt, fixed = TRUE)
}
left <- regmatches(txt, gregexpr("(@@|##|!!)[a-z]+:[A-Za-z0-9_]+(@@|##|!!)", txt))[[1]]
if (length(left)) warning("tokens not filled: ", paste(unique(left), collapse = ", "))
txt <- sub("% TEMPLATE -- filled by payne_direct_taxonomy.R[^\n]*\n[^\n]*\n",
           "% Generated by payne_direct_taxonomy.R from fig5_taxonomy_payne_template.tex\n", txt)
if (PRIOR == "italy" && PRIOR_MU == "sceptical")
  writeLines(txt, "results/fig5_taxonomy_payne.tex")
cat("Written results/fig5_taxonomy_payne.tex\n")

if (!exists("MAKE_FIG") || MAKE_FIG) {
  # posterior distributions of the effects
  library(ggplot2)
  library(tidyr)
  LINE_A <- "#084594"
  DEV <- pdf
  reg3 <- function(x) c(relevant = mean(x > EPS), negligible = mean(abs(x) <= EPS),
                        opposite = mean(x < -EPS))
  
  b_h   <- lapply(beta_list(fh, S), as.vector)
  mu_h  <- as.vector(rstan::extract(fh, pars = "mu_beta", permuted = FALSE)[, , "mu_beta"])
  # new laboratory
  lab_s <- c(sprintf("O = 1  Original (U.S., 2006; N = %d)", dat$N[1]),
             sprintf("O = %d  %s (N = %d)", 2:S, dat$study[-1], dat$N[-1]))
  rows  <- c(lab_s, "Generative effect", "New laboratory (same super-population)")
  draws <- c(b_h, list(mu_h), list(as.vector(b_new_draws)))
  ypos  <- c(rev(seq_len(S)) + 3.2, 2.4, 1.4)
  # region probabilities
  P3      <- t(sapply(draws, reg3))
  main_rg <- colnames(P3)[max.col(P3, ties.method = "first")]
  col_row <- NA_character_
  XL <- c(-1.6, 2.35)
  dens  <- bind_rows(lapply(seq_along(rows), function(i) {
    x  <- draws[[i]]
    dd <- density(x, from = max(quantile(x, .001), XL[1]), to = min(quantile(x, .999), 1.6), n = 256)
    tibble(row = rows[i], y0 = ypos[i], x = dd$x, h = dd$y / max(dd$y) * 0.8,
           fill_col = col_row[i])
  }))
  obs <- dat %>% mutate(y0 = ypos[seq_len(S)], se = 2 / sqrt(N),
                        lo = d - 1.96 * se, hi = d + 1.96 * se)
  # random-effects meta-analysis of the replications
  ma  <- rma(measure = "ZCOR", ri = r, ni = N, data = dat[-1, ], test = "knha")
  r2d <- function(r) 2 * r / sqrt(1 - r^2)
  ma_d <- c(est = r2d(tanh(ma$b[1])), lo = r2d(tanh(ma$ci.lb)), hi = r2d(tanh(ma$ci.ub)))
  # probabilities of the three regions
  ptxt <- tibble(y0 = ypos, lab = sprintf("%.2f  %.2f  %.2f", P3[, 1], P3[, 2], P3[, 3]))
  print(data.frame(row = rows, round(P3, 3), main = main_rg))
  
  pA <- ggplot() +
    annotate("rect", xmin = -EPS, xmax = EPS, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_hline(yintercept = 2.95, colour = "grey70", linewidth = 0.25) +
    geom_line(data = dens, aes(x = x, y = y0 + h, group = row), colour = LINE_A, linewidth = 0.4) +
    geom_segment(data = obs, aes(x = lo, xend = hi, y = y0 - 0.12, yend = y0 - 0.12),
                 linewidth = 0.3, colour = "grey20") +
    geom_point(data = obs, aes(x = d, y = y0 - 0.12), size = 0.8, colour = "grey20") +
    annotate("segment", x = ma_d["lo"], xend = ma_d["hi"], y = 0.6, yend = 0.6,
             linewidth = 0.3, colour = "grey20") +
    annotate("point", x = ma_d["est"], y = 0.6, shape = 23, size = 1.8, fill = "white",
             colour = "grey20") +
    geom_text(data = ptxt, aes(x = 1.62, y = y0 + 0.25, label = lab), hjust = 0, size = 1.9,
              family = "Helvetica", colour = "grey25") +
    annotate("text", x = 1.62, y = max(ypos) + 1.05, hjust = 0, size = 1.9, family = "Helvetica",
             colour = "grey25", label = "orig.  negl.   opp.") +
    annotate("text", x = c(-1.0, 0, 1.0), y = max(ypos) + 1.05, size = 1.9, colour = "grey35",
             family = "Helvetica", label = c("opposite to the original", "negligible",
                                             "original direction")) +
    scale_y_continuous(breaks = c(ypos, 0.6),
                       labels = c(rows, "Meta-analysis of the replications (ML5)"),
                       limits = c(0.1, max(ypos) + 1.35), expand = c(0, 0)) +
    scale_x_continuous(limits = c(-1.6, 2.35), breaks = seq(-1.5, 1.5, 0.5), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = "effect (Cohen's d)", y = NULL) +
    theme_classic(base_size = 7, base_family = "Helvetica") +
    theme(axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
          axis.line.y = element_blank(), axis.ticks.y = element_blank())
  dir.create("figures", showWarnings = FALSE)
  ggsave("figures/fig5_studies.pdf", pA, width = 7.2, height = 2.4, device = DEV)
  ggsave("figures/fig5_studies.png", pA, width = 7.2, height = 2.4, dpi = 600)
  
}