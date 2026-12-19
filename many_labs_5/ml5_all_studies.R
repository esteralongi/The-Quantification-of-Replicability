# ml5_all_studies.R

library(RepliBayes)
library(rstan)
library(dplyr)
library(metafor)
options(mc.cores = parallel::detectCores())
rstan_options(auto_write = TRUE)
source("fit_cache.R")   # shared fit cache: save each study fit so the SI plot (Fig S14) reuses it

EPS  <- 0.2; SEED <- 42; PROB_CONCL <- 0.8
ITER     <- 6000
ITER_MAX <- 24000
RHAT_MAX <- 1.01
ESS_MIN  <- 400

# studies
RUN_STUDIES <- c("Albarracin S5", "Albarracin S7", "Crosby", "Forster", "LoBue",
                 "Payne", "Risen", "Shnabel", "van Dijk", "Vohs")

# hierarchical model (non-centred intercepts for van Dijk et al.)
MODEL_C  <- "models/ss_hierarchical.stan"
MODEL_NC <- "models/ss_hierarchical_nc.stan"
NC_STUDIES <- "van Dijk"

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

# study labels
LABELS <- c("Albarracin S5" = "Albarracin et al., Study 5",
            "Albarracin S7" = "Albarracin et al., Study 7",
            "Crosby"        = "Crosby et al.",
            "Forster"       = "Forster et al.",
            "LoBue"         = "LoBue & DeLoache",
            "Payne"         = "Payne et al.",
            "Risen"         = "Risen & Gilovich",
            "Shnabel"       = "Shnabel & Nadler",
            "van Dijk"      = "van Dijk et al.",
            "Vohs"          = "Vohs & Schooler")
# labels for the LaTeX table
TEX_LABELS <- c("Albarracin S5" = "Albarrac\\'{\\i}n et al., Study 5",
                "Albarracin S7" = "Albarrac\\'{\\i}n et al., Study 7",
                "Crosby"        = "Crosby et al.",
                "Forster"       = "F\\\"{o}rster et al.",
                "LoBue"         = "LoBue \\& DeLoache",
                "Payne"         = "Payne et al., Study 4",
                "Risen"         = "Risen \\& Gilovich",
                "Shnabel"       = "Shnabel \\& Nadler",
                "van Dijk"      = "van Dijk et al.",
                "Vohs"          = "Vohs \\& Schooler")
# Many Labs 5: random-effects estimates (Table 4 of Ebersole et al., 2020)
ml5_re <- tibble(
  study  = c("Albarracin S5", "Albarracin S7", "Crosby", "Forster", "LoBue",
             "Payne", "Risen", "Shnabel", "van Dijk", "Vohs"),
  re     = c( 0.09, -0.06,  0.14,  0.04,  0.04, -0.16, -0.01, 0.09,  0.23,  0.05),
  re_lwr = c( 0.03, -0.17, -0.09, -0.06, -0.03, -0.44, -0.18, 0.03, -0.03, -0.16),
  re_upr = c( 0.14,  0.05,  0.35,  0.15,  0.10,  0.15,  0.16, 0.14,  0.45,  0.25)) %>%
  mutate(label = LABELS[study]) %>% select(-study)
# Many Labs 5: heterogeneity (Table 4 of Ebersole et al., 2020)
ML5_TAU <- c("Albarracin S5" = 0,    "Albarracin S7" = 0.06, "Crosby"   = 0,
             "Forster"       = 0.07, "LoBue"         = 0,    "Payne"    = 0.18,
             "Risen"         = 0.01, "Shnabel"       = 0,    "van Dijk" = 0,
             "Vohs"          = 0.11)

# prior on the heterogeneity
tau_ml5 <- all_ml5 %>% filter(Version %in% c("RP:P", "Revised")) %>% mutate(vd = 4 / N) %>%
  group_by(Study) %>%
  group_modify(~ tibble(tau = sqrt(rma(d, vd, data = .x, method = "REML")$tau2))) %>% ungroup()
print(tau_ml5)

# models
mod_c  <- stan_model(MODEL_C)
mod_nc <- stan_model(MODEL_NC)
mod_h  <- mod_c
mod_i <- stan_model("models/ss_independence.stan")
tau_fixed <- c(beta  = qt_trunc_scaled_vec(0.999, 3, 0, 0.5),
               alpha = qt_trunc_scaled_vec(0.999, 3, 0, 0.1),
               sig   = qt_trunc_scaled_vec(0.999, 3, 0, 0.1))
make_pr <- function(s_tau) list(nu = 3, mu_beta = 0, scale_beta = 0.5, mu_alpha = 0, scale_alpha = 1,
                                mu_sig = 1, scale_sig = 0.5, mu_tau_beta = 0, scale_tau_beta = s_tau,
                                mu_tau_alpha = 0, scale_tau_alpha = 0.1, mu_tau_sig = 0, scale_tau_sig = 0.1)
sd_base <- function(dd, pr) list(S = nrow(dd), n0 = as.array(dd$N / 2), n1 = as.array(dd$N / 2),
                                 ybar0 = as.array(rep(0, nrow(dd))), ybar1 = as.array(dd$d),
                                 ss = as.array(dd$N - 2), nu = pr$nu,
                                 prior_mu_beta = pr$mu_beta, prior_scale_beta = pr$scale_beta,
                                 prior_mu_alpha = pr$mu_alpha, prior_scale_alpha = pr$scale_alpha,
                                 prior_mu_sig = pr$mu_sig, prior_scale_sig = pr$scale_sig)
fit_h <- function(dd, pr, iter = ITER) sampling(mod_h, data = c(sd_base(dd, pr), list(
  prior_mu_tau_beta = pr$mu_tau_beta, prior_scale_tau_beta = pr$scale_tau_beta,
  prior_mu_tau_alpha = pr$mu_tau_alpha, prior_scale_tau_alpha = pr$scale_tau_alpha,
  prior_mu_tau_sig = pr$mu_tau_sig, prior_scale_tau_sig = pr$scale_tau_sig)),
  chains = 4, iter = iter, seed = SEED, refresh = 0,
  control = list(adapt_delta = 0.99, max_treedepth = 18))
fit_i <- function(dd, pr, iter = ITER) sampling(mod_i, data = c(sd_base(dd, pr), list(
  prior_tau_beta_fixed = tau_fixed[["beta"]], prior_tau_alpha_fixed = tau_fixed[["alpha"]],
  prior_tau_sig_fixed = tau_fixed[["sig"]])),
  chains = 4, iter = iter, seed = SEED, refresh = 0,
  control = list(adapt_delta = 0.99, max_treedepth = 15))

# convergence diagnostics
conv <- function(fit) {
  arr  <- as.array(fit)
  pars <- setdiff(dimnames(arr)[[3]], "lp__")
  rh <- vapply(pars, function(p) rstan::Rhat(arr[, , p]),     numeric(1))
  eb <- vapply(pars, function(p) rstan::ess_bulk(arr[, , p]), numeric(1))
  et <- vapply(pars, function(p) rstan::ess_tail(arr[, , p]), numeric(1))
  list(rhat = max(rh, na.rm = TRUE), worst = names(which.max(rh)),
       ess = min(c(eb, et), na.rm = TRUE),
       div = sum(rstan::get_divergent_iterations(fit)))
}
# fit until convergence
fit_conv <- function(fitter, dd, pr, what, iter_start = ITER) {
  iter <- iter_start
  repeat {
    fit <- fitter(dd, pr, iter)
    cv  <- conv(fit)
    cat(sprintf("  %-18s iter = %5d: max Rhat = %.4f (%s), min ESS = %4.0f, divergent = %d\n",
                what, iter, cv$rhat, cv$worst, cv$ess, cv$div))
    if ((cv$rhat <= RHAT_MAX && cv$ess >= ESS_MIN) || iter >= ITER_MAX) break
    iter <- 2 * iter
  }
  if (cv$rhat > RHAT_MAX || cv$ess < ESS_MIN)
    warning(sprintf("%s: not converged at ITER_MAX = %d (Rhat %.4f, ESS %.0f)",
                    what, ITER_MAX, cv$rhat, cv$ess))
  list(fit = fit, iter = iter, rhat = cv$rhat, worst = cv$worst, ess = cv$ess, div = cv$div)
}
beta_list <- function(fit, n) {
  arr <- rstan::extract(fit, pars = "beta", permuted = FALSE)
  lapply(seq_len(n), function(s) arr[, , sprintf("beta[%d]", s)])
}
# prediction of a new study
new_lab <- function(b_new, n, seed = SEED + 5L) {
  b_new <- as.vector(b_new); se <- 2 / sqrt(n); set.seed(seed)
  b_hat <- b_new + rnorm(length(b_new), 0, se)
  p_pos <- pt((b_hat - EPS) / se, n - 2); p_neg <- pt((-EPS - b_hat) / se, n - 2)
  c(pos = mean(p_pos >= PROB_CONCL), null = mean(1 - p_pos - p_neg >= PROB_CONCL),
    neg = mean(p_neg >= PROB_CONCL))
}
get <- function(tab, nm) { v <- tab$estimate[tab$metric == nm]; if (length(v)) v[1] else NA_real_ }

# one study
analyse <- function(name) {
  dat <- all_ml5 %>% filter(Study == name, Version %in% c("Original", "Revised")) %>%
    arrange(Version != "Original", Site) %>% select(Site, Version, r, N, d)
  S <- nrow(dat); K <- floor(S / 2) + 1; M <- K - 1
  mod_h <<- if (name %in% NC_STUDIES) mod_nc else mod_c
  pr <- make_pr(unname(quantile(tau_ml5$tau[tau_ml5$Study != name], 0.9)) / qt(0.95, 3))
  cat("\n=====", name, ": S =", S, ", k =", K, ", m =", M,
      ", tau prior scale =", round(pr$scale_tau_beta, 3), "=====\n")
  
  ch  <- fit_conv(fit_h, dat, pr, "hierarchical")
  fh  <- ch$fit
  save_fit(fit_key(name, "loo_ml5", "sceptical"), fh)   # -> results/fits/, reused by Fig S14 and SI Table S3 (tau: other studies)
  mu  <- rstan::extract(fh, pars = "mu_beta", permuted = FALSE)[, , "mu_beta"]
  tau <- rstan::extract(fh, pars = "tau_beta", permuted = FALSE)[, , "tau_beta"]
  met <- replication_ess(beta_list(fh, S), generative_beta = mu, eps = EPS,
                         consensus_level = K, min_corroborating = M)
  nl  <- new_lab(RepliBayes:::.predict_new_study_ic(fh, nu = pr$nu, seed = SEED + 1L),
                 n = round(median(dat$N[-1])))
  # leave-one-out replicability
  ce    <- fit_conv(fit_h, dat[-1, ], pr, "replications only")
  co    <- fit_conv(fit_i, dat[1, , drop = FALSE], pr, "original alone", iter_start = ce$iter)
  if (co$iter > ce$iter)
    ce  <- fit_conv(fit_h, dat[-1, ], pr, "replications only", iter_start = co$iter)
  stopifnot(ce$iter == co$iter)
  f_ev  <- ce$fit
  f_obs <- co$fit
  retro <- predictive_retro(rstan::extract(f_obs, pars = "beta", permuted = FALSE)[, , "beta[1]"],
                            RepliBayes:::.predict_new_study_ic(f_ev, nu = pr$nu, seed = SEED), EPS)
  # vertical replicability
  pb <- c(pos = mean(mu > EPS), null = mean(abs(mu) <= EPS), neg = mean(mu < -EPS))
  r_star <- names(which.max(pb))
  # diagnostics
  fits <- list(ch, ce, co)
  w    <- which.max(sapply(fits, `[[`, "rhat"))
  diag <- list(rhat  = max(sapply(fits, `[[`, "rhat")),
               worst = paste(c("hierarchical", "replications", "original")[w], fits[[w]]$worst),
               ess   = min(sapply(fits, `[[`, "ess")),
               div   = sum(sapply(fits, `[[`, "div")),
               iter  = paste(sapply(fits, `[[`, "iter"), collapse = "/"))
  cat("max Rhat:", round(diag$rhat, 4), "(", diag$worst, "); min ESS:", round(diag$ess),
      "; divergent:", diag$div, "; iterations (hier./rep./orig.):", diag$iter, "\n")
  
  tibble(study = name, label = LABELS[[name]], labs = S - 1, k = K,
         n_new = round(median(dat$N[-1])), tau_median = median(tau),
         P_beta = get(met, "P_beta"),
         P_pos_k  = get(met, sprintf("P_pos_%d", K)),
         P_null_k = get(met, sprintf("P_null_%d", K)),
         P_neg_k  = get(met, sprintf("P_neg_%d", K)),
         P_gen_overall_k = get(met, sprintf("P_gen_overall_%d", K)),
         beta_region = r_star, P_beta_region = pb[[r_star]],
         P_c_star_k = get(met, sprintf("P_c_%s_%d", r_star, K)),
         P_c_null_k = get(met, sprintf("P_c_null_%d", K)),
         P_retro = get(retro, "P_overall_l"),
         P_new_pos = nl[["pos"]], P_new_null = nl[["null"]], P_new_neg = nl[["neg"]],
         max_rhat = diag$rhat, worst_par = diag$worst, min_ess = diag$ess,
         divergent = diag$div, iter = diag$iter, model = basename(if (name %in% NC_STUDIES) MODEL_NC else MODEL_C))
}

stopifnot(all(RUN_STUDIES %in% names(LABELS)))
res_new <- bind_rows(lapply(RUN_STUDIES, analyse)) %>% left_join(ml5_re, by = "label")
dir.create("results", showWarnings = FALSE)
OUT <- "results/ml5_all_studies.csv"
if (!setequal(RUN_STUDIES, names(LABELS)) && file.exists(OUT)) {
  # rows of the studies not rerun
  old <- read.csv(OUT, stringsAsFactors = FALSE) %>% filter(!study %in% RUN_STUDIES)
  res <- bind_rows(old, res_new)
} else res <- res_new
res <- res %>% mutate(ml5_tau = unname(ML5_TAU[study])) %>%
  arrange(match(study, names(LABELS)))
write.csv(res, OUT, row.names = FALSE)
print(as.data.frame(res), digits = 2)

# convergence summary
cat("\nConvergence (all three fits of each study):\n")
print(as.data.frame(res %>% select(study, max_rhat, any_of(c("worst_par", "min_ess")),
                                   divergent, any_of("iter"))), digits = 4)
if (any(res$max_rhat > RHAT_MAX))
  cat("WARNING: max Rhat >", RHAT_MAX, "for:",
      paste(res$study[res$max_rhat > RHAT_MAX], collapse = ", "), "\n")

# LaTeX table
fp <- function(x) ifelse(is.na(x), "--", ifelse(x < 0.001, "$<$0.001",
                                                ifelse(x < 0.01, sprintf("%.3f", x), sprintf("%.2f", x))))
fr <- function(x) sub("^-", "$-$", sprintf("%.2f", x))
ft <- function(x) ifelse(x == 0, "0", sprintf("%.2f", x))
rows <- res %>% mutate(label = TEX_LABELS[study], Mdraws = 2 * as.numeric(sub("/.*", "", iter)),
                       row = sprintf("%s & %d & %s [%s, %s] & %s & %s & %s & %s & %s & %s & %s & %s (%s) & %s & %s & %s & %s \\\\",
                                     label, labs, fr(re), fr(re_lwr), fr(re_upr), ft(ml5_tau), sprintf("%.2f", tau_median), fmt_bound(P_beta, Mdraws),
                                     fmt_bound(P_pos_k, Mdraws), fmt_bound(P_null_k, Mdraws), fmt_bound(P_neg_k, Mdraws), fmt_bound(P_gen_overall_k, Mdraws), fmt_bound(P_c_star_k, Mdraws), beta_region,
                                     fmt_bound(P_retro, Mdraws), fmt_bound(P_new_pos, Mdraws), fmt_bound(P_new_null, Mdraws), fmt_bound(P_new_neg, Mdraws)))
tex <- c(
  "\\begin{table*}[t!]",
  "\\centering",
  "\\caption{All ten studies of Many Labs 5: the original study and the laboratories of the revised protocol (Labs), with $\\boldsymbol{\\varepsilon=0.2}$ and $\\boldsymbol{k}$ equal to a majority of the studies. ML5: random-effects estimate ($\\boldsymbol{\\hat \\rho}$, 95\\% CI) and heterogeneity $\\boldsymbol{\\hat\\tau}$ (Fisher's $\\boldsymbol{z}$) reported by Many Labs 5 \\cite[Table~4]{ebersole2020many}. $\\boldsymbol{\\tau_\\beta}$: posterior median of the heterogeneity (Cohen's $\\boldsymbol{d}$). ($\\boldsymbol{r}$): most probable region of $\\boldsymbol{\\beta}$. New laboratory: a laboratory of the median size of that study, with $\\boldsymbol{c=0.8}$.}",
  "\\label{tab:ml5_all}",
  "\\footnotesize",
  "\\setlength{\\tabcolsep}{2.7pt}",
  "\\begin{tabular}{@{}lcccccccccccccc@{}}",
  "\\toprule",
  " & & \\multicolumn{2}{c}{ML5} & & & \\multicolumn{3}{c}{Horizontal, $P_{r,k}$} & \\multicolumn{2}{c}{Vertical} & Leave-one-out & \\multicolumn{3}{c}{New laboratory, $P_{r,S+1}$} \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){7-9}\\cmidrule(lr){10-11}\\cmidrule(lr){12-12}\\cmidrule(l){13-15}",
  "Study & Labs & RE & $\\hat\\tau$ & $\\tau_\\beta$ & $P_\\beta$ & pos & null & neg & $P_{\\mathrm{gen,overall},k}$ & $P_{\\mathrm{c},r,k}$ ($r$) & $P_{\\mathrm{overall},-1}$ & pos & null & neg \\\\",
  "\\midrule",
  rows$row,
  "\\bottomrule",
  "\\end{tabular}",
  "\\end{table*}")
writeLines(tex, "results/ml5_all_studies_table.tex")
cat("Written results/ml5_all_studies.csv and results/ml5_all_studies_table.tex\n")