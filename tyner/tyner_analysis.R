# tyner_analysis.R

library(RepliBayes)
library(dplyr)

EPS_GRID <- c(0, 0.1, 0.2, 0.4)
PROB_YES <- 0.8; PROB_NO <- 0.2
NDRAW    <- 40000
eps_tag <- function(e) gsub(".", "", as.character(e), fixed = TRUE)

# posterior of each study
post_study <- function(r, m) {
  n <- m + 2
  t <- r * sqrt(m) / sqrt(1 - r^2)
  c(d_hat = 2 * t / sqrt(n), scale = 2 / sqrt(n), df = n - 2)
}
draw_study <- function(p, ndraw = NDRAW) p[["d_hat"]] + p[["scale"]] * rt(ndraw, df = p[["df"]])

# one claim
claim_metrics <- function(row, seed = 42) {
  set.seed(seed)
  po <- post_study(row$r_orig, row$m_orig)
  pr <- post_study(row$r_rep,  row$m_rep)
  b  <- list(draw_study(po), draw_study(pr))
  g  <- function(tab, nm) tab$estimate[tab$metric == nm]

  out <- data.frame(claim_id = row$claim_id,
                    d_orig = po[["d_hat"]], sd_orig = po[["scale"]],
                    d_rep  = pr[["d_hat"]], sd_rep  = pr[["scale"]])
  for (e in EPS_GRID) {
    m   <- replication_ess(b, generative_beta = NULL, eps = e,
                           consensus_level = 2, min_corroborating = 1)
    tag <- eps_tag(e)
    out[[paste0("P_both_pos_", tag)]]  <- g(m, "P_pos_2")
    out[[paste0("P_both_null_", tag)]] <- g(m, "P_null_2")
    out[[paste0("P_agree_", tag)]]     <- g(m, "P_overall_2")
    out[[paste0("P_cond_orig_", tag)]] <- g(m, "P_cond_O1_m1")
  }
  tf <- replication_threshold_free(b)
  out$overlap       <- tf$density_overlap
  out$mean_abs_diff <- tf$mean_max_divergence
  out$P_decline     <- mean(b[[2]] < b[[1]])
  # largest epsilon at which both effects are relevant
  eg <- seq(0, 2, by = 0.005)
  pe <- pt((po[["d_hat"]] - eg) / po[["scale"]], po[["df"]]) *
        pt((pr[["d_hat"]] - eg) / pr[["scale"]], pr[["df"]])
  out$eps_star <- if (any(pe >= PROB_YES)) max(eg[pe >= PROB_YES]) else NA_real_
  out
}

# all claims
dat <- read.csv("data/tyner_274_pairs.csv", stringsAsFactors = FALSE) %>%
  filter(as.logical(toupper(usable)))
res <- bind_rows(lapply(seq_len(nrow(dat)), function(i) claim_metrics(dat[i, ])))
tab <- dat %>% select(-r_orig, -r_rep) %>% left_join(res, by = "claim_id")

read3 <- function(p) cut(p, c(-Inf, PROB_NO, PROB_YES - 1e-12, Inf),
                         labels = c("no", "undetermined", "yes"))
eps_tag <- function(e) gsub(".", "", as.character(e), fixed = TRUE)
for (e in eps_tag(EPS_GRID)) {
  cat("\n--- both studies relevant (eps =", e, ") vs significance + pattern ---\n")
  print(table(Tyner = tab$sig_same_pattern, ours = read3(tab[[paste0("P_both_pos_", e)]])))
}

dir.create("results", showWarnings = FALSE)
write.csv(tab, "results/tyner_parameter_space.csv", row.names = FALSE)
