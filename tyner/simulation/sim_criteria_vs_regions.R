# sim_criteria_vs_regions.R

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})
has_BF <- requireNamespace("BayesFactor", quietly = TRUE)
has_RS <- requireNamespace("ReplicationSuccess", quietly = TRUE)
if (!has_BF) message("BayesFactor not installed: JZS Bayes factor skipped")
if (!has_RS) message("ReplicationSuccess not installed: sceptical p skipped")

set.seed(1)
R      <- 5000
N_ORIG <- c(90, 200, 1200)
N_REP  <- c(200, 550, 1400)
RUN_SIM <- FALSE
R_JZS  <- 1000
EPS    <- 0.2
M_EQ   <- 2 * 0.2 / sqrt(1 - 0.2^2)

scen <- tribble(
  ~scenario,                       ~b_orig, ~b_rep, ~set,
  "both relevant",                   0.50,   0.50,  "main",
  "both negligible",                 0.05,   0.05,  "main",
  "original relevant only",          0.50,   0.00,  "main",
  "opposite direction",              0.50,  -0.50,  "main",
  "replication relevant only",       0.05,   0.50,  "main",
  "both relevant, near eps",         0.25,   0.25,  "boundary",
  "both negligible, near eps",       0.15,   0.15,  "boundary")
REG <- c("both relevant", "both negligible", "original relevant only",
         "opposite direction", "replication relevant only")

true_region <- function(bo, br, e = EPS) {
  if (bo < -e || br < -e) "opposite direction"
  else if (bo > e && br > e) "both relevant"
  else if (abs(bo) <= e && abs(br) <= e) "both negligible"
  else if (bo > e) "original relevant only" else "replication relevant only"
}

# one cell
one_cell <- function(bo, br, no, nr, prob = 0.8, select_orig = FALSE) {
  so <- 2 / sqrt(no); sr <- 2 / sqrt(nr)
  do <- if (select_orig) {
    lo <- pnorm((qnorm(0.975) * so - bo) / so)
    bo + so * qnorm(runif(R, lo, 1))
  } else rnorm(R, bo, so)
  dr <- rnorm(R, br, sr)
  zo <- do / so; zr <- dr / sr
  pattern <- dr > 0
  w  <- c(1 / so^2, 1 / sr^2); vp <- 1 / sum(w)
  pooled <- (w[1] * do + w[2] * dr) * vp
  sD <- sqrt(so^2 + sr^2); D <- dr - do
  d33 <- so * (qnorm(0.975) + qnorm(1 / 3))

  crit <- list(
    `significance + pattern`     = 2 * pnorm(-abs(zr)) < 0.05 & pattern,
    `original in replication CI` = abs(do - dr) <= qnorm(0.975) * sr,
    `replication in original CI` = abs(dr - do) <= qnorm(0.975) * so,
    `prediction interval`        = abs(dr - do) <= qnorm(0.975) * sD,
    `FE meta-analysis`           = 2 * pnorm(-abs(pooled / sqrt(vp))) < 0.05 & pooled > 0,
    `small telescopes`           = dr + qnorm(0.975) * sr > d33,
    `sum of p`                   = (pnorm(-zo) + pnorm(-zr)) < 0.035 & pattern,
    `replication Bayes factor`   = dnorm(dr, 0, sr) / dnorm(dr, do, sD) < 1 & pattern,
    `Bayesian meta-analysis`     = dnorm(pooled, 0, sqrt(vp + 0.5^2)) / dnorm(pooled, 0, sqrt(vp)) > 3 &
                                   pattern,
    `correspondence test`        = {
      eq   <- pnorm((D - M_EQ) / sD) <= 0.05 & pnorm((D + M_EQ) / sD, lower.tail = FALSE) <= 0.05
      diff <- 2 * pnorm(-abs(D / sD)) < 0.05
      ifelse(eq, TRUE, ifelse(diff, FALSE, NA))
    })
  if (has_RS) {
    ps <- vapply(seq_len(R), function(i)
      tryCatch(ReplicationSuccess::pSceptical(zo = zo[i], zr = zr[i], c = nr / no,
                                              alternative = "two.sided", type = "golden"),
               error = function(e) NA_real_), numeric(1))
    crit$`sceptical p` <- ps < ReplicationSuccess::levelSceptical(level = 0.05,
                            alternative = "two.sided", type = "golden") & pattern
  }
  if (has_BF) {
    bf <- vapply(seq_len(R_JZS), function(i)
      BayesFactor::ttest.tstat(zr[i], n1 = nr, simple = TRUE), numeric(1))
    crit$`JZS Bayes factor` <- c(bf > 10 & pattern[seq_len(R_JZS)], rep(NA, R - R_JZS))
  }

  # framework
  up <- function(d, s) pnorm((d - EPS) / s)
  lw <- function(d, s) pnorm((-EPS - d) / s)
  ru <- up(dr, sr); rl <- lw(dr, sr); rn <- 1 - ru - rl
  truth <- true_region(bo, br)
  classify <- function(ou, on, ol) {
    P <- cbind(ou * ru, on * rn, ou * rn, rl + ol * (1 - rl), on * ru)
    top <- REG[max.col(P)]; pm <- apply(P, 1, max)
    c(correct = mean(top == truth & pm >= prob), undetermined = mean(pm < prob),
      wrong = mean(top != truth & pm >= prob))
  }
  # original at face value
  ou <- up(do, so); ol <- lw(do, so)
  fw <- classify(ou, 1 - ou - ol, ol)
  # original corrected for selection
  ms <- orig_marg_sel(do, so)
  fs <- classify(ms[, "up"], ms[, "nul"], ms[, "lo"])
  names(fs) <- paste0(names(fs), "_sel")

  c(sapply(crit, mean, na.rm = TRUE), fw, fs)
}

# posterior of the original under selection
orig_marg_sel <- function(do, so, grid = seq(-1.5, 2.5, length.out = 1601)) {
  sel <- pnorm(grid / so - qnorm(0.975)) + pnorm(-grid / so - qnorm(0.975))
  L <- outer(do, grid, function(x, b) dnorm(x, b, so))
  L <- sweep(L, 2, sel, "/")
  L <- L / rowSums(L)
  cbind(up = as.vector(L %*% (grid > EPS)), nul = as.vector(L %*% (abs(grid) <= EPS)),
        lo = as.vector(L %*% (grid < -EPS)))
}

run_sim <- function(prob = 0.8, select_orig = FALSE, label = "main") {
  g <- expand_grid(scen, n_orig = N_ORIG, n_rep = N_REP)
  out <- t(mapply(function(bo, br, no, nr) one_cell(bo, br, no, nr, prob, select_orig),
                  g$b_orig, g$b_rep, g$n_orig, g$n_rep))
  bind_cols(g, as_tibble(out)) %>% mutate(setting = label)
}

if (RUN_SIM) {
res <- bind_rows(run_sim(),
                 run_sim(prob = 0.95, label = "P >= .95"),
                 run_sim(select_orig = TRUE, label = "originals selected for significance"))
# framework with selection correction
res <- bind_rows(res,
  res %>% filter(setting == "originals selected for significance") %>%
    mutate(correct = correct_sel, undetermined = undetermined_sel, wrong = wrong_sel,
           setting = "originals selected, selection-corrected framework"))
dir.create("results", showWarnings = FALSE)
write.csv(res, "results/sim_criteria_vs_regions.csv", row.names = FALSE)
} else {
  res <- read.csv("results/sim_criteria_vs_regions.csv", check.names = FALSE)
}

# figures
DEV <- pdf
CRIT_ALL <- c("significance + pattern", "FE meta-analysis", "Bayesian meta-analysis",
              "sum of p", "sceptical p", "JZS Bayes factor", "replication Bayes factor",
              "small telescopes", "prediction interval", "replication in original CI",
              "original in replication CI", "correspondence test")
# colours
COLS <- c("both relevant" = "#1F5FB4", "both negligible" = "#9CC3EC",
          "replication relevant only" = "#F6C4B4", "original relevant only" = "#E27A62",
          "opposite direction" = "#A8231C",
          "both relevant, near eps" = "#1F5FB4", "both negligible, near eps" = "#9CC3EC",
          undetermined = "grey85", wrong = "black")
TY_FILL <- c(rep = "#163F7A", fail = "#7A1712")

th <- theme_classic(base_size = 6.5, base_family = "Helvetica") +
  theme(strip.background = element_blank(), strip.text = element_text(size = 6.5),
        axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        plot.title = element_text(size = 7), plot.tag = element_text(face = "bold", size = 9),
        panel.spacing.x = unit(3, "mm"))

# facet labels
REG_EXPR <- c("both relevant"             = "list(beta[orig], beta[rep]) > epsilon",
              "both negligible"           = "list(abs(beta[orig]), abs(beta[rep])) <= epsilon",
              "original relevant only"    = "abs(beta[rep]) <= epsilon * ' < ' * beta[orig]",
              "opposite direction"        = "beta[rep] < -epsilon",
              "replication relevant only" = "abs(beta[orig]) <= epsilon * ' < ' * beta[rep]",
              "both relevant, near eps"   = "list(beta[orig], beta[rep]) > epsilon",
              "both negligible, near eps" = "list(abs(beta[orig]), abs(beta[rep])) <= epsilon")
facet_lab <- function(scenario, bo, br)
  sprintf("atop(%s, '(%s, %s)')", REG_EXPR[scenario], bo, br)

n_lab <- function(n) ifelse(n >= 1000, paste0(n / 1000, "k"), as.character(n))
# order of the cells
CELL_LEVELS <- as.vector(t(outer(n_lab(N_ORIG), n_lab(N_REP), paste, sep = "/")))

plot_sim <- function(res, scen_show, crit_show, setting_show = "main") {
  crit_show <- intersect(crit_show, names(res))
  r <- res %>% filter(setting == setting_show, scenario %in% scen_show) %>%
    mutate(facet = factor(facet_lab(scenario, b_orig, b_rep),
                          levels = unique(facet_lab(scen$scenario, scen$b_orig, scen$b_rep))),
           cell = factor(paste0(n_lab(n_orig), "/", n_lab(n_rep)), levels = CELL_LEVELS))
  r$facet <- droplevels(r$facet)

  top <- r %>% select(facet, scenario, cell, correct, undetermined, wrong) %>%
    pivot_longer(c(correct, undetermined, wrong), names_to = "outcome", values_to = "p") %>%
    mutate(fillkey = ifelse(outcome == "correct", scenario, outcome),
           outcome = factor(outcome, c("wrong", "undetermined", "correct")))
  pA <- ggplot(top, aes(cell, p, fill = fillkey, group = outcome)) +
    geom_col(width = 0.8, position = position_stack()) +
    facet_grid(. ~ facet, labeller = label_parsed) +
    scale_fill_manual(values = COLS, guide = "none") +
    scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
    labs(x = NULL, y = "share of simulations", tag = "A",
         title = "Framework: colour = true region chosen (P >= 0.8),\ngrey = undetermined, black = wrong region") +
    th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

  bot <- r %>% select(facet, cell, all_of(crit_show)) %>%
    pivot_longer(all_of(crit_show), names_to = "criterion", values_to = "rate") %>%
    mutate(criterion = factor(criterion, rev(crit_show)),
           lab = ifelse(is.na(rate), "–",
                        ifelse(rate >= 0.995, "1", sub("^0", "", sprintf("%.2f", rate)))))
  pB <- ggplot(bot, aes(cell, criterion, fill = rate)) +
    geom_tile() +
    geom_text(aes(label = lab, colour = !is.na(rate) & abs(rate - 0.5) > 0.3), size = 1.8,
              family = "Helvetica") +
    facet_grid(. ~ facet) +
    # colours of the outcome of Tyner et al.
    scale_fill_gradient2(low = TY_FILL[["fail"]], mid = "white", high = TY_FILL[["rep"]],
                         midpoint = 0.5, limits = c(0, 1), na.value = "grey95", guide = "none") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    labs(x = "n original / n replication (k = 1000)", y = NULL, tag = "B",
         title = "Criteria used by Tyner et al.: share of simulations judged \"replicated\" (blue) or not (red)") +
    th + theme(axis.line = element_blank(), axis.ticks = element_blank(),
               strip.text = element_blank(),
               axis.text.x = element_text(size = 4.5, angle = 90, vjust = 0.5, hjust = 1))
  pA / pB + plot_layout(heights = c(1, 0.12 * length(crit_show) + 0.2))
}

# compact version
f_main <- plot_sim(res, c("both negligible", "original relevant only", "opposite direction"),
                   c("significance + pattern", "FE meta-analysis", "prediction interval",
                     "correspondence test"))
ggsave("fig_sim_main.pdf", f_main, width = 4.6, height = 3.4, device = DEV)

# five scenarios
f_full <- plot_sim(res, scen$scenario[scen$set == "main"], CRIT_ALL)
ggsave("fig_sim_full.pdf", f_full, width = 7.2, height = 5.2, device = DEV)

# scenarios close to the threshold
f_boundary <- plot_sim(res, scen$scenario[scen$set == "boundary"], CRIT_ALL)
ggsave("fig_sim_boundary.pdf", f_boundary, width = 4.4, height = 5.2, device = DEV)

# sensitivity
f_s1 <- plot_sim(res, scen$scenario[scen$set == "main"], CRIT_ALL, "P >= .95")
f_s2 <- plot_sim(res, scen$scenario[scen$set == "main"], CRIT_ALL,
                 "originals selected for significance")
ggsave("fig_sim_sensitivity_prob95.pdf", f_s1, width = 7.2, height = 5, device = DEV)
ggsave("fig_sim_sensitivity_selection.pdf", f_s2, width = 7.2, height = 5, device = DEV)
f_s3 <- plot_sim(res, scen$scenario[scen$set == "main"], CRIT_ALL,
                 "originals selected, selection-corrected framework")
ggsave("fig_sim_sensitivity_selection_corrected.pdf", f_s3, width = 7.2, height = 5, device = DEV)
