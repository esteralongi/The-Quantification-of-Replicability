# fig_tyner_ABC.R

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

if (!exists("SELECTION")) SELECTION <- FALSE
# criterion of Tyner et al. used to split the claims
if (!exists("VERDICT")) VERDICT <- "sig_same_pattern"
EPS_A <- 0.2
EPS_B <- seq(0, 0.6, by = 0.01)
REG <- c("both relevant and positive", "both negligible", "replication relevant only",
         "original relevant only", "opposite direction")
# colours
COL <- setNames(c("#1F5FB4", "#9CC3EC", "#F6C4B4", "#E27A62", "#A8231C"), REG)
COL_PT <- setNames(c("#1F5FB4", "#5E95D6", "#E99A84", "#E27A62", "#A8231C"), REG)
DEV <- if (capabilities("cairo")) cairo_pdf else pdf

t <- read.csv("results/tyner_parameter_space.csv", stringsAsFactors = FALSE)
vv <- t[[VERDICT]]
t$verdict01 <- ifelse(is.na(vv) | vv == "", NA,
                      as.integer(toupper(as.character(vv)) %in% c("1", "TRUE")))
t <- t[!is.na(t$verdict01), ]
n_s <- sum(t$verdict01 == 1); n_f <- sum(t$verdict01 == 0)
CRIT_LABELS <- c(sig_same_pattern = "significance + direction",
  repli_binary_correspondence = "correspondence test", repli_binary_orig_wthn = "original in rep. CI",
  repli_binary_wthn_pi = "prediction interval", repli_binary_rep_wthn = "rep. in original CI",
  repli_binary_meta_success = "meta-analysis", repli_binary_telescopes = "small telescopes",
  repli_binary_bayes_rep = "replication BF", repli_binary_bma_result = "Bayesian MA",
  repli_binary_skep_p = "sceptical p", repli_binary_analyst = "subjective",
  repli_binary_sum_p = "sum of p", repli_binary_bf_result = "Bayes factor")
lab_s <- sprintf("Replicated by Tyner et al. (2026)\n(%s; %d claims)", CRIT_LABELS[[VERDICT]], n_s)
lab_f <- sprintf("Not replicated by Tyner et al. (2026)\n(%s; %d claims)", CRIT_LABELS[[VERDICT]], n_f)

# region probabilities
up <- function(d, s, df, e) pt((d - e) / s, df)
lo <- function(d, s, df, e) pt((-e - d) / s, df)
orig_sel <- function(d, s, e, grid = seq(-2, 4, length.out = 6001)) {
  sel  <- pnorm(grid / s - qnorm(0.975)) + pnorm(-grid / s - qnorm(0.975))
  post <- dnorm(d, grid, s) / sel; post <- post / sum(post)
  c(up = sum(post[grid > e]), lo = sum(post[grid < -e]))
}
regions <- function(e) {
  if (SELECTION) {
    os <- t(mapply(orig_sel, t$d_orig, t$sd_orig, MoreArgs = list(e = e)))
    po <- os[, "up"]; mo <- os[, "lo"]
  } else {
    po <- up(t$d_orig, t$sd_orig, t$m_orig, e); mo <- lo(t$d_orig, t$sd_orig, t$m_orig, e)
  }
  pr <- up(t$d_rep, t$sd_rep, t$m_rep, e); mr <- lo(t$d_rep, t$sd_rep, t$m_rep, e)
  no <- 1 - po - mo; nr <- 1 - pr - mr
  tibble(claim_id = t$claim_id,
         verdict = factor(ifelse(t$verdict01 == 1, lab_s, lab_f), c(lab_s, lab_f)),
         eps = e,
         `both relevant and positive`             = po * pr,
         `both negligible`           = no * nr,
         `replication relevant only` = no * pr,
         `original relevant only`    = po * nr,
         `opposite direction`        = mr + mo * (1 - mr))
}

# theme
th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(strip.background = element_blank(),
        strip.text = element_text(hjust = 0, size = 7),
        panel.spacing.x = unit(4, "mm"),
        axis.line = element_line(linewidth = 0.25),
        axis.ticks = element_line(linewidth = 0.25),
        plot.tag = element_text(face = "bold", size = 9))

# outcome of Tyner et al.
TY_FILL <- c(rep = "#163F7A", fail = "#7A1712")
TY_TEXT <- c(rep = "white",  fail = "white")
band_layers <- function(d, xmin, xmax, ymin, ymax, labels, size = 5.6) {
  lapply(seq_len(nrow(d)), function(i) {
    r <- d[i, , drop = FALSE]
    x0 <- if (is.character(xmin)) r[[xmin]] else xmin
    x1 <- if (is.character(xmax)) r[[xmax]] else xmax
    r$xmin <- x0; r$xmax <- x1; r$ymin <- ymin; r$ymax <- ymax
    r$xm <- (x0 + x1) / 2; r$ym <- (ymin + ymax) / 2
    r$lab <- labels[[r$g]]
    list(geom_rect(data = r, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                   fill = TY_FILL[[r$g]], colour = NA, inherit.aes = FALSE),
         geom_text(data = r, aes(x = xm, y = ym, label = lab), inherit.aes = FALSE,
                   colour = TY_TEXT[[r$g]], size = size / .pt, family = "Helvetica"))
  })
}
TY_LAB <- c(rep = "Tyner et al.: replicated", fail = "Tyner et al.: not replicated")

# B.1: regions of each claim
A <- regions(EPS_A)
P <- as.matrix(A[, REG])
A$main  <- max.col(P, ties.method = "first")
A$pmain <- P[cbind(seq_len(nrow(P)), A$main)]
A <- A %>% group_by(verdict) %>% arrange(main, desc(pmain), .by_group = TRUE) %>%
  mutate(pos = row_number()) %>% ungroup()

pA <- A %>%
  pivot_longer(all_of(REG), names_to = "region", values_to = "p") %>%
  mutate(region = factor(region, REG)) %>%
  ggplot(aes(pos, p, fill = region)) +
  geom_col(width = 1, position = position_stack(reverse = TRUE)) +
  geom_vline(data = A %>% group_by(verdict) %>% reframe(x = seq_len(n() - 1) + 0.5),
             aes(xintercept = x), colour = "white", linewidth = 0.08, inherit.aes = FALSE) +
  facet_grid(. ~ verdict, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = COL, guide = "none") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
  labs(x = bquote("each bar is a claim," ~ epsilon == .(EPS_A)),
       y = "Our framework\nposterior probability") +
  th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
             axis.line.x = element_blank(), strip.text = element_blank(),
             axis.title.x = element_text(hjust = 1, size = 6, colour = "grey35"))

# A: outcome of Tyner et al.
pA_ty <- A %>% mutate(g = ifelse(verdict == lab_s, "rep", "fail"), col = TY_FILL[g]) %>%
  ggplot(aes(pos, 1, fill = col)) +
  geom_col(width = 1) +
  geom_vline(data = A %>% group_by(verdict) %>% reframe(x = seq_len(n() - 1) + 0.5),
             aes(xintercept = x), colour = "white", linewidth = 0.08, inherit.aes = FALSE) +
  geom_text(data = A %>% count(verdict) %>%
              mutate(lab = ifelse(verdict == lab_s, "replicated", "not replicated")),
            aes(x = (n + 1) / 2, y = 0.5, label = lab), inherit.aes = FALSE,
            colour = "white", size = 6.5 / .pt, family = "Helvetica") +
  facet_grid(. ~ verdict, scales = "free_x", space = "free_x") +
  scale_fill_identity() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = NULL) +
  labs(x = NULL, y = "Tyner et al.", tag = "A") +
  th + theme(axis.text = element_blank(), axis.ticks = element_blank(),
             axis.line = element_blank())
pA_both <- pA_ty / pA + plot_layout(heights = c(0.16, 1))

# B.2: regions as epsilon varies
B <- bind_rows(lapply(EPS_B, regions)) %>%
  group_by(verdict, eps) %>% summarise(across(all_of(REG), mean), .groups = "drop")
B_agree <- B %>% mutate(agree = `both relevant and positive` + `both negligible`)

pB <- B %>%
  pivot_longer(all_of(REG), names_to = "region", values_to = "p") %>%
  mutate(region = factor(region, REG)) %>%
  ggplot(aes(eps, p)) +
  geom_area(aes(fill = region), position = position_stack(reverse = TRUE)) +
  geom_line(data = B_agree, aes(eps, agree), colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = EPS_A, linetype = "22", linewidth = 0.25, colour = "grey20") +
  band_layers(tibble(verdict = factor(c(lab_s, lab_f), c(lab_s, lab_f)), g = c("rep", "fail")),
              min(EPS_B), max(EPS_B), -0.10, -0.02, TY_LAB) +
  facet_grid(. ~ verdict, labeller = labeller(verdict = setNames(
    c(sprintf("Replicated by Tyner et al. (2026)\n(%s)", CRIT_LABELS[[VERDICT]]),
      sprintf("Not replicated by Tyner et al. (2026)\n(%s)", CRIT_LABELS[[VERDICT]])), c(lab_s, lab_f)))) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1), limits = c(-0.10, NA)) +
  labs(x = expression("relevance threshold" ~ epsilon ~ "(Cohen's" ~ italic(d) * ")"),
       y = "mean posterior probability", tag = "B") +
  th

# C: claims not replicated
fail <- A %>% filter(verdict == lab_f) %>%
  mutate(main_region = factor(REG[main], REG)) %>%
  left_join(t %>% select(claim_id, repli_p_value, sd_rep, starts_with("repli_binary_")),
            by = "claim_id")

# C, right: most probable region
shade <- function(col, p) {
  a <- pmin(pmax((p - 0.35) / 0.65, 0), 1)^1.6
  rgbm <- col2rgb(col) / 255
  rgb(1 - a * (1 - rgbm[1, ]), 1 - a * (1 - rgbm[2, ]), 1 - a * (1 - rgbm[3, ]))
}
fail <- fail %>% mutate(fill_col = shade(COL_PT[as.character(main_region)], pmain),
                        line_col = COL_PT[as.character(main_region)])
# curve where the replication estimate equals +-epsilon
se_rng <- range(fail$sd_rep) * c(0.8, 1.25)
curve_eps <- tibble(se = exp(seq(log(se_rng[1]), log(se_rng[2]), length.out = 300)),
                    p  = 2 * pnorm(-EPS_A / se))
area_eps <- bind_rows(curve_eps, tibble(se = rev(range(curve_eps$se)), p = 1))

pC1 <- ggplot(fail, aes(repli_p_value, sd_rep)) +
  geom_polygon(data = area_eps, aes(p, se), inherit.aes = FALSE, fill = "grey94") +
  geom_path(data = curve_eps, aes(p, se), inherit.aes = FALSE, colour = "grey35",
            linewidth = 0.3, linetype = "32") +
  geom_vline(xintercept = 0.05, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(aes(fill = I(fill_col), colour = I(line_col)), shape = 21, size = 1.9,
             stroke = 0.45) +
  band_layers(tibble(g = "fail"), 0, 1, se_rng[2] * 1.08, se_rng[2] * 1.55,
              TY_LAB) +
  scale_y_log10(limits = se_rng * c(1, 1.6), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0)) +
  labs(x = "replication p-value", y = "replication SE (Cohen's d)", tag = "C",
       title = sprintf("Claims not replicated by Tyner et al. (2026) (%s)", CRIT_LABELS[[VERDICT]])) +
  th + theme(plot.title = element_text(size = 7))

# legend of C
key <- tibble(p = c(0.4, 0.6, 0.8, 1), x = 0.05 + (0:3) * 0.22, y = 4.3,
              fill_col = shade("#555555", c(0.4, 0.6, 0.8, 1)))
pLC <- ggplot() +
  annotate("rect", xmin = 0, xmax = 0.25, ymin = 8.55, ymax = 9.25, fill = "grey94") +
  annotate("text", x = 0.32, y = 8.9, hjust = 0, vjust = 0.5, size = 5.8 / .pt, colour = "grey25",
           family = "Helvetica", label = "replication estimate\nwithin \u00b1\u03b5") +
  annotate("segment", x = 0, xend = 0.25, y = 7.6, yend = 7.6, colour = "grey35",
           linewidth = 0.3, linetype = "32") +
  annotate("text", x = 0.32, y = 7.6, hjust = 0, size = 5.8 / .pt, colour = "grey25",
           family = "Helvetica", label = "replication estimate = \u00b1\u03b5") +
  annotate("segment", x = 0.125, xend = 0.125, y = 6.4, yend = 7.0, colour = "grey50",
           linewidth = 0.25, linetype = "22") +
  annotate("text", x = 0.32, y = 6.7, hjust = 0, size = 5.8 / .pt, colour = "grey25",
           family = "Helvetica", label = "replication p-value = .05") +
  annotate("text", x = 0, y = 5.5, hjust = 0, size = 5.8 / .pt, colour = "grey25",
           family = "Helvetica", lineheight = 0.9,
           label = "colour: most probable region\nfill: its probability") +
  geom_point(data = key, aes(x, y, fill = I(fill_col)), colour = "#555555", shape = 21,
             size = 1.9, stroke = 0.45) +
  geom_text(data = key, aes(x, y - 0.55, label = p), size = 5.5 / .pt, colour = "grey30",
            family = "Helvetica") +
  coord_cartesian(xlim = c(0, 1.2), ylim = c(3, 9.6), expand = FALSE, clip = "off") +
  theme_void()

# B.3: regions by criterion
CRIT <- c(sig_same_pattern            = "Significance + direction",
          repli_binary_analyst        = "Subjective",
          repli_binary_meta_success   = "Meta-analysis",
          repli_binary_bma_result     = "Bayesian MA",
          repli_binary_sum_p          = "Sum of p",
          repli_binary_skep_p         = "Sceptical p",
          repli_binary_bf_result      = "Bayes factor",
          repli_binary_bayes_rep      = "Replication BF",
          repli_binary_telescopes     = "Small telescopes",
          repli_binary_wthn_pi        = "Prediction interval",
          repli_binary_rep_wthn       = "Rep. in original CI",
          repli_binary_orig_wthn      = "Original in rep. CI",
          repli_binary_correspondence = "Correspondence test")
as01 <- function(x) ifelse(is.na(x) | x == "", NA_real_,
                           as.numeric(toupper(as.character(x)) %in% c("TRUE", "1")))
dd <- A %>% select(claim_id, all_of(REG)) %>%
  left_join(t %>% select(claim_id, all_of(names(CRIT))), by = "claim_id")
V_LEV <- c("Replicated", "Not replicated")
comp <- bind_rows(lapply(names(CRIT), function(cn) {
  v <- as01(dd[[cn]])
  bind_rows(lapply(c(1, 0), function(val) {
    g <- dd[!is.na(v) & v == val, ]
    tibble(criterion = CRIT[[cn]], verdict = V_LEV[2 - val], n = nrow(g),
           region = REG, p = unname(colMeans(g[, REG, drop = FALSE])))
  }))
})) %>%
  mutate(criterion = factor(criterion, rev(unname(CRIT))),
         verdict = factor(verdict, V_LEV), region = factor(region, REG))
comp_n <- comp %>% distinct(criterion, verdict, n)

pD <- ggplot(comp, aes(p, criterion, fill = region)) +
  geom_col(width = 0.72, position = position_stack(reverse = TRUE)) +
  geom_text(data = comp_n, aes(x = 1.03, y = criterion, label = n), inherit.aes = FALSE,
            hjust = 0, size = 1.9, colour = "grey40", family = "Helvetica") +
  band_layers(tibble(verdict = factor(V_LEV, V_LEV), g = c("rep", "fail")),
              0, 1, -0.55, 0.25, c(rep = "Tyner et al.: replicated", fail = "Tyner et al.: not replicated")) +
  facet_grid(. ~ verdict) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_y_discrete(expand = expansion(add = c(1.3, 0.6))) +
  scale_x_continuous(limits = c(0, 1.13), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  labs(x = "mean posterior probability of each region", y = NULL, tag = "D",
       title = "Replicability outcomes of the 13 criteria of Tyner et al. (2026)\n(numbers: claims to which each applies)") +
  th + theme(plot.title = element_text(size = 7), panel.spacing.x = unit(3, "mm"),
             axis.ticks.y = element_blank(), axis.line.y = element_blank())

# legend
leg <- tibble(region = factor(REG, REG), y = c(9, 8, 6, 5, 4),
              desc = c("list(beta[orig], beta[rep]) > epsilon",
                       "list(abs(beta[orig]), abs(beta[rep])) <= epsilon",
                       "abs(beta[orig]) <= epsilon * ' < ' * beta[rep]",
                       "abs(beta[rep]) <= epsilon * ' < ' * beta[orig]",
                       "one ~ effect < -epsilon"))
pL <- ggplot(leg) +
  geom_tile(aes(0, y, fill = region), width = 0.35, height = 0.55) +
  geom_text(aes(0.3, y + 0.14, label = region), hjust = 0, size = 6.5 / .pt, family = "Helvetica") +
  geom_text(aes(0.3, y - 0.2, label = desc), hjust = 0, size = 5.8 / .pt, parse = TRUE,
            colour = "grey35", family = "Helvetica") +
  annotate("text", x = -0.18, y = c(10, 7), label = c("Agreement", "Disagreement"),
           colour = c("#163F7A", "#7A1712"),
           hjust = 0, fontface = "bold", size = 7 / .pt, family = "Helvetica") +
  annotate("text", x = -0.18, y = 3.2, hjust = 0, vjust = 1, size = 5.8 / .pt,
           colour = "grey35", family = "Helvetica",
           label = "A.2: white line = boundary between\nagreement (below) and\ndisagreement (above);\ndotted line = threshold used\nin A.1, ε = 0.2") +
  scale_fill_manual(values = COL, guide = "none") +
  coord_cartesian(xlim = c(-0.2, 3), ylim = c(0.5, 10.5), expand = FALSE, clip = "off") +
  theme_void()

# layout
side   <- c(rep = lab_s, fail = lab_f)
side_D <- c(rep = "Replicated", fail = "Not replicated")

# A
mk_TyA <- function(g, title, sub) {
  d <- A %>% filter(verdict == side[[g]])
  ggplot(d, aes(pos, 1)) +
    geom_col(width = 1, fill = TY_FILL[[g]]) +
    geom_vline(xintercept = seq_len(nrow(d) - 1) + 0.5, colour = "white", linewidth = 0.08) +
    annotate("text", x = (nrow(d) + 1) / 2, y = 0.58, label = title, colour = "white",
             fontface = "bold", size = 7.5 / .pt, family = "Helvetica") +
    annotate("text", x = (nrow(d) + 1) / 2, y = 0.44, label = sub, colour = "white",
             size = 6 / .pt, family = "Helvetica") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
    labs(x = NULL, y = NULL, tag = NULL) +
    th + theme(axis.text = element_blank(), axis.ticks = element_blank(),
               axis.line = element_blank())
}

mk_A1 <- function(g) {
  d <- A %>% filter(verdict == side[[g]])
  d %>% pivot_longer(all_of(REG), names_to = "region", values_to = "p") %>%
    mutate(region = factor(region, REG)) %>%
    ggplot(aes(pos, p, fill = region)) +
    geom_col(width = 1, position = position_stack(reverse = TRUE)) +
    geom_vline(xintercept = seq_len(nrow(d) - 1) + 0.5, colour = "white", linewidth = 0.08) +
    scale_fill_manual(values = COL, guide = "none") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
    labs(x = if (g == "fail") bquote("each bar is a claim," ~ epsilon == .(EPS_A)) else NULL,
         y = if (g == "rep") "posterior probability" else NULL,
         tag = if (g == "rep") "B.1" else NULL) +
    th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
               axis.line.x = element_blank(),
               axis.title.x = element_text(hjust = 1, size = 6, colour = "grey35"))
}

mk_A2 <- function(g) {
  b <- B %>% filter(verdict == side[[g]])
  b %>% pivot_longer(all_of(REG), names_to = "region", values_to = "p") %>%
    mutate(region = factor(region, REG)) %>%
    ggplot(aes(eps, p)) +
    geom_area(aes(fill = region), position = position_stack(reverse = TRUE)) +
    geom_line(data = b %>% mutate(agree = `both relevant and positive` + `both negligible`),
              aes(eps, agree), colour = "white", linewidth = 0.3) +
    geom_vline(xintercept = EPS_A, linetype = "22", linewidth = 0.25, colour = "grey20") +
    scale_fill_manual(values = COL, guide = "none") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0), breaks = c(0, 0.5, 1)) +
    labs(x = expression("relevance threshold" ~ epsilon ~ "(Cohen's" ~ italic(d) * ")"),
         y = if (g == "rep") "mean posterior probability" else NULL,
         tag = if (g == "rep") "B.2" else NULL) +
    th
}

mk_A3 <- function(g) {
  cc <- comp %>% filter(verdict == side_D[[g]])
  nn <- comp_n %>% filter(verdict == side_D[[g]])
  ggplot(cc, aes(p, criterion, fill = region)) +
    geom_col(width = 0.5, position = position_stack(reverse = TRUE)) +
    geom_text(data = nn, aes(x = 1.03, y = criterion, label = n), inherit.aes = FALSE,
              hjust = 0, size = 1.9, colour = "grey40", family = "Helvetica") +
    scale_fill_manual(values = COL, guide = "none") +
    scale_x_continuous(limits = c(0, 1.13), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
    labs(x = "mean posterior probability of each region", y = NULL,
         tag = if (g == "rep") "B.3" else NULL,
         title = if (g == "rep") "Claims judged replicated by each criterion"
                 else "Claims judged not replicated by each criterion") +
    th + theme(plot.title = element_text(size = 6.5), axis.ticks.y = element_blank(),
               axis.line.y = element_blank(),
               axis.text.y = if (g == "fail") element_blank() else element_text())
}

# C
x_top <- 2 * pnorm(-EPS_A / se_rng[2])
line_labels <- list(
  annotate("text", x = x_top + 0.015, y = se_rng[2], hjust = 0, vjust = 1.2,
           label = "\u00b1\u03b5", size = 6 / .pt, colour = "grey30", family = "Helvetica"),
  annotate("text", x = 0.045, y = se_rng[1], hjust = 0, vjust = 0, angle = 90,
           label = "0.05", size = 5.4 / .pt, colour = "grey30", family = "Helvetica"))

pB_new <- ggplot(fail, aes(repli_p_value, sd_rep)) +
  geom_path(data = curve_eps, aes(p, se), inherit.aes = FALSE, colour = "grey35",
            linewidth = 0.3, linetype = "32") +
  geom_vline(xintercept = 0.05, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(aes(fill = I(fill_col), colour = I(line_col)), shape = 21, size = 1.9,
             stroke = 0.45) +
  line_labels +
  scale_y_log10(limits = se_rng, expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0)) +
  labs(x = "replication p-value", y = "replication SE (Cohen's d)", tag = "B",
       title = "Claims not replicated: replication p-value and SE") +
  th + theme(plot.title = element_text(size = 6.5))

# C, left: outcome of Tyner et al.
pB_ty <- ggplot(fail, aes(repli_p_value, sd_rep)) +
  geom_path(data = curve_eps, aes(p, se), inherit.aes = FALSE, colour = "grey35",
            linewidth = 0.3, linetype = "32") +
  geom_vline(xintercept = 0.05, linetype = "22", linewidth = 0.25, colour = "grey50") +
  geom_point(shape = 21, size = 1.9, stroke = 0.45, fill = TY_FILL[["fail"]],
             colour = TY_FILL[["fail"]]) +
  line_labels +
  scale_y_log10(limits = se_rng, expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0)) +
  labs(x = "replication p-value", y = "replication SE (Cohen's d)", tag = "C",
       title = "Tyner et al.: all not replicated") +
  th + theme(plot.title = element_text(size = 6.5))
pB_new <- pB_new + labs(tag = NULL, y = NULL,
                        title = "Our framework: region of each claim")

# legends
leg_h <- tibble(region = factor(REG, REG), x = c(0, 1.6, 3.1, 4.35, 5.6),
                desc = c("list(beta[orig], beta[rep]) > epsilon",
                         "list(abs(beta[orig]), abs(beta[rep])) <= epsilon",
                         "abs(beta[orig]) <= epsilon * ' < ' * beta[rep]",
                         "abs(beta[rep]) <= epsilon * ' < ' * beta[orig]",
                         "one ~ effect < -epsilon"))
pL_h <- ggplot(leg_h) +
  geom_tile(aes(x, 0, fill = region), width = 0.13, height = 0.5) +
  geom_text(aes(x + 0.1, 0.12, label = region), hjust = 0, size = 6 / .pt, family = "Helvetica") +
  geom_text(aes(x + 0.1, -0.15, label = desc), hjust = 0, size = 5.4 / .pt, parse = TRUE,
            colour = "grey35", family = "Helvetica") +
  annotate("text", x = c(-0.11, 2.99), y = 0.55, label = c("Agreement", "Disagreement"),
           colour = c("#163F7A", "#7A1712"), hjust = 0, fontface = "bold",
           size = 6.5 / .pt, family = "Helvetica") +
  scale_fill_manual(values = COL, guide = "none") +
  coord_cartesian(xlim = c(-0.15, 6.8), ylim = c(-0.45, 0.75), expand = FALSE, clip = "off") +
  theme_void()
key_h <- tibble(p = c(0.4, 0.6, 0.8, 1), x = 1.55 + (0:3) * 0.32,
                fill_col = shade("#555555", c(0.4, 0.6, 0.8, 1)))
pLB <- ggplot(key_h) +
  annotate("text", x = 0, y = 0, hjust = 0, size = 5.8 / .pt, colour = "grey25",
           family = "Helvetica", lineheight = 0.9,
           label = "colour: most probable region\nfill: its probability") +
  geom_point(aes(x, 0.12, fill = I(fill_col)), colour = "#555555", shape = 21,
             size = 1.9, stroke = 0.45) +
  geom_text(aes(x, -0.25, label = p), size = 5.4 / .pt, colour = "grey30",
            family = "Helvetica") +
  coord_cartesian(xlim = c(0, 2.7), ylim = c(-0.5, 0.45), expand = FALSE, clip = "off") +
  theme_void()

# panel labels
sec_head <- function(letter, text)
  ggplot() + theme_void() + labs(tag = paste0(letter, "   ", text)) +
  theme(plot.tag = element_text(face = "bold", size = 9, family = "Helvetica",
                                  hjust = 0, vjust = 0.5),
        plot.tag.position = c(0, 0.5), plot.margin = margin(0, 0, 0, 0))

fig <- wrap_plots(
  mk_TyA("rep",  "Replicated",
         sprintf("%d claims", n_s)),
  mk_TyA("fail", "Not replicated",
         sprintf("%d claims", n_f)),
  mk_A1("rep"), mk_A1("fail"),
  mk_A2("rep"), mk_A2("fail"),
  mk_A3("rep"), mk_A3("fail"),
  pB_ty, pB_new,
  pLB, pL_h,
  sec_head("A", "Tyner et al."), sec_head("B", "Our framework"),
  design = "MM\nAB\nNN\nCD\nEF\nGH\nIJ\n#K\nLL") +
  plot_layout(heights = c(0.05, 0.8, 0.05, 0.8, 0.62, 0.95, 0.95, 0.14, 0.22)) &
  theme(plot.margin = margin(2, 3, 2, 3))

suffix <- paste0(ifelse(SELECTION, "_selcorr", ""),
                 ifelse(VERDICT == "sig_same_pattern", "", paste0("_", sub("repli_binary_", "", VERDICT))))
dir.create("figures", showWarnings = FALSE)
ggsave(sprintf("figures/fig_tyner_ABC%s.pdf", suffix), fig, width = 7.2, height = 9.2,
       units = "in", device = DEV)
ggsave(sprintf("figures/fig_tyner_ABC%s.png", suffix), fig, width = 7.2, height = 9.2,
       units = "in", dpi = 600)

# numbers for the text
comp %>% select(criterion, verdict, n, region, p) %>%
  pivot_wider(names_from = region, values_from = p) %>% print(n = Inf, width = Inf)
B %>% filter(round(eps, 2) %in% c(0.1, 0.2, 0.4)) %>% print(width = Inf)

# conclusions by criterion
if (VERDICT == "sig_same_pattern" && !SELECTION) {
  und <- apply(as.matrix(dd[, REG]), 1, max) < 0.8
  tab_si <- bind_rows(lapply(names(CRIT), function(cn) {
    v <- as01(dd[[cn]]); nr <- !is.na(v) & v == 0; rp <- !is.na(v) & v == 1
    tibble(criterion = CRIT[[cn]], n_rep = sum(rp), n_not = sum(nr),
           both_negl = mean(dd$`both negligible`[nr] >= 0.8),
           both_rel  = mean(dd$`both relevant and positive`[nr] >= 0.8),
           undet_not = mean(und[nr]), undet_rep = mean(und[rp]))
  }))
  print(tab_si %>% mutate(across(both_negl:undet_rep, ~ round(100 * .x))))
  write.csv(tab_si, "results/tyner_criteria_conclusions.csv", row.names = FALSE)
  # LaTeX rows
  TEX_CRIT <- c("Significance + direction" = "Significance and direction",
                "Subjective" = "Analysts' subjective judgement",
                "Original in rep. CI" = "Original in replication 95\\% CI",
                "Rep. in original CI" = "Replication in original 95\\% CI",
                "Prediction interval" = "Replication in 95\\% prediction interval",
                "Meta-analysis" = "Fixed-effect meta-analysis",
                "Bayesian MA" = "Bayesian meta-analysis",
                "Sum of p" = "Sum of $p$-values",
                "Sceptical p" = "Sceptical $p$-value",
                "Small telescopes" = "Small telescopes",
                "Replication BF" = "Replication Bayes factor",
                "Bayes factor" = "Bayes factor",
                "Correspondence test" = "Correspondence test")
  ord <- names(TEX_CRIT)
  rows <- tab_si %>% mutate(criterion = factor(criterion, ord)) %>% arrange(criterion) %>%
    mutate(row = sprintf("%s & %d & %d & %d & %d & %d & %d \\\\", TEX_CRIT[as.character(criterion)],
                         n_rep, n_not, round(100 * both_negl), round(100 * both_rel),
                         round(100 * undet_not), round(100 * undet_rep)))
  writeLines(rows$row, "results/si_table_S1_criteria.tex")
  cat("Written results/tyner_criteria_conclusions.csv and results/si_table_S1_criteria.tex\n")

  # sensitivity to the probability threshold and to epsilon
  sens_row <- function(e, thr) {
    P <- as.matrix(regions(e)[, REG])
    nr <- t$verdict01 == 0; rp <- t$verdict01 == 1
    und <- apply(P, 1, max) < thr
    tibble(eps = e, threshold = thr,
           nr_negl = mean(P[nr, "both negligible"] >= thr), nr_rel = mean(P[nr, "both relevant and positive"] >= thr),
           nr_und  = mean(und[nr]),
           rp_rel  = mean(P[rp, "both relevant and positive"] >= thr), rp_negl = mean(P[rp, "both negligible"] >= thr),
           rp_und  = mean(und[rp]), all_und = mean(und))
  }
  sens <- bind_rows(lapply(c(0.6, 0.7, 0.8, 0.9, 0.95), function(thr) sens_row(EPS_A, thr)),
                    lapply(c(0.1, 0.15, 0.2, 0.25, 0.3), function(e) sens_row(e, 0.8)))
  write.csv(sens, "results/tyner_sensitivity_thresholds.csv", row.names = FALSE)
  sens_tex <- function(lab, i) sprintf("%s & %s \\\\", lab,
                                       paste(round(100 * unlist(sens[i, 3:9])), collapse = " & "))
  writeLines(c("\\multicolumn{8}{@{}l}{\\textit{Probability threshold ($\\varepsilon=0.2$)}}\\\\",
               mapply(sens_tex, c("0.6", "0.7", "0.8", "0.9", "0.95"), 1:5),
               "\\multicolumn{8}{@{}l}{\\textit{Relevance threshold $\\varepsilon$ (probability threshold 0.8)}}\\\\",
               mapply(sens_tex, sprintf("%.2f", c(0.1, 0.15, 0.2, 0.25, 0.3)), 6:10)),
             "results/si_table_thresholds.tex")
  cat("Written results/tyner_sensitivity_thresholds.csv and results/si_table_thresholds.tex\n")
}
