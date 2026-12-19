# si_tables.R

tax  <- read.csv("results/payne_direct_taxonomy_tau-italy_mu-sceptical.csv", stringsAsFactors = FALSE)
sens <- read.csv("results/payne_direct_sensitivity.csv", stringsAsFactors = FALSE)

LAB <- c(P_overall_3 = "$P_{\\mathrm{overall},3}$", P_non_null_3 = "$P_{\\mathrm{non\\text{-}null},3}$",
         P_pos_3 = "$P_{\\mathrm{pos},3}$", P_neg_3 = "$P_{\\mathrm{neg},3}$", P_null_3 = "$P_{\\mathrm{null},3}$",
         setNames(sprintf("$P_{\\mathrm{cond}\\given O=%d,3}$", 1:5), sprintf("P_cond_O%d_m2", 1:5)),
         P_beta = "$P_\\beta$",
         P_gen_overall_3 = "$P_{\\mathrm{gen,overall},3}$", P_gen_non_null_3 = "$P_{\\mathrm{gen,non\\text{-}null},3}$",
         P_gen_pos_3 = "$P_{\\mathrm{gen,pos},3}$", P_gen_neg_3 = "$P_{\\mathrm{gen,neg},3}$",
         P_gen_null_3 = "$P_{\\mathrm{gen,null},3}$",
         P_c_pos_3 = "$P_{\\mathrm{c,pos},3}$", P_c_neg_3 = "$P_{\\mathrm{c,neg},3}$", P_c_null_3 = "$P_{\\mathrm{c,null},3}$",
         P_pos_par = "$P(\\beta_{S+1}>\\varepsilon\\given y)$", P_null_par = "$P(|\\beta_{S+1}|\\le\\varepsilon\\given y)$",
         P_neg_par = "$P(\\beta_{S+1}<-\\varepsilon\\given y)$",
         P_pos_p = "$P_{\\mathrm{pos},S+1}$", P_null_p = "$P_{\\mathrm{null},S+1}$", P_neg_p = "$P_{\\mathrm{neg},S+1}$",
         P_overall_l = "$P_{\\mathrm{overall},-1}$", P_null_l = "$P_{\\mathrm{null},-1}$",
         P_non_null_l = "$P_{\\mathrm{non\\text{-}null},-1}$", P_pos_l = "$P_{\\mathrm{pos},-1}$",
         P_neg_l = "$P_{\\mathrm{neg},-1}$")
COND <- sprintf("P_cond_O%d_m2", 1:5)
HOR  <- c("P_overall_3", "P_non_null_3", "P_pos_3", "P_neg_3", "P_null_3")
BR_LOO <- "retrospective (target: original)"

get_row <- function(d, branch, metric) {
  r <- d[d$branch == branch & d$metric == metric, ]
  if (nrow(r) != 1) stop("missing or duplicated row: ", branch, " / ", metric)
  r
}
header <- function(text, ncol) sprintf("\\multicolumn{%d}{@{}l}{\\textit{%s}}\\\\", ncol, text)

# Monte Carlo standard errors
fe <- function(x) ifelse(x < 0.001, "$<$0.001", sprintf("%.3f", x))
strip_dag <- function(x) {
  x <- gsub("\\$\\^\\{\\\\dagger\\}\\$", "", as.character(x))  # drop conditional dagger
  x <- gsub("<", "$<$", x, fixed = TRUE); x <- gsub(">", "$>$", x, fixed = TRUE)  # math-mode < > for the table
  x
}
fm <- function(x) ifelse(x == 0, "0", sprintf("%.4f", x))
row_s2 <- function(metric, branch_h = "hierarchical", with_ind = FALSE, cond = FALSE) {
  h <- get_row(tax, branch_h, metric)
  if (with_ind) {
    i <- get_row(tax, "independence", metric)
    ind <- c(strip_dag(i$report), fm(i$mcse))
    draws <- if (cond) sprintf("%d / %d", i$n_draws, h$n_draws) else as.character(h$n_draws)
  } else {
    ind <- c("--", "--"); draws <- as.character(h$n_draws)
  }
  sprintf("%s & %s & %s & %s & %s & %s \\\\", LAB[[metric]], ind[1], ind[2],
          strip_dag(h$report), fm(h$mcse), draws)
}
s2 <- c(header("Generative", 6), row_s2("P_beta"),
        header("Horizontal", 6),
        sapply(c("P_overall_3", "P_pos_3", "P_neg_3", "P_null_3", "P_non_null_3"),
               row_s2, with_ind = TRUE),
        sapply(COND, row_s2, with_ind = TRUE, cond = TRUE),
        header("Vertical", 6),
        sapply(c("P_gen_overall_3", "P_gen_pos_3", "P_gen_neg_3", "P_gen_null_3",
                 "P_gen_non_null_3", "P_c_pos_3", "P_c_neg_3", "P_c_null_3"), row_s2),
        header("Leave-one-out (original, $s=1$)", 6),
        sapply(c("P_overall_l", "P_pos_l", "P_neg_l", "P_null_l", "P_non_null_l"),
               row_s2, branch_h = BR_LOO),
        header("Prediction: new laboratory, probability that its effect is in each region", 6),
        sapply(c("P_pos_par", "P_neg_par", "P_null_par"), row_s2, branch_h = "prospective (parameter)"),
        header("Prediction: new laboratory ($n=146$), probability of each conclusion", 6),
        sapply(c("P_pos_p", "P_neg_p", "P_null_p"), row_s2, branch_h = "prospective"))
writeLines(unname(s2), "results/si_table_S2_mcse.tex")

# prior sensitivity
SET <- c("main", "tau_loo", "tau_weak", "tau_hz", "mu_wide", "mu_italy")
f2 <- function(x) ifelse(x < 0.001, "$<$0.001", ifelse(x < 0.01, sprintf("%.3f", x), sprintf("%.2f", x)))
row_s3 <- function(metric, branch) {
  r <- get_row(sens, branch, metric)
  sprintf("%s & %s \\\\", LAB[[metric]], paste(strip_dag(unlist(r[SET])), collapse = " & "))
}
s3 <- c(header("Independence limit", 7),
        sapply(c(HOR, COND), row_s3, branch = "independence"),
        header("Hierarchical model", 7),
        sapply(c(HOR, COND, "P_beta", "P_gen_overall_3", "P_gen_non_null_3", "P_gen_pos_3",
                 "P_gen_neg_3", "P_gen_null_3", "P_c_pos_3", "P_c_neg_3", "P_c_null_3"),
               row_s3, branch = "hierarchical"),
        header("New laboratory: probability that its effect is in each region", 7),
        sapply(c("P_pos_par", "P_null_par", "P_neg_par"), row_s3, branch = "prospective (parameter)"),
        header("New laboratory ($n=146$): probability of each conclusion", 7),
        sapply(c("P_pos_p", "P_null_p", "P_neg_p"), row_s3, branch = "prospective"),
        header("Leave-one-out (original, $s=1$)", 7),
        sapply(c("P_overall_l", "P_null_l", "P_non_null_l", "P_pos_l", "P_neg_l"),
               row_s3, branch = BR_LOO))
writeLines(unname(s3), "results/si_table_S3_sensitivity.tex")
cat("Written results/si_table_S2_mcse.tex and results/si_table_S3_sensitivity.tex\n")
