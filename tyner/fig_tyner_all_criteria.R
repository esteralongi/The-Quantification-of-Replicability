# fig_tyner_all_criteria.R

crits <- c("sig_same_pattern", "repli_binary_analyst", "repli_binary_orig_wthn",
           "repli_binary_rep_wthn", "repli_binary_meta_success", "repli_binary_wthn_pi",
           "repli_binary_sum_p", "repli_binary_telescopes", "repli_binary_bayes_rep",
           "repli_binary_bma_result", "repli_binary_skep_p", "repli_binary_correspondence",
           "repli_binary_bf_result")
SELECTION <- FALSE
for (VERDICT in crits) {
  message("criterion: ", VERDICT)
  source("fig_tyner_ABC.R")
}
rm(VERDICT)
