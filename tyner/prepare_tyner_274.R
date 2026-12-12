# prepare_tyner_274.R

library(dplyr)

load(file.path("data-raw", "analysis data and code package 15 Dec 2025 1708", "analyst data.RData"))
# data

repli <- repli_outcomes %>% filter(repli_version_of_record, !is_covid)
orig  <- orig_outcomes %>% distinct(claim_id, .keep_all = TRUE) %>%
  select(-paper_id, -is_covid)

d <- repli %>%
  left_join(orig, by = "claim_id") %>%
  left_join(repli_binary, by = "report_id") %>%
  left_join(paper_metadata %>% distinct(paper_id, .keep_all = TRUE) %>%
              select(paper_id, COS_pub_category), by = "paper_id")

# information of each estimate
info <- function(stat_type, df, eff_df, n, eff_n) {
  ifelse(!is.na(stat_type) & stat_type == "t",
         coalesce(eff_df, df), coalesce(eff_n, n))
}

crit <- c("repli_binary_analyst", "repli_binary_orig_wthn", "repli_binary_rep_wthn",
          "repli_binary_meta_success", "repli_binary_wthn_pi", "repli_binary_sum_p",
          "repli_binary_telescopes", "repli_binary_bayes_rep", "repli_binary_bma_result",
          "repli_binary_skep_p", "repli_binary_correspondence", "repli_binary_bf_result")

out <- d %>%
  mutate(
    m_orig = info(orig_stat_type, orig_stat_dof_1, original_effective_df1_reference,
                  orig_sample_size_value, original_effective_sample_size),
    m_rep  = info(repli_stat_type, repli_stat_dof_1, repli_effective_df1,
                  repli_sample_size_value, repli_effective_sample_size),
    # sign: positive in the original direction
    r_orig = abs(orig_conv_r),
    r_rep  = ifelse(repli_pattern_criteria_met, 1, -1) * abs(repli_conv_r),
    sig_same_pattern = as.integer(repli_score_criteria_met)) %>%
  group_by(paper_id) %>% mutate(weight_paper = 1 / n()) %>% ungroup() %>%
  mutate(aggregated_multi = !is.na(manylabs_type) & manylabs_type == "aggregation",
         usable = !is.na(r_orig) & !is.na(r_rep) & !is.na(m_orig) & !is.na(m_rep)) %>%
  select(paper_id, claim_id, report_id, COS_pub_category, repli_type, manylabs_type,
         orig_stat_type, repli_stat_type, orig_effect_size_type_repli, repli_effect_size_type,
         r_orig, m_orig, r_rep, m_rep, repli_p_value, repli_pattern_criteria_met,
         sig_same_pattern, all_of(crit), aggregated_multi, weight_paper, usable)

# checks
stopifnot(n_distinct(out$claim_id) == 274, n_distinct(out$paper_id) == 164,
          sum(out$sig_same_pattern) == 151)
cat("claims:", nrow(out), " usable (r and m for both studies):", sum(out$usable),
    " papers:", n_distinct(out$paper_id[out$usable]), "\n")

write.csv(out, "data/tyner_274_pairs.csv", row.names = FALSE)
