# payne_direct_sensitivity.R

settings <- list(main     = c(tau = "italy",   mu = "sceptical"),
                 tau_loo  = c(tau = "loo_ml5", mu = "sceptical"),
                 tau_weak = c(tau = "weak",    mu = "sceptical"),
                 tau_hz   = c(tau = "holzmeister", mu = "sceptical"),
                 mu_wide  = c(tau = "italy",   mu = "wide"),
                 mu_italy = c(tau = "italy",   mu = "italy"))
MAKE_FIG <- FALSE
out <- NULL
for (nm in names(settings)) {
  message("== setting: ", nm)
  PRIOR <- settings[[nm]][["tau"]]; PRIOR_MU <- settings[[nm]][["mu"]]
  source("payne_direct_taxonomy.R")
  col <- data.frame(branch = tree$branch, metric = tree$metric, value = tree$report, stringsAsFactors = FALSE)
  names(col)[3] <- nm
  out <- if (is.null(out)) col else merge(out, col, by = c("branch", "metric"), sort = FALSE)
}
rm(PRIOR, PRIOR_MU, MAKE_FIG)
print(out, row.names = FALSE)
write.csv(out, "results/payne_direct_sensitivity.csv", row.names = FALSE)

