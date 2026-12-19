# fit_cache.R
# Shared fit cache: every (study, prior) is fitted once and reused across all
# tables and figures, so the numbers are identical everywhere.
# source("fit_cache.R") at the top of each script that fits or reads a fit.

FIT_DIR <- "results/fits"

# canonical key for a fit, e.g. fit_key("Payne", "loo_ml5", "sceptical")
fit_key <- function(study, prior, mu) sprintf("%s_tau-%s_mu-%s", study, prior, mu)

.fit_path <- function(key) file.path(FIT_DIR, paste0(gsub("[^A-Za-z0-9._-]+", "_", key), ".rds"))

# fit if the cache is cold, otherwise load; always returns the stanfit
fit_or_load <- function(key, fitter) {
  f <- .fit_path(key)
  if (file.exists(f)) { message("  [cache] load ", key); return(readRDS(f)) }
  fit <- fitter()
  dir.create(FIT_DIR, recursive = TRUE, showWarnings = FALSE)
  saveRDS(fit, f); message("  [cache] save ", key)
  fit
}

# save an already-computed fit (for producers that fit their own way, e.g. fit_conv)
save_fit <- function(key, fit) {
  dir.create(FIT_DIR, recursive = TRUE, showWarnings = FALSE)
  saveRDS(fit, .fit_path(key)); invisible(fit)
}

# load a cached fit; error if absent (for consumers that must not refit)
load_fit <- function(key) {
  f <- .fit_path(key)
  if (!file.exists(f)) stop("missing cached fit '", key,
                            "': run the producer script (ml5_all_studies.R / payne_direct_taxonomy.R) first")
  message("  [cache] load ", key); readRDS(f)
}

has_fit <- function(key) file.exists(.fit_path(key))

# Consistent probability formatting across tables: rule of three for absent events.
# est: estimate k/M (full precision); M: post-warmup draws for this estimate.
fmt_bound <- function(est, M) {
  M <- rep(M, length.out = length(est))
  vapply(seq_along(est), function(j) {
    e <- est[j]; m <- M[j]
    if (is.na(e))        "--"
    else if (e == 0)     paste0("$<$", format(signif(3 / m, 1), scientific = FALSE))  # <3/M
    else if (e >= 0.01)  sprintf("%.2f", e)
    else                 format(signif(e, 2), scientific = FALSE)                      # small present value
  }, character(1))
}
