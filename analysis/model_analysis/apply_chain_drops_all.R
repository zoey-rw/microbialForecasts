#!/usr/bin/env Rscript
# Apply chain-drops for all fixable taxa across env_cycl, cycl_only, and env_cov.
# Reads chain-drop analysis CSVs, drops the identified bad chain from each
# combined samples file, recomputes Gelman and param_summary, and saves.

source("../../source.R")
library(coda)

base_dir <- here("data/model_outputs/cloglog_beta_driver_uncertainty")

# Load chain-drop analyses
drops <- list()

# env_cycl
f <- file.path(base_dir, "env_cycl/combined_output/chain_drop_analysis.csv")
if (file.exists(f)) {
  df <- read.csv(f)
  fixable <- df[!is.na(df$after_drop) & df$after_drop < 1.1 & df$full_max_rhat >= 1.1, ]
  for (i in seq_len(nrow(fixable))) {
    drops[[paste0("env_cycl_", fixable$taxon[i])]] <- list(
      model_type = "env_cycl", taxon = fixable$taxon[i],
      drop_chain = fixable$best_drop[i],
      before = fixable$full_max_rhat[i], expected = fixable$after_drop[i])
  }
}

# cycl_only and env_cov
for (mtype in c("cycl_only", "env_cov")) {
  f <- file.path(base_dir, paste0(mtype, "_chain_drop_analysis.csv"))
  if (!file.exists(f)) next
  df <- read.csv(f)
  fixable <- df[df$would_converge == TRUE & df$full_max_rhat >= 1.1, ]
  for (i in seq_len(nrow(fixable))) {
    drops[[paste0(mtype, "_", fixable$taxon[i])]] <- list(
      model_type = mtype, taxon = fixable$taxon[i],
      drop_chain = fixable$best_drop_chain[i],
      before = fixable$full_max_rhat[i], expected = fixable$rhat_after_drop[i])
  }
}

cat("Total chain-drops to apply:", length(drops), "\n\n")

succeeded <- 0
failed <- 0

for (key in names(drops)) {
  info <- drops[[key]]
  mtype <- info$model_type
  taxon <- info$taxon
  drop_chain <- info$drop_chain

  # Find sample file
  pattern <- paste0("samples_", mtype, "_", taxon, "_20130601_20180101_with_legacy_covariate_beta_regression.rds")
  f <- file.path(base_dir, mtype, pattern)
  if (!file.exists(f)) {
    cat(sprintf("  SKIP %-10s %-30s (file not found)\n", mtype, taxon))
    failed <- failed + 1
    next
  }

  s <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(s) || !inherits(s$samples, "mcmc.list")) {
    cat(sprintf("  SKIP %-10s %-30s (can't read or not mcmc.list)\n", mtype, taxon))
    failed <- failed + 1
    next
  }

  nchains <- length(s$samples)
  if (is.na(drop_chain) || drop_chain < 1 || drop_chain > nchains || nchains < 3) {
    cat(sprintf("  SKIP %-10s %-30s (invalid drop_chain=%s, nchains=%d)\n",
                mtype, taxon, drop_chain, nchains))
    failed <- failed + 1
    next
  }

  # Drop the chain
  s$samples <- s$samples[-drop_chain]
  if ("samples2" %in% names(s) && inherits(s$samples2, "mcmc.list")) {
    s$samples2 <- s$samples2[-drop_chain]
  }

  # Recompute param_summary
  remaining <- s$samples
  all_s <- do.call(rbind, lapply(remaining, as.matrix))
  s$param_summary <- list(
    means = data.frame(Mean = colMeans(all_s), SD = apply(all_s, 2, sd), param = colnames(all_s)),
    quantiles = as.data.frame(t(apply(all_s, 2, quantile, probs = c(0.025, 0.25, 0.5, 0.75, 0.975))))
  )
  s$param_summary$quantiles$param <- colnames(all_s)

  # Recompute Gelman
  param_cols <- grep("^(beta|intercept|rho|precision|site_effect_sd)", colnames(remaining[[1]]), value = TRUE)
  gd <- tryCatch(
    gelman.diag(remaining[, param_cols], multivariate = FALSE)$psrf,
    error = function(e) NULL
  )
  s$gelman <- gd
  s$metadata$chains_dropped <- drop_chain
  s$metadata$nchain <- length(remaining)

  new_max <- if (!is.null(gd)) max(gd[, "Point est."], na.rm = TRUE) else NA

  saveRDS(s, f)
  succeeded <- succeeded + 1
  cat(sprintf("  OK   %-10s %-30s drop ch%d: %.2f -> %.3f\n",
              mtype, taxon, drop_chain, info$before, new_max))
}

cat(sprintf("\nDone: %d succeeded, %d skipped/failed\n", succeeded, failed))
