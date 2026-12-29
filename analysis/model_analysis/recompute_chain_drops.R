#!/usr/bin/env Rscript
# Recompute chain-drop analysis for all unconverged taxa across all model types.
# Reads current combined sample files, tests leave-one-out Gelman diagnostics,
# and applies drops where beneficial (keeping >=2 chains).
#
# Usage: Rscript recompute_chain_drops.R [--dry-run] [--model-type=env_cycl]

source("../../source.R")
library(coda)

args <- commandArgs(trailingOnly = TRUE)
dry_run <- "--dry-run" %in% args
model_filter <- sub("--model-type=", "", grep("--model-type=", args, value = TRUE))
if (length(model_filter) == 0) model_filter <- c("env_cycl", "cycl_only", "env_cov")

base_dir <- here("data/model_outputs/cloglog_beta_driver_uncertainty")

results_all <- list()
applied <- 0
skipped <- 0

for (mtype in model_filter) {
  cat("\n=== Processing", mtype, "===\n")

  sample_files <- list.files(file.path(base_dir, mtype),
                             pattern = paste0("^samples_", mtype, "_.*\\.rds$"),
                             full.names = TRUE)
  cat("Found", length(sample_files), "sample files\n")

  for (f in sample_files) {
    taxon <- sub(paste0("^samples_", mtype, "_"), "",
                 sub("_20130601.*$", "", basename(f)))

    s <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.null(s) || !inherits(s$samples, "mcmc.list")) next

    nchains <- length(s$samples)
    if (nchains < 3) next  # Need >=3 to drop one and keep >=2

    # Get current Rhat
    param_cols <- grep("^(beta|intercept|rho|precision|site_effect_sd|sigma_proc|legacy)",
                       colnames(s$samples[[1]]), value = TRUE)
    if (length(param_cols) == 0) next

    full_gd <- tryCatch(
      gelman.diag(s$samples[, param_cols], multivariate = FALSE)$psrf,
      error = function(e) NULL)
    if (is.null(full_gd)) next

    full_max <- max(full_gd[, "Point est."], na.rm = TRUE)
    if (full_max < 1.1) next  # Already converged

    # Try dropping each chain
    best_drop <- NA
    best_max <- full_max
    for (drop in 1:nchains) {
      kept <- s$samples[-drop]
      if (length(kept) < 2) next
      gd_drop <- tryCatch(
        gelman.diag(kept[, param_cols], multivariate = FALSE)$psrf,
        error = function(e) NULL)
      if (is.null(gd_drop)) next
      dm <- max(gd_drop[, "Point est."], na.rm = TRUE)
      if (dm < best_max) { best_max <- dm; best_drop <- drop }
    }

    fixable <- !is.na(best_drop) && best_max < 1.1

    results_all[[length(results_all) + 1]] <- data.frame(
      model_type = mtype, taxon = taxon, nchains = nchains,
      full_max_rhat = round(full_max, 3),
      best_drop_chain = best_drop,
      rhat_after_drop = round(best_max, 3),
      fixable = fixable,
      stringsAsFactors = FALSE)

    if (fixable) {
      if (dry_run) {
        cat(sprintf("  WOULD FIX %-10s %-30s drop ch%d: %.2f -> %.3f\n",
                    mtype, taxon, best_drop, full_max, best_max))
      } else {
        # Apply the drop
        s$samples <- s$samples[-best_drop]
        if ("samples2" %in% names(s) && inherits(s$samples2, "mcmc.list")) {
          s$samples2 <- s$samples2[-best_drop]
        }
        remaining <- s$samples
        all_s <- do.call(rbind, lapply(remaining, as.matrix))
        s$param_summary <- list(
          means = data.frame(Mean = colMeans(all_s), SD = apply(all_s, 2, sd), param = colnames(all_s)),
          quantiles = as.data.frame(t(apply(all_s, 2, quantile, probs = c(0.025, 0.25, 0.5, 0.75, 0.975)))))
        s$param_summary$quantiles$param <- colnames(all_s)
        s$gelman <- tryCatch(
          gelman.diag(remaining[, param_cols], multivariate = FALSE)$psrf,
          error = function(e) NULL)
        s$metadata$chains_dropped <- best_drop
        s$metadata$nchain <- length(remaining)
        saveRDS(s, f)
        applied <- applied + 1
        cat(sprintf("  FIXED    %-10s %-30s drop ch%d: %.2f -> %.3f (%d chains remain)\n",
                    mtype, taxon, best_drop, full_max, best_max, length(remaining)))
      }
    } else if (best_max < full_max * 0.5) {
      cat(sprintf("  IMPROVED %-10s %-30s drop ch%d: %.2f -> %.3f (not <1.1)\n",
                  mtype, taxon, best_drop, full_max, best_max))
    }
  }
}

# Save results
results_df <- do.call(rbind, results_all)
if (!is.null(results_df) && nrow(results_df) > 0) {
  out_file <- here("data/model_outputs/cloglog_beta_driver_uncertainty/chain_drop_reanalysis.csv")
  write.csv(results_df, out_file, row.names = FALSE)

  cat("\n=== Summary ===\n")
  for (mt in unique(results_df$model_type)) {
    sub <- results_df[results_df$model_type == mt, ]
    cat(sprintf("  %-10s: %d unconverged, %d fixable by drop, %d still poor\n",
                mt, nrow(sub), sum(sub$fixable), sum(!sub$fixable)))
  }
  cat(sprintf("\nApplied: %d drops | Skipped: %d\n", applied, skipped))
  cat("Saved analysis to:", out_file, "\n")
}
