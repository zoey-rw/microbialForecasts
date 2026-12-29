#!/usr/bin/env Rscript
# Run ON SCC: combine chain files for all env_cycl taxa.
# Self-contained — only needs coda package.
# Writes combined files + convergence CSV to output_dir.
#
# Usage on SCC:
#   module load R/4.4.0
#   Rscript combine_all_env_cycl_remote.R

library(coda)

base_dir <- "/projectnb/dietzelab/zrwerbin/microbialForecasts/data/model_outputs/cloglog_beta_driver_uncertainty/env_cycl"
output_dir <- file.path(base_dir, "combined_output")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

taxa <- list.dirs(base_dir, recursive = FALSE, full.names = FALSE)
taxa <- taxa[taxa != "combined_output"]
cat("Processing", length(taxa), "taxa\n")

results <- list()

for (taxon in taxa) {
  chain_dir <- file.path(base_dir, taxon)
  chain_files <- sort(list.files(chain_dir, pattern = "samples_.*chain[0-9].*\\.rds$",
                                 full.names = TRUE))
  if (length(chain_files) < 2) next

  cat(sprintf("%-35s %d chains ... ", taxon, length(chain_files)))

  # Deduplicate: keep largest file per chain number
  chain_nums <- as.integer(gsub(".*chain(\\d+).*", "\\1", basename(chain_files)))
  chain_sizes <- file.info(chain_files)$size
  keep <- character()
  for (cn in sort(unique(chain_nums))) {
    idx <- which(chain_nums == cn)
    keep <- c(keep, chain_files[idx[which.max(chain_sizes[idx])]])
  }
  chain_files <- keep

  # Read chains
  chains_raw <- lapply(chain_files, function(f) {
    s <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.null(s)) return(NULL)
    if ("samples" %in% names(s)) as.matrix(s$samples)
    else if (is.matrix(s)) s
    else NULL
  })
  chains_raw <- Filter(Negate(is.null), chains_raw)
  if (length(chains_raw) < 2) { cat("SKIP (<2 valid)\n"); next }

  iters <- sapply(chains_raw, nrow)
  max_iter <- max(iters)
  long_idx <- which(iters == max_iter)

  # Prefer longer chains if >=3 available
  if (length(long_idx) >= 3) {
    chains_raw <- chains_raw[long_idx]
    iters <- iters[long_idx]
  }
  min_iter <- min(iters)

  # Truncate to match
  chains <- lapply(chains_raw, function(ch) {
    n <- nrow(ch)
    as.mcmc(ch[(n - min_iter + 1):n, ])
  })
  combined <- as.mcmc.list(chains)

  # Gelman on major params
  pc <- grep("^(beta|intercept|rho|precision|site_effect_sd|sigma_proc|legacy)",
             colnames(chains[[1]]), value = TRUE)
  gd <- tryCatch(
    gelman.diag(combined[, pc], multivariate = FALSE)$psrf,
    error = function(e) NULL
  )
  max_rhat <- if (!is.null(gd)) max(gd[, "Point est."], na.rm = TRUE) else NA
  converged <- !is.na(max_rhat) && max_rhat < 1.1

  # Build combined output from first chain file template
  template <- readRDS(chain_files[1])
  template$samples <- combined
  all_s <- do.call(rbind, lapply(combined, as.matrix))
  template$param_summary <- list(
    means = data.frame(Mean = colMeans(all_s), SD = apply(all_s, 2, sd),
                       param = colnames(all_s)),
    quantiles = as.data.frame(t(apply(all_s, 2, quantile,
                                      probs = c(0.025, 0.25, 0.5, 0.75, 0.975))))
  )
  template$param_summary$quantiles$param <- colnames(all_s)
  if (!is.null(gd)) template$gelman <- gd
  template$metadata$nchain <- length(chains)
  template$metadata$niter <- min_iter

  out_file <- file.path(output_dir, paste0("samples_env_cycl_", taxon,
    "_20130601_20180101_with_legacy_covariate_beta_regression.rds"))
  saveRDS(template, out_file)

  cat(sprintf("%d ch x %d iter, Rhat=%.3f %s\n",
              length(chains), min_iter, max_rhat,
              ifelse(converged, "OK", "")))

  results[[length(results) + 1]] <- data.frame(
    taxon = taxon, nchains = length(chains), niter = min_iter,
    max_rhat = max_rhat, converged = converged,
    stringsAsFactors = FALSE
  )
}

# Save convergence summary
res_df <- do.call(rbind, results)
write.csv(res_df, file.path(output_dir, "convergence_summary.csv"), row.names = FALSE)
cat("\n=== SUMMARY ===\n")
cat("Total:", nrow(res_df), "\n")
cat("Converged (<1.1):", sum(res_df$converged), "\n")
cat("Poor:", sum(!res_df$converged), "\n")
cat("\nOutput in:", output_dir, "\n")
