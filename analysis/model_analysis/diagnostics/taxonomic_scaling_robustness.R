# Robustness of the "taxonomic scaling" finding (forecast accuracy vs taxonomic rank)
# Run from project root: Rscript analysis/model_analysis/diagnostics/taxonomic_scaling_robustness.R
# Output: figures/taxonomic_scaling_robustness.csv (+ figures/taxonomic_scaling_robustness_medians.csv)
suppressPackageStartupMessages(library(dplyr))
has_jt <- requireNamespace("clinfun", quietly = TRUE)

sc <- readRDS(here::here("data/summary/scoring_metrics_plsr2.rds"))
S  <- as.data.frame(sc$scoring_metrics)
S[] <- lapply(S, function(x) if (is.factor(x)) as.character(x) else x)
strip <- function(x) sub("_beta_regression$", "", x)
conv_weak   <- strip(sc$converged_list)
conv_strict <- strip(sc$converged_strict_list)

rank_levels <- c("Genus","Family","Order","Class","Phylum")
S$rank <- dplyr::case_when(
  grepl("^genus_",  S$rank_name) ~ "Genus",  grepl("^family_", S$rank_name) ~ "Family",
  grepl("^order_",  S$rank_name) ~ "Order",  grepl("^class_",  S$rank_name) ~ "Class",
  grepl("^phylum_", S$rank_name) ~ "Phylum", TRUE ~ "Functional")
S$rank <- factor(S$rank, levels = c(rank_levels, "Functional"))
S <- S[grepl("observed", S$site_prediction), ]
stopifnot(!any(duplicated(S[, c("model_id", "model_name")])))   # one row per model

metrics <- c(RMSE.norm = "lower", CRPS_truncated = "lower", RSQ = "higher", RSQ.1 = "higher")
lab <- c(RMSE.norm = "nRMSE", CRPS_truncated = "CRPS", RSQ = "RSQ", RSQ.1 = "RSQ.1")

get_data <- function(kingdom, metric, model = "env_cycl", conv = conv_weak) {
  d <- S[S$pretty_group == kingdom & S$model_name == model & S$model_id %in% conv, ]
  d$y <- d[[metric]]
  d[is.finite(d$y), c("model_id", "rank", "y")]
}

# All model structures pooled, as tax_ranks.r does (it has no model_name filter): the same taxon then
# contributes up to 3 rows (pseudoreplication). agg = TRUE averages the metric within taxon instead.
get_data_pooled <- function(kingdom, metric, conv = conv_strict, agg = FALSE) {
  d <- S[S$pretty_group == kingdom & S$model_id %in% conv, ]
  d$y <- d[[metric]]; d <- d[is.finite(d$y), ]
  if (agg) d <- d |> group_by(rank, rank_name, species) |> summarise(y = mean(y), model_id = first(model_id), .groups = "drop")
  as.data.frame(d[, c("model_id", "rank", "y")])
}
res <- list(); add <- function(...) res[[length(res) + 1]] <<- data.frame(..., stringsAsFactors = FALSE)

inA <- function(r, S) if (identical(S, "Taxonomic")) r != "Functional" else r %in% S
# one row per contrast. estimate = (A - B) in the analysed scale; A "better" depends on metric direction
emit <- function(kingdom, metric, variant, contrast, A, B, test, est, p, d, scale) {
  dirn <- metrics[[metric]]
  better <- if (is.na(est) || est == 0) NA else if (dirn == "lower") est < 0 else est > 0
  add(kingdom = kingdom, metric = lab[[metric]], variant = variant, contrast = contrast, test = test,
      estimate = est, scale = scale,
      median_A = median(d$y[inA(d$rank, A)]), median_B = median(d$y[inA(d$rank, B)]),
      n_A = sum(inA(d$rank, A)), n_B = sum(inA(d$rank, B)),
      p_value = p, significant = !is.na(p) && p < 0.05,
      A_better = better, direction = ifelse(is.na(better), NA, ifelse(better, "A more accurate", "B more accurate")))
}

analyse <- function(d, kingdom, metric, variant, include_fg = TRUE, do_extra = TRUE) {
  d <- droplevels(d)
  if (!include_fg) d <- droplevels(d[d$rank != "Functional", ])
  tax <- d[d$rank != "Functional", ]
  pairs <- list(c("Phylum","Genus"), c("Class","Genus"), c("Class","Phylum"))
  has <- function(a, b) all(c(a, b) %in% as.character(d$rank)) &&
    sum(d$rank == a) >= 2 && sum(d$rank == b) >= 2
  tr <- function(y) y   # scale handled by caller via d$y
  # Tukey (ANOVA) on analysed response
  if (nlevels(d$rank) >= 2) {
    tk <- TukeyHSD(aov(y ~ rank, data = d))$rank
    for (pr in pairs) if (has(pr[1], pr[2])) {
      rn <- paste0(pr[1], "-", pr[2]); sg <- 1
      if (!rn %in% rownames(tk)) { rn <- paste0(pr[2], "-", pr[1]); sg <- -1 }  # TukeyHSD orientation follows factor order
      if (!rn %in% rownames(tk)) next
      emit(kingdom, metric, variant, paste(pr, collapse = " vs "), pr[1], pr[2], "ANOVA+Tukey HSD",
           sg * tk[rn, "diff"], tk[rn, "p adj"], d, "mean diff (analysed scale)")
    }
  }
  if (nrow(tax) > 5 && nlevels(droplevels(tax$rank)) >= 2 && do_extra) {
    # Wilcoxon pairwise, Holm across the whole family (same family as Tukey)
    if (nlevels(d$rank) >= 2) {
      pw <- suppressWarnings(pairwise.wilcox.test(d$y, d$rank, p.adjust.method = "holm", exact = FALSE))$p.value
      for (pr in pairs) if (has(pr[1], pr[2])) {
        p <- tryCatch(pw[pr[1], pr[2]], error = function(e) NA)
        if (is.na(p)) p <- tryCatch(pw[pr[2], pr[1]], error = function(e) NA)
        emit(kingdom, metric, variant, paste(pr, collapse = " vs "), pr[1], pr[2], "Wilcoxon (Holm)",
             median(d$y[d$rank == pr[1]]) - median(d$y[d$rank == pr[2]]), p, d, "median diff")
      }
    }
    kw <- kruskal.test(y ~ rank, data = d)
    emit(kingdom, metric, variant, "omnibus (any rank difference)", NA, NA, "Kruskal-Wallis", NA, kw$p.value, d, "NA")
    # ordered trend genus -> phylum (taxonomic ranks only); positive rho = metric rises with rank breadth
    tx <- tax; tx$ord <- as.integer(factor(tx$rank, levels = rank_levels))
    ct <- suppressWarnings(cor.test(tx$ord, tx$y, method = "spearman", exact = FALSE))
    emit(kingdom, metric, variant, "ordered trend genus->phylum", "Phylum", "Genus", "Spearman rho (rank order vs metric)",
         unname(ct$estimate), ct$p.value, tx, "rho")
    ck <- suppressWarnings(cor.test(tx$ord, tx$y, method = "kendall", exact = FALSE))
    emit(kingdom, metric, variant, "ordered trend genus->phylum", "Phylum", "Genus", "Kendall tau (JT-equivalent)",
         unname(ck$estimate), ck$p.value, tx, "tau")
    if (has_jt) {
      jt <- clinfun::jonckheere.test(tx$y, tx$ord, alternative = "two.sided")
      emit(kingdom, metric, variant, "ordered trend genus->phylum", "Phylum", "Genus", "Jonckheere-Terpstra",
           unname(ct$estimate), jt$p.value, tx, "sign from Spearman rho")
    }
    # broad (class+phylum) vs fine (genus+family)
    br <- tax$y[tax$rank %in% c("Class","Phylum")]; fi <- tax$y[tax$rank %in% c("Genus","Family")]
    if (length(br) >= 2 && length(fi) >= 2) {
      w <- suppressWarnings(wilcox.test(br, fi, exact = FALSE))
      emit(kingdom, metric, variant, "broad(class+phylum) vs fine(genus+family)", c("Class","Phylum"), c("Genus","Family"),
           "Wilcoxon", median(br) - median(fi), w$p.value, tax, "median diff")
    }
    # functional vs pooled taxonomic
    fg <- d$y[d$rank == "Functional"]
    if (length(fg) >= 2) {
      w <- suppressWarnings(wilcox.test(fg, tax$y, exact = FALSE))
      emit(kingdom, metric, variant, "functional vs all-taxonomic pooled", "Functional", "Taxonomic", "Wilcoxon",
           median(fg) - median(tax$y), w$p.value, d, "median diff")
      tt <- t.test(fg, tax$y)
      emit(kingdom, metric, variant, "functional vs all-taxonomic pooled", "Functional", "Taxonomic", "Welch t (analysed scale)",
           mean(fg) - mean(tax$y), tt$p.value, d, "mean diff")
    }
  }
}

for (k in c("Bacteria", "Fungi")) {
  # A + B: baseline, all metrics
  for (m in names(metrics)) analyse(get_data(k, m), k, m, "A/B baseline: env_cycl, weak-converged, with FG")
  m <- "RMSE.norm"; d0 <- get_data(k, m)
  analyse(d0, k, m, "A baseline, taxonomic ranks only (no FG)", include_fg = FALSE)
  # C
  dl <- d0; dl$y <- log(dl$y); analyse(dl, k, m, "C(i) log(nRMSE) response")
  # D
  q <- quantile(d0$y, 0.95)
  analyse(d0[d0$y <= q, ], k, m, "D(i) drop nRMSE > 95th pct")
  dw <- d0; dw$y <- pmin(dw$y, q); analyse(dw, k, m, "D(ii) winsorized at 95th pct")
  cell <- table(d0$rank); keep <- names(cell)[cell >= 5]
  analyse(d0[d0$rank %in% keep, ], k, m, "D(iii) cells with n<5 removed")
  # F: figure-script-equivalent pooled-model sets
  analyse(get_data_pooled(k, m, conv_strict), k, m, "F(i) all 3 model types pooled, strict (= tax_ranks.r figure)")
  analyse(get_data_pooled(k, m, conv_weak),   k, m, "F(i) all 3 model types pooled, weak")
  analyse(get_data_pooled(k, m, conv_strict, agg = TRUE), k, m, "F(ii) pooled, one mean per taxon, strict")
  analyse(get_data_pooled(k, m, conv_weak, agg = TRUE),   k, m, "F(ii) pooled, one mean per taxon, weak")
  analyse(get_data_pooled(k, m, conv_strict), k, m, "F(i) pooled strict, no FG", include_fg = FALSE)
  # E
  analyse(get_data(k, m, conv = conv_strict), k, m, "E(i) strict-converged (Rhat<1.05)")
  analyse(get_data(k, m, conv = conv_strict), k, m, "E(i) strict-converged, no FG", include_fg = FALSE)
  for (mod in c("cycl_only", "env_cov")) {
    analyse(get_data(k, m, model = mod), k, m, paste0("E(ii) model=", mod))
    analyse(get_data(k, m, model = mod), k, m, paste0("E(ii) model=", mod, ", no FG"), include_fg = FALSE)
  }
}

out <- bind_rows(res)
dir.create("figures", showWarnings = FALSE)
write.csv(out, here::here("figures/taxonomic_scaling_robustness.csv"), row.names = FALSE)

# effect-size table: median / n by rank for each kingdom x metric x model x converged set
rows <- list()
for (k in c("Bacteria", "Fungi")) for (m in names(metrics)) for (mod in c("env_cycl","cycl_only","env_cov"))
  for (cs in c("weak","strict")) {
    d <- get_data(k, m, mod, if (cs == "weak") conv_weak else conv_strict)
    g <- d |> group_by(rank) |> summarise(n = n(), median = median(y), q25 = quantile(y,.25), q75 = quantile(y,.75), .groups = "drop")
    tx <- d$y[d$rank != "Functional"]
    g <- bind_rows(g, data.frame(rank = "ALL_TAXONOMIC", n = length(tx), median = median(tx), q25 = quantile(tx,.25), q75 = quantile(tx,.75)))
    rows[[length(rows)+1]] <- cbind(kingdom = k, metric = lab[[m]], model = mod, converged = cs, g)
  }
med <- bind_rows(rows)
write.csv(med, here::here("figures/taxonomic_scaling_robustness_medians.csv"), row.names = FALSE)
cat("JT available:", has_jt, "\nSaved: figures/taxonomic_scaling_robustness.csv\n")
