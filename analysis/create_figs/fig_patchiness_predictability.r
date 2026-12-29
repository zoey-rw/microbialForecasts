# What predicts per-taxon forecast skill?
# Forest plot of standardized regression coefficients from a model of forecast
# R-squared on organism traits and predictor sensitivities. Uses only env_cycl
# (seasonality + environment) models that converged at Rhat<1.1. Temperature
# sensitivity and seasonal amplitude are grouped as "Seasonal forcing" to show
# the temperature-explained and residual-seasonality decomposition.

source("source.R")
pacman::p_load(ggplot2, dplyr, tidyr, cowplot, lme4)
options(na.action = "na.omit")

# =============================================================================
# 1. Load and prepare data
# =============================================================================

scores_list <- readRDS(here("data/summary/scoring_metrics_plsr2.rds"))
# converged_list uses "_beta_regression" suffix; scoring_metrics does not.
converged <- unique(gsub("_(combined|beta_regression)$", "",
                         scores_list$converged_list))
cat("Converged models (Rhat<1.1):", length(converged), "\n")

# Restrict to env_cycl models at the observed-site time horizon.
scores_df <- scores_list$scoring_metrics %>%
  filter(model_id %in% converged,
         site_prediction == "New time (observed site)",
         model_name == "env_cycl") %>%
  select(model_id, species, pretty_group, model_name, RMSE.norm, RSQ,
         mean_crps_sample)

# Temporal autocorrelation (rho) and core-level precision
rho_core <- readRDS(here("data/summary/rho_core_sd_effects.rds")) %>%
  filter(time_period == "2013-06_2018-01",
         model_name == "env_cycl") %>%
  mutate(model_id = gsub("_(combined|beta_regression)$", "", model_id)) %>%
  filter(model_id %in% converged) %>%
  select(model_id, taxon, rowname, Mean) %>%
  pivot_wider(names_from = "rowname", values_from = "Mean", values_fn = mean)

# Spatial autocorrelation in raw relative abundances (Moran's I)
moran_df <- readRDS("data/clean/moran_stat.rds") %>%
  select(taxon, mean_morans)

# Month-to-month CV (averaged across sites within a plot)
cv_data <- scores_list$cv_metric_scaled %>%
  filter(model_id %in% converged,
         cv_type == "mean_per_site_cv",
         !is.na(cv)) %>%
  select(model_id, species, cv) %>%
  distinct()

# Seasonal amplitude from the sin/cos terms of the env_cycl fits
seas_amplitude <- readRDS(here("data/summary/seasonal_amplitude.rds"))[[6]] %>%
  filter(time_period == "2013-06_2018-01",
         model_name == "env_cycl") %>%
  mutate(model_id = gsub("_(combined|beta_regression)$", "", model_id)) %>%
  filter(model_id %in% converged) %>%
  select(model_id, taxon, amplitude)

# Standardized effect sizes of each environmental predictor on relative
# abundance (the predictor "sensitivity" measures)
beta_wide <- readRDS(here("data/summary/predictor_effects.rds")) %>%
  filter(time_period == "2013-06_2018-01") %>%
  mutate(model_id = gsub("_(combined|beta_regression)$", "", model_id)) %>%
  filter(model_id %in% converged) %>%
  select(model_id, beta, effSize) %>%
  group_by(model_id, beta) %>%
  summarise(effSize = mean(effSize, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = "beta", values_from = "effSize")

# =============================================================================
# 2. Merge into one analysis data frame
# =============================================================================

df <- scores_df %>%
  left_join(rho_core,   by = c("model_id", "species" = "taxon")) %>%
  left_join(moran_df,   by = c("species" = "taxon")) %>%
  left_join(seas_amplitude, by = c("model_id", "species" = "taxon")) %>%
  left_join(beta_wide,  by = "model_id") %>%
  left_join(cv_data,    by = c("model_id", "species")) %>%
  filter(!is.na(RSQ), !is.na(pretty_group))

# Some columns can come through as list columns from the pivot — flatten them.
list_cols <- names(df)[sapply(df, is.list)]
for (col in list_cols) {
  df[[col]] <- as.numeric(sapply(df[[col]], function(x) if (is.list(x)) x[[1]] else x))
}

cat("env_cycl converged taxa:", nrow(df), "rows,",
    length(unique(df$species)), "taxa\n")
cat("Bacteria:", sum(df$pretty_group == "Bacteria"),
    " Fungi:", sum(df$pretty_group == "Fungi"), "\n")

# =============================================================================
# 3. Scale predictors within group
# =============================================================================

# Standardize predictors globally across both kingdoms (not within kingdom),
# so coefficients in the pooled regression are comparable.
df_scaled <- df %>%
  mutate(
    RSQ_scaled                  = as.numeric(scale(RSQ)),
    `Temporal memory`           = as.numeric(scale(rho)),
    `Seasonal amplitude`        = as.numeric(scale(amplitude)),
    `Core variability`          = as.numeric(scale(1 / precision)),
    `Temporal variability`      = as.numeric(scale(cv)),
    `Spatial autocorrelation`   = as.numeric(scale(mean_morans)),
    Temperature                 = as.numeric(scale(Temperature)),
    Moisture                    = as.numeric(scale(Moisture)),
    pH                          = as.numeric(scale(pH)),
    `Percent C`                 = as.numeric(scale(pC)),
    `EM trees`                 = as.numeric(scale(`Ectomycorrhizal\ntrees`)),
    LAI                         = as.numeric(scale(LAI)),
    Kingdom                     = factor(pretty_group, levels = c("Bacteria","Fungi"))
  )

# =============================================================================
# 4. Fit one pooled model with kingdom as a covariate
# =============================================================================
# Pooling bacteria + fungi (n = ~148) and controlling for kingdom-level
# intercept differences. Kingdom coefficient = mean shift in scaled forecast
# R^2 for fungi relative to bacteria.

base_formula <- RSQ_scaled ~ Kingdom +
  `Temporal memory` + `Seasonal amplitude` + `Core variability` +
  `Temporal variability` + `Spatial autocorrelation` +
  Temperature + Moisture + pH + `Percent C` + `EM trees` + LAI

pooled_mod <- lm(base_formula, data = df_scaled)
cat("Pooled model: n =", nobs(pooled_mod),
    "  R^2 =", round(summary(pooled_mod)$r.squared, 3), "\n")

# =============================================================================
# 5. Extract coefficients into a tidy data frame
# =============================================================================

extract_coefs <- function(mod) {
  cc <- summary(mod)$coefficients
  ci <- confint(mod)
  shared <- intersect(rownames(cc), rownames(ci))
  est <- data.frame(
    term     = shared,
    estimate = cc[shared, "Estimate"],
    se       = cc[shared, "Std. Error"],
    ci_lo    = ci[shared, 1],
    ci_hi    = ci[shared, 2],
    pvalue   = cc[shared, "Pr(>|t|)"],
    stringsAsFactors = FALSE
  )
  est %>%
    filter(term != "(Intercept)") %>%
    mutate(term = gsub("^`|`$", "", term),
           term = gsub("^KingdomFungi$", "Fungi vs. Bacteria", term))
}

coef_df <- extract_coefs(pooled_mod)

# =============================================================================
# 6. Assign categories
# =============================================================================
# Two top-level categories:
#   - "Organism traits" = variables that exist independent of the forecasting
#     model (group identity + raw-data summaries).
#   - "Model-estimated\nparameters" = everything that comes out of the env_cycl
#     model fit. Within this category, the paired Temperature / Seasonal
#     amplitude predictors will appear together at the top because they have
#     the largest absolute effect sizes.
trait_terms <- c("Fungi vs. Bacteria",
                 "Spatial autocorrelation", "Temporal variability")
model_terms <- c("Temperature", "Seasonal amplitude",
                 "Temporal memory", "Core variability",
                 "Moisture", "pH", "Percent C", "EM trees", "LAI")
kingdom_term <- "Fungi vs. Bacteria"

coef_df$category <- case_when(
  coef_df$term %in% trait_terms ~ "Organism traits",
  coef_df$term %in% model_terms ~ "Model-estimated\nparameters",
  TRUE                          ~ NA_character_
)

coef_df$sig_label <- case_when(
  coef_df$pvalue < 0.001 ~ "***",
  coef_df$pvalue < 0.01  ~ "**",
  coef_df$pvalue < 0.05  ~ "*",
  TRUE                   ~ ""
)

# Order: within each category, order by mean absolute estimate (smaller at
# bottom, larger at top). Categories run Organism traits, then
# Model-estimated parameters.
category_order <- c("Organism traits", "Model-estimated\nparameters")

term_order <- coef_df %>%
  group_by(term) %>%
  summarise(mean_abs = mean(abs(estimate), na.rm = TRUE), .groups = "drop") %>%
  left_join(distinct(coef_df, term, category), by = "term") %>%
  arrange(factor(category, levels = category_order), mean_abs) %>%
  pull(term)

coef_df$term     <- factor(coef_df$term, levels = term_order)
coef_df$category <- factor(coef_df$category, levels = category_order)

# =============================================================================
# 7. Forest plot
# =============================================================================

point_color <- "#444444"  # neutral dark grey for pooled coefficients

coef_df$significant <- coef_df$pvalue < 0.05

p_forest <- ggplot(coef_df, aes(x = term, y = estimate)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey50",
             linetype = "dashed") +
  geom_linerange(aes(ymin = ci_lo, ymax = ci_hi), linewidth = 0.7,
                 color = point_color, alpha = 0.85) +
  geom_point(aes(shape = significant), size = 3.2, stroke = 0.9,
             color = point_color) +
  geom_text(aes(y = pmax(ci_hi, 0) + 0.08, label = sig_label),
            size = 3.5, show.legend = FALSE, vjust = 0.5, fontface = "bold",
            color = point_color) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y",
             switch = "y") +
  coord_flip() +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "p < 0.05", "FALSE" = "n.s."),
                     name = NULL) +
  labs(x = NULL,
       y = expression("Standardized effect on forecast R"^2)) +
  theme_bw(base_size = 13) +
  theme(
    strip.placement   = "outside",
    strip.background  = element_rect(fill = "grey93", color = NA),
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 10,
                                     margin = margin(r = 5)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.spacing      = unit(0.8, "lines"),
    legend.position    = "top",
    legend.text        = element_text(size = 11),
    legend.margin      = margin(b = -5),
    plot.margin        = margin(8, 12, 5, 5),
    axis.text.y        = element_text(size = 11)
  ) +
  guides(shape = guide_legend(override.aes = list(size = 2.8)))

cat("Pooled n =", nobs(pooled_mod),
    " Pooled model R^2 =", round(summary(pooled_mod)$r.squared, 3), "\n")

# =============================================================================
# 8. Panel B: forecast error vs. mean relative abundance, split by kingdom
# Mean abundance is the strongest single correlate of forecast skill but is not
# a term in the pooled model above, so it gets its own panel (moved here from
# the supplementary abundance/amplitude figure; that figure keeps panels A-B).
# =============================================================================

hindcast_data <- load_hindcasts()
mean_abun <- hindcast_data %>%
  filter(model_id %in% unique(df$model_id), !is.na(truth),
         fcast_period != "hindcast") %>%
  group_by(model_id) %>%
  summarise(mean_abun = mean(truth, na.rm = TRUE), .groups = "drop")

abun_df <- df %>%
  ungroup() %>%
  select(model_id, pretty_group, RMSE.norm) %>%
  inner_join(mean_abun, by = "model_id") %>%
  filter(!is.na(RMSE.norm), !is.na(mean_abun))

cat("Panel B n =", nrow(abun_df), "\n")
for (kg in c("Bacteria", "Fungi")) {
  d <- dplyr::filter(abun_df, pretty_group == kg)
  s <- suppressWarnings(cor.test(d$mean_abun, d$RMSE.norm, method = "spearman"))
  cat(sprintf("SPEARMAN %s B(err~abun): rho=%.2f p=%.2g\n", kg, s$estimate, s$p.value))
}

# Does the abundance-error relationship also hold within bacterial ranks?
rank_of_model <- readRDS(here("data/summary/rho_core_sd_effects.rds")) %>%
  filter(rowname == "rho") %>%
  transmute(model_id = gsub("_(combined|beta_regression)$", "", model_id),
            model_name, pretty_group, rho = Mean,
            rank = as.character(only_rank)) %>%
  filter(model_id %in% converged)
stopifnot(!anyDuplicated(rank_of_model$model_id))

for (rk in c("genus", "family", "order", "class", "phylum", "functional")) {
  d <- abun_df %>%
    inner_join(select(rank_of_model, model_id, rank), by = "model_id") %>%
    filter(pretty_group == "Bacteria", rank == rk)
  s <- suppressWarnings(cor.test(d$mean_abun, d$RMSE.norm, method = "spearman"))
  cat(sprintf("SPEARMAN Bacteria %s (err~abun): rho=%.2f p=%.2g n=%d\n",
              rk, s$estimate, s$p.value, nrow(d)))
}

# Fitted temporal memory (rho) vs. forecast R2, with and without environmental
# predictors in the model
memory_df <- scores_list$scoring_metrics %>%
  filter(site_prediction == "New time (observed site)",
         model_name %in% c("cycl_only", "env_cycl")) %>%
  select(model_id, RSQ) %>%
  inner_join(rank_of_model, by = "model_id")
for (mn in c("cycl_only", "env_cycl")) for (kg in c("Bacteria", "Fungi")) {
  d <- filter(memory_df, model_name == mn, pretty_group == kg)
  s <- suppressWarnings(cor.test(d$rho, d$RSQ, method = "spearman"))
  cat(sprintf("MEMORY %s %s: median rho=%.3f | rho vs R2: %.2f p=%.2g n=%d\n",
              mn, kg, median(d$rho), s$estimate, s$p.value, nrow(d)))
}

# Month-to-month correlation in the observed abundances: residuals after site
# and date effects, paired between consecutive months within a plot
month_to_month <- function(d) {
  d$t <- as.integer(substr(d$dateID, 1, 4)) * 12L + as.integer(substr(d$dateID, 5, 6))
  y <- log(-log(1 - pmin(pmax(d$truth, 1e-5), 1 - 1e-5)))
  r <- resid(lm(y ~ siteID + factor(t), data = d))
  prev <- match(paste(d$plotID, d$t - 1L), paste(d$plotID, d$t))
  cor(r, r[prev], use = "complete.obs")
}
observed_memory <- hindcast_data %>%
  filter(model_id %in% memory_df$model_id[memory_df$model_name == "cycl_only"],
         !is.na(truth), fcast_period != "hindcast") %>%
  group_by(model_id, pretty_group, siteID, plotID, dateID) %>%
  summarise(truth = mean(truth), .groups = "drop") %>%
  group_by(model_id, pretty_group) %>%
  group_modify(~ data.frame(r = month_to_month(.x))) %>%
  ungroup() %>%
  summarise(median_r = median(r), n = n())
cat("Observed month-to-month correlation (site and date removed):\n")
print(as.data.frame(observed_memory))

p_scatter <- ggplot(abun_df,
                    aes(x = mean_abun, y = RMSE.norm, color = pretty_group)) +
  geom_point(alpha = 0.4, size = 2) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1.1) +
  ggpubr::stat_cor(aes(label = paste(after_stat(r.label), after_stat(p.label),
                                     sep = "~")),
                   method = "spearman", cor.coef.name = "rho",
                   label.x.npc = 0.38, label.y.npc = 0.70, size = 3.5,
                   show.legend = FALSE) +
  scale_x_sqrt() +
  scale_color_manual(values = kingdom_colors, name = NULL) +
  labs(x = "Mean observed relative abundance (sqrt scale)",
       y = "Relative forecast error (nRMSE)") +
  # Tag via ggplot's own plot.tag (own layout cell) -- a plot_grid overlay
  # label at x=0 collides with the rotated y-axis title.
  labs(tag = "B") +
  theme_bw(base_size = 12) +
  theme(legend.position  = "bottom",
        panel.grid.minor = element_blank(),
        plot.tag         = element_text(face = "bold", size = 16))

# =============================================================================
# 9. Combine and save
# =============================================================================

combined <- plot_grid(
  p_forest, p_scatter,
  ncol = 1, rel_heights = c(3, 1.2),
  labels = c("A", ""), label_size = 16
)

out_dir <- here("figures")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

ggsave(file.path(out_dir, "fig_patchiness_predictability.png"), combined,
       width = 9, height = 10, dpi = 200)
cat("Saved: figures/fig_patchiness_predictability.png\n")

# =============================================================================
# 10. Print model summaries for sanity
# =============================================================================

cat("\n--- Pooled model ---\n")
print(summary(pooled_mod))

cat("\n=== DONE ===\n")
