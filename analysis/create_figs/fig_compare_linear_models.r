# Compare different models to evaluate the benefit of including environmental predictors vs just seasonality
library(ggallin)
source("source.R")
set.seed(1)  # fixes point jitter and label placement between runs


# Scoring metrics aggregated by taxon/model
scores_list = readRDS(here("data", "summary/scoring_metrics_plsr2.rds"))
converged = scores_list$converged_strict_list


# Raw hindcast data from current parquet (via duckdb, memory-efficient)
# load_hindcasts() also reconstructs pretty_group from rank_name/species
hindcast_data_df <- load_hindcasts(
  fcast_period = "hindcast",
  observed_only = TRUE
)
hindcast_data_df <- hindcast_data_df[!is.na(truth)]

# Determine taxon column name
if ("taxon_name" %in% names(hindcast_data_df)) {
  taxon_col <- "taxon_name"
} else if ("taxon" %in% names(hindcast_data_df)) {
  taxon_col <- "taxon"
} else if ("species" %in% names(hindcast_data_df)) {
  taxon_col <- "species"
} else {
  stop("No taxon column found")
}

# Scatter: use all taxa so observed vs forecast spans the full range.
# Exclude rows with NA pretty_group so the figure only shows Bacteria/Fungi panels.
scatter_data <- hindcast_data_df %>% filter(!is.na(pretty_group))

if (nrow(scatter_data) > 0 && "pretty_group" %in% names(scatter_data) &&
    length(unique(scatter_data$pretty_group[!is.na(scatter_data$pretty_group)])) > 0) {
  scatter_overall =
    ggplot(scatter_data, aes(x = med, y = truth, group = model_name)) +
    geom_point(aes(color = pretty_group), alpha = 0.15, show.legend = FALSE) +
    scale_color_manual(values = kingdom_colors, na.value = "gray50") +
    geom_smooth(method = "lm", se = FALSE, color = 1) +
    theme_classic(base_size = 18) +
    facet_grid(pretty_group ~ model_name, labeller = labeller(model_name = model.labs), scales = "free") +
    xlab("Plot forecast") +
    ylab("Plot observation") +
    stat_cor(aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~")), p.accuracy = 0.001,
      label.y.npc = 0.95, label.x.npc = 0.05, size = 6, label.sep = "\n") +
    geom_abline(slope = 1, intercept = 0, linetype = 2)
  scatter_overall <- tag_facet(scatter_overall, tag_pool = LETTERS, x = 0.001)
  scatter_overall
} else {
  cat("Warning: No data available for scatter plot - missing pretty_group or no data\n")
  scatter_overall <- NULL
}


if (!is.null(scatter_overall)) {
  # ── Panel G: per-taxon benefit of adding environment to seasonality ──────────
  # Paired ΔR² (env_cycl − cycl_only) for each taxon that converged under both
  # predictor sets. Most taxa sit at or below zero: adding measured environmental
  # drivers does not improve forecast R² beyond the seasonal cycle. Because the
  # hindcasts supply observed forecast-period drivers (only measurement
  # uncertainty propagated), this reflects collinearity of the dynamic drivers
  # with season rather than an inability to forecast future drivers.
  converged_base_delta <- gsub("_beta_regression$", "",
                               scores_list$converged_strict_list)
  delta_rsq <- scores_list$scoring_metrics %>%
    filter(model_id %in% converged_base_delta,
           site_prediction == "New time (observed site)",
           !is.na(pretty_group)) %>%
    select(species, pretty_group, model_name, RSQ) %>%
    tidyr::pivot_wider(names_from = model_name, values_from = RSQ) %>%
    filter(!is.na(cycl_only), !is.na(env_cycl)) %>%
    mutate(d_rsq = env_cycl - cycl_only)

  # Discrete y plots the first level at the bottom; list Fungi first so Bacteria
  # sits on top, matching the Bacteria-top / Fungi-bottom order of panels A–F.
  delta_rsq <- delta_rsq %>%
    mutate(pretty_group = factor(pretty_group, levels = c("Fungi", "Bacteria")))

  delta_annot <- delta_rsq %>%
    group_by(pretty_group) %>%
    summarise(n = n(),
              pct_up = round(100 * mean(d_rsq > 0)),
              p = wilcox.test(env_cycl, cycl_only, paired = TRUE)$p.value,
              .groups = "drop") %>%
    # Short in-figure label (p-value and n are reported in the caption); placed
    # above the improved side, clear of the extreme-taxa labels.
    mutate(lab  = paste0(pct_up, "% of taxa improved"),
           ypos = as.integer(pretty_group) + 0.55)

  # Label a few extreme taxa on each side of each violin (most-helped and
  # most-hurt by adding environment). Names prettified for display.
  n_label <- 3
  extreme_taxa <- delta_rsq %>%
    group_by(pretty_group) %>%
    mutate(r_lo = rank(d_rsq,  ties.method = "first"),
           r_hi = rank(-d_rsq, ties.method = "first")) %>%
    filter(r_lo <= n_label | r_hi <= n_label) %>%
    ungroup() %>%
    mutate(label = gsub("_", " ", species),
           label = paste0(toupper(substr(label, 1, 1)), substring(label, 2)))

  if (requireNamespace("ggrepel", quietly = TRUE)) library(ggrepel)

  # Horizontal violins (kingdom on y) so the wide panel is not squashed.
  deltaR2_panel <- ggplot(delta_rsq, aes(d_rsq, pretty_group, fill = pretty_group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    # Directional guide anchored at the zero line so it is immediately clear
    # which side means "adding environment helped".
    annotate("segment", x = 0.015, xend = 0.17, y = 0.28, yend = 0.28,
             arrow = grid::arrow(length = unit(0.18, "cm")),
             color = "grey25", linewidth = 0.5) +
    annotate("text", x = 0.015, y = 0.06, hjust = 0, vjust = 1, size = 4.6,
             fontface = "italic", color = "grey25",
             label = "adding environment improves R²") +
    annotate("segment", x = -0.015, xend = -0.17, y = 0.28, yend = 0.28,
             arrow = grid::arrow(length = unit(0.18, "cm")),
             color = "grey25", linewidth = 0.5) +
    annotate("text", x = -0.015, y = 0.06, hjust = 1, vjust = 1, size = 4.6,
             fontface = "italic", color = "grey25",
             label = "adding environment lowers R²") +
    geom_violin(alpha = 0.4, color = NA, show.legend = FALSE) +
    geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.8, show.legend = FALSE) +
    geom_jitter(width = 0, height = 0.08, alpha = 0.3, size = 1.5, show.legend = FALSE) +
    ggrepel::geom_text_repel(
      data = extreme_taxa, aes(x = d_rsq, y = pretty_group, label = label),
      inherit.aes = FALSE, size = 3.9, color = "grey15", segment.color = "grey65",
      min.segment.length = 0, box.padding = 0.45, max.overlaps = Inf, seed = 1,
      nudge_y = ifelse(extreme_taxa$d_rsq < 0, -0.30, 0.22), direction = "both") +
    # Place the "% improved" summary on the improved (right / ΔR² > 0) side so it
    # reads with the data it describes, not over the unimproved left tail.
    geom_text(data = delta_annot, aes(x = Inf, y = ypos, label = lab),
              hjust = 1.03, vjust = 0.5, size = 5, fontface = "bold",
              inherit.aes = FALSE) +
    scale_fill_manual(values = kingdom_colors) +
    scale_x_continuous(expand = expansion(mult = c(0.16, 0.12))) +
    scale_y_discrete(expand = expansion(add = c(1.5, 1.0))) +
    labs(y = NULL,
         x = expression(atop(
           "Change in forecast "*italic(R)^2*" from adding environmental predictors",
           Delta*italic(R)^2~"(env + seasonality − seasonality)"))) +
    theme_classic(base_size = 18) +
    theme(plot.margin = unit(c(0.5, 1, 0.5, 1), "cm"))

  # Composite figure: scatter grid (A–F) over the per-taxon ΔR² panel (G).
  fig_composite <- ggpubr::ggarrange(scatter_overall, deltaR2_panel,
                                     nrow = 2, heights = c(2, 1.1),
                                     labels = c("", "G"),
                                     font.label = list(size = 20))
  png(here("figures","model_r2_by_kingdom.png"), width = 1200, height = 1220)
  print(fig_composite)
  dev.off()

  # Forecast horizon by model type (same layout as R²: kingdom x model type)
  converged_base <- gsub("_beta_regression$", "", converged)
  horizon_combined <- NULL
  if (file.exists(here("data", "summary/fcast_horizon_df.rds"))) {
    fcast_horizon_in <- readRDS(here("data", "summary/fcast_horizon_df.rds"))
    horizon_data <- fcast_horizon_in[[3]] %>%
      filter(model_id %in% converged_base,
             metric == "rsq",
             horizon_parameter == "rsq_fcast_horizon") %>%
      rename(forecast_horizon = value) %>%
      filter(!is.na(forecast_horizon) & is.finite(forecast_horizon))
    if (nrow(horizon_data) > 0 && "model_name" %in% names(horizon_data) && "pretty_group" %in% names(horizon_data)) {
      horizon_plot <- ggplot(horizon_data,
                            aes(x = model_name, y = forecast_horizon, fill = pretty_group)) +
        geom_violin(alpha = 0.6, draw_quantiles = 0.5, show.legend = FALSE) +
        geom_point(shape = 21, fill = "white", size = 1.5, alpha = 0.5,
                   position = position_jitterdodge(dodge.width = 0.9, jitter.width = 0.15),
                   show.legend = FALSE) +
        scale_fill_manual(values = kingdom_colors) +
        facet_grid(pretty_group ~ ., scales = "free_y") +
        scale_x_discrete(labels = model.labs) +
        theme_classic(base_size = 16) +
        xlab("Model type") +
        ylab("Forecast horizon (months)")
      horizon_combined <- tag_facet(horizon_plot, tag_pool = c("G", "H"), x = 0.02)
    }
  }
  if (!is.null(horizon_combined)) {
    combined_fig <- ggarrange(scatter_overall, horizon_combined, nrow = 2, heights = c(1.2, 0.8))
    png(here("figures", "model_r2_and_horizon_by_kingdom.png"), width = 1200, height = 1100, res = 150)
    print(combined_fig)
    dev.off()
    cat("Saved: figures/model_r2_and_horizon_by_kingdom.png (R² + forecast horizon by model type)\n")
  }
} else {
  cat("Warning: scatter_overall plot not created - skipping figure generation\n")
}

p_diag <- ggscatter(hindcast_data_df, x = "med", y = "truth",
					add = "reg.line", color = "pretty_group"
) + facet_grid(pretty_group~model_name) +
	xlab("Median prediction estimate") + ylab("Observed plot mean") +
	stat_cor(
		aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~"))) +
	ggtitle("Overall prediction accuracy")  +
	geom_abline(slope=1, intercept=0, linetype=2)
ggsave(here("figures", "linear_model_accuracy_by_group_model.png"), p_diag, width = 10, height = 8, dpi = 200)

p_mean_diag <- ggscatter(hindcast_data_df, x = "mean", y = "truth",
					add = "reg.line", color = "model_name"
) + facet_grid(fcast_period~model_name) +
	xlab("Mean prediction estimate") + ylab("Observed plot mean") +
	stat_cor(
		aes(label = paste(..rr.label.., ..p.label.., sep = "~`,`~"))) + ggtitle("Overall prediction accuracy")
ggsave(here("figures", "linear_model_accuracy_mean_by_period_model.png"), p_mean_diag, width = 10, height = 8, dpi = 200)
cat("Saved: figures/linear_model_accuracy_mean_by_period_model.png\n")
