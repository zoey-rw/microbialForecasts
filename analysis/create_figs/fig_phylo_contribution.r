source("source.R")
options(scipen=999)

library(treeio)
library(ggpubr)
library(ggtree)
library(scales)
library(ggrepel)

# Slim inputs (the fan-tree plots need the `tax` table for tip->phylum mapping).
# Falls back to the full workspace only if the slim file is absent.
slim_path <- here("data/clean/phylo_inputs_slim.rds")
if (file.exists(slim_path)) {
	tax <- readRDS(slim_path)$tax
} else {
	load(here("data/phylo_workspace.Rdata"))
}
if ("package:speedyseq" %in% search()) detach("package:speedyseq", unload = TRUE)
if ("package:phyloseq" %in% search()) detach("package:phyloseq", unload = TRUE)

# Load phylo analysis results
results <- readRDS(here("data/summary/phylo_analysis_results.rds"))

phylogenetic_results = results$phylogenetic_results
sig_for_plot = results$sig_for_plot
aot_results = results$aot_results
tree_for_k = results$tree_for_k
trait_data = results$trait_data
full_phylo_res = results$res_out
phylo_res_means = results$phylo_res_means
null_ses = results$null_ses

# Filter to environmental traits only (exclude scoring metrics)
traits_to_keep <- c("Temperature", "Moisture", "pH", "pC", "LAI", "Ecto")
trait_labels <- c(Temperature = "Temperature", Moisture = "Moisture",
									pH = "pH", pC = "Percent C", LAI = "LAI",
									Ecto = "Ectomycorrhizal trees")

# Filter and set factor levels for consistent ordering
phylo_res_means <- phylo_res_means %>%
	filter(!is.na(rank) & trait.name %in% traits_to_keep) %>%
	mutate(trait.name = factor(trait.name, levels = traits_to_keep))

# Clade-size-matched null expectation (from the permutation test) for the overlay
# band on the contribution-index figure and the standardized-effect-size panel.
null_overlay <- null_ses %>%
	filter(trait.name %in% traits_to_keep) %>%
	mutate(trait.name = factor(trait.name, levels = traits_to_keep),
				 rank = factor(as.character(rank),
				 							levels = c("phylum", "class", "order", "family", "genus"),
				 							ordered = TRUE))

full_phylo_res <- full_phylo_res %>%
	filter(!is.na(rank) & trait.name %in% traits_to_keep) %>%
	mutate(trait.name = factor(trait.name, levels = traits_to_keep))

# Merge full results with means for Tukey test
phylo_to_plot <- merge(full_phylo_res, phylo_res_means)

safe_tukey <- function(x, y, y.offset = 0) {
	# Drop non-finite values and any ranks with fewer than 2 observations
	ok <- is.finite(y)
	x <- x[ok]; y <- y[ok]
	if (length(unique(x)) < 2) {
		maxs <- tibble(x = unique(x), tot = tapply(y, x, max) + y.offset * max(abs(y)))
		return(maxs %>% mutate(Letters_Tukey = "a"))
	}
	keep_levels <- names(which(table(x) >= 2))
	if (length(keep_levels) < 2) {
		maxs <- tibble(x = unique(x), tot = tapply(y, x, max) + y.offset * max(abs(y)))
		return(maxs %>% mutate(Letters_Tukey = "a"))
	}
	tryCatch(tukey(x = x, y = y, y.offset = y.offset),
					 error = function(e) {
					 	maxs <- tibble(x = unique(x), tot = tapply(y, x, max) + y.offset * max(abs(y)))
					 	maxs %>% mutate(Letters_Tukey = "a")
					 })
}

tukey_phylo_rank <- phylo_to_plot %>%
	filter(is.finite(contributionindex)) %>%
	group_by(trait.name) %>%
	reframe(safe_tukey(x = as.character(rank), y = contributionindex, y.offset = 0))
tukey_phylo_rank$rank <- tukey_phylo_rank$x %>%
	ordered(levels = rev(c("genus","family","order","class","phylum")))
tukey_phylo_rank <- merge(tukey_phylo_rank,
													phylo_res_means %>% select(upper_limit, rank, trait.name))
tukey_phylo_rank$trait.name <- factor(tukey_phylo_rank$trait.name, levels = traits_to_keep)

# Contribution index figure
phylo_ci <- ggplot(phylo_res_means,
			 aes(x = as.numeric(rank),
			 		y = mean_ContributionIndex,
			 		color = trait.name))  +
	# Grey band = central 95% of the clade-size-matched null; dashed line = null mean.
	# Observed points above the band exceed the clade-size expectation.
	geom_ribbon(data = null_overlay,
							aes(x = as.numeric(rank), ymin = null_lower, ymax = null_upper),
							inherit.aes = FALSE, fill = "grey70", alpha = 0.35) +
	geom_line(data = null_overlay,
						aes(x = as.numeric(rank), y = null_mean),
						inherit.aes = FALSE, color = "grey40", linetype = "dashed", linewidth = 0.6) +
	geom_pointrange(aes(ymax = upper_limit, ymin = lower_limit),
									size = 1.2, linewidth = 1.5, show.legend = FALSE) +
	facet_wrap(~trait.name, scales = "free_y", ncol = 3,
						 labeller = labeller(trait.name = trait_labels)) +
	geom_text(data = tukey_phylo_rank,
						aes(x = as.numeric(rank), y = upper_limit + .005, label = Letters_Tukey),
						show.legend = FALSE, color = "black", size = 4, fontface = "italic",
						inherit.aes = FALSE) +
	scale_x_continuous(breaks = 1:5,
										 labels = c("Phylum", "Class", "Order", "Family", "Genus")) +
	scale_color_manual(values = c(Temperature = "#D55E00", Moisture = "#56B4E9",
																pH = "#0072B2", pC = "#009E73",
																LAI = "#E69F00", Ecto = "#CC79A7")) +
	xlab("Taxonomic rank") +
	ylab("Mean phylogenetic contribution index") +
	theme_bw(base_size = 14) +
	theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
				strip.background = element_rect(fill = "white"),
				strip.text = element_text(face = "bold", size = 12),
				panel.grid.minor = element_blank())

ggsave(here("figures","phylo_ci.png"), phylo_ci, width = 9, height = 7, dpi = 300)
cat("Saved: figures/phylo_ci.png\n")

# Standardized-effect-size panel: observed contribution index vs the clade-size
# matched null, expressed as (observed - null mean) / null SD. Points above the
# dotted line at +1.96 exceed the null at ~95%; points below 0 are less
# conserved than random (the genus-rank signature of trait conservatism).
# Single panel, one line per predictor, so the shared trend (signal high at deep
# ranks, dropping below the null by genus) is the picture rather than something the
# reader assembles from six facets. Each line is labelled directly at its Phylum
# (start) end so the audience does not need colour to tell lines apart.
start_lab <- c(Temperature = "Temperature", Moisture = "Moisture", pH = "pH",
							 pC = "Percent C", LAI = "LAI", Ecto = "EM trees")
start_labels <- null_overlay %>% filter(rank == "phylum") %>%
	mutate(lab = start_lab[as.character(trait.name)])

phylo_ses <- ggplot(null_overlay,
			 aes(x = as.numeric(rank), y = SES, color = trait.name, group = trait.name)) +
	# Null band: SES within +/-1.96 is indistinguishable from the clade-size null.
	annotate("rect", xmin = -Inf, xmax = Inf, ymin = -1.96, ymax = 1.96,
					 fill = "grey85", alpha = 0.9) +
	annotate("text", x = 5.5, y = 0, label = "null", hjust = 0, fontface = "italic",
					 color = "grey45", size = 3.3) +
	annotate("text", x = 3, y = 6.1, label = "↑ variation concentrated at deep lineages",
					 color = "grey25", size = 3.5) +
	annotate("text", x = 3, y = -6.1, label = "↓ close relatives respond alike",
					 color = "grey25", size = 3.5) +
	geom_hline(yintercept = 0, color = "grey55", linewidth = 0.3) +
	geom_line(linewidth = 1.1) +
	geom_point(size = 3) +
	geom_text_repel(data = start_labels, aes(label = lab),
									nudge_x = -0.45, hjust = 1, direction = "y", seed = 1,
									size = 4, fontface = "bold", box.padding = 0.25,
									segment.size = 0.3, segment.color = "grey65",
									min.segment.length = 0, show.legend = FALSE) +
	scale_x_continuous(breaks = 1:5,
										 labels = c("Phylum", "Class", "Order", "Family", "Genus"),
										 expand = expansion(mult = c(0.30, 0.13))) +
	scale_y_continuous(breaks = seq(-6, 6, 3)) +
	coord_cartesian(ylim = c(-6.6, 6.6), clip = "off") +
	scale_color_manual(values = c(Temperature = "#D55E00", Moisture = "#56B4E9",
																pH = "#0072B2", pC = "#009E73",
																LAI = "#E69F00", Ecto = "#CC79A7"),
										 guide = "none") +
	labs(x = "Taxonomic rank  (broad → fine)",
			 y = "Standardized effect size  (observed − null) / null SD") +
	theme_bw(base_size = 14) +
	theme(panel.grid.minor = element_blank())

ggsave(here("figures","phylo_ci_ses.png"), phylo_ses, width = 9, height = 6.4, dpi = 300)
cat("Saved: figures/phylo_ci_ses.png\n")

# Tree visualization using the phylo tree object with trait annotations
library(ape)

# Per-tip effect sizes (unnest list-cols), keeping taxon + rank for collapsing
tip_traits <- trait_data %>% filter(isTip) %>%
	unnest(cols = c(Temperature, Moisture, pH, pC, `Ectomycorrhizal\ntrees`, LAI, sin, cos)) %>%
	distinct(label, .keep_all = TRUE) %>%
	select(label, taxon, rank_only, Temperature, pH, Ecto = `Ectomycorrhizal\ntrees`)

# Map tip labels to phylum using the workspace tax table
tax$label_clean <- janitor::make_clean_names(tax$label)
tip_traits$phylum <- tax$phylum[match(tip_traits$label, tax$label_clean)]
tip_traits$phylum <- tools::toTitleCase(as.character(tip_traits$phylum))

# Collapse to one representative tip per taxon (deterministic) — the same
# de-broadcast set used for the taxon-level Blomberg's K. Effect sizes are
# identical across a taxon's representative ASVs, so this loses no trait
# information and makes the ring legible (~92 tips instead of ~454).
tip_traits <- tip_traits %>%
	filter(!is.na(taxon)) %>%
	arrange(taxon, label) %>%
	group_by(taxon) %>% slice_head(n = 1) %>% ungroup()
tree_viz <- drop.tip(tree_for_k,
										 setdiff(tree_for_k$tip.label, tip_traits$label))
cat("Fan trees:", length(tree_viz$tip.label), "taxon-level tips (from",
		length(tree_for_k$tip.label), "ASV tips)\n")

# Phylum highlight colors — colorblind-friendly Wong palette
major_phyla <- c("Proteobacteria", "Actinobacteriota", "Acidobacteriota",
								 "Verrucomicrobiota", "Firmicutes", "Bacteroidota",
								 "Gemmatimonadota")
phylum_colors <- c(Proteobacteria = "#E69F00", Actinobacteriota = "#56B4E9",
									 Acidobacteriota = "#009E73", Verrucomicrobiota = "#D55E00",
									 Firmicutes = "#CC79A7", Bacteroidota = "#0072B2",
									 Gemmatimonadota = "#F0E442")

# Fan phylogeny with a per-tip phylum ring. The sampled GTR tree does NOT recover
# monophyletic phyla (a phylum's representatives are scattered across the tree),
# so phylum is shown per tip (an outer color ring) rather than as shaded clades,
# which would be incorrect. Inner tip dots = effect size; outer ring = phylum.
make_phylo_fan <- function(tree_obj, tip_df, trait_col, trait_label, subtitle,
										 low_col = "#762A83", high_col = "#B35806") {
	has_trait <- tip_df %>% filter(!is.na(.data[[trait_col]])) %>% pull(label)
	tree_pruned <- drop.tip(tree_obj, setdiff(tree_obj$tip.label, has_trait))
	plot_data <- tip_df %>% filter(label %in% tree_pruned$tip.label)

	# Base fan tree, with a small opening so single-tip spokes don't crowd
	p <- ggtree(tree_pruned, layout = "fan", open.angle = 8,
							size = 0.3, color = "grey50")

	# Inner ring: tip points colored by effect size (diverging, high-contrast)
	p <- p %<+% plot_data +
		geom_tippoint(aes(color = .data[[trait_col]]), size = 2.8, alpha = 0.95) +
		scale_color_gradient2(low = low_col, mid = "grey92", high = high_col,
											midpoint = 0, na.value = "grey85", name = trait_label)

	# Outer ring: phylum per tip (correct regardless of monophyly). Major phyla
	# colored; rarer phyla lumped as "Other" so the key stays readable.
	ph_levels <- c(major_phyla, "Other")
	ph_vec <- ifelse(plot_data$phylum %in% major_phyla, plot_data$phylum, "Other")
	# Drawn as tiles rather than ggtree::gheatmap(), which fails with ggplot2 4.x
	tips <- p$data[p$data$isTip %in% TRUE, ]
	x_max <- max(p$data$x, na.rm = TRUE)
	ring <- data.frame(x = x_max * 1.06, y = tips$y,
										 Phylum = factor(ph_vec[match(tips$label, plot_data$label)],
																		 levels = ph_levels))
	ph_pal <- c(phylum_colors, Other = "grey80")

	p <- p +
		geom_tile(data = ring, aes(x = x, y = y, fill = Phylum),
							width = x_max * 0.06, height = 1, inherit.aes = FALSE) +
		scale_fill_manual(values = ph_pal, name = "Phylum", na.value = "grey90",
										guide = guide_legend(order = 2)) +
		ggtitle(NULL, subtitle = subtitle) +
		theme(legend.position = "right",
					legend.title = element_text(size = 11, face = "bold"),
					legend.text = element_text(size = 10),
					legend.key.height = unit(16, "pt"),
					plot.subtitle = element_text(size = 11, color = "grey25", hjust = 0.5),
					plot.margin = margin(6, 12, 6, 12))
	p
}

# Direction note shared across the three fans
dir_note <- function(driver) paste0(
	"One tip per taxon. Color = modeled relative-abundance response to ", driver,
	"\n(brown = more abundant, purple = less abundant)")

# Temperature phylogeny fan plot
tree_temperature <- make_phylo_fan(tree_viz, tip_traits, "Temperature",
																	 "Temperature\neffect size",
																	 dir_note("higher temperature"))
ggsave(here("figures","phylogeny_temperature.png"), tree_temperature,
			 width = 12, height = 12, dpi = 300, bg = "white")
cat("Saved: figures/phylogeny_temperature.png\n")

# pH phylogeny fan plot
tree_pH <- make_phylo_fan(tree_viz, tip_traits, "pH", "pH\neffect size",
													dir_note("higher soil pH"))
ggsave(here("figures","phylogeny_pH.png"), tree_pH,
			 width = 12, height = 12, dpi = 300, bg = "white")
cat("Saved: figures/phylogeny_pH.png\n")

# Ectomycorrhizal trees phylogeny fan plot
tree_ecto <- make_phylo_fan(tree_viz, tip_traits, "Ecto",
														"EM-tree\neffect size",
														dir_note("ectomycorrhizal-tree dominance"))
ggsave(here("figures","phylogeny_ecto.png"), tree_ecto,
			 width = 12, height = 12, dpi = 300, bg = "white")
cat("Saved: figures/phylogeny_ecto.png\n")

# Print Blomberg's K results
cat("\nBlomberg's K results (phylogenetic signal in effect sizes):\n")
print(sig_for_plot %>% select(trait.name, K, P))
