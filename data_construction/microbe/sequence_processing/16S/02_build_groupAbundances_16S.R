# Build the 16S modeling abundance tables (groupAbundances_16S_2023.rds) from the
# merged phyloseq produced by 01_build_phyloseq_16S.R.
#
# For each of the six taxonomic ranks (phylum..species) this keeps the top 20
# taxa by prevalence, lumps the rest into "other" so each sample sums to 1, and
# attaches NEON sample metadata. 
#
# Run from the repo root after 01_*:
#   Rscript data_construction/microbe/sequence_processing/16S/02_build_groupAbundances_16S.R

source(here::here("source.R"))
library(phyloseq)
library(dplyr)

OUT_DIR <- getOption("mf_prep_outdir", Sys.getenv("MF_PREP_OUTDIR", here::here("data/clean")))
ps <- readRDS(file.path(OUT_DIR, "phyloseq_16S.rds"))

# Per-rank relative abundances + prevalence (samples with >=5000 reads).
out <- get_tax_level_abun(ps,
												 tax_rank_list = colnames(tax_table(ps))[1:6],  # phylum..species
												 min_seq_depth = 5000)

n.taxa <- 20
out.bac <- list()
for (tax_rank in names(out)) {
	cat(tax_rank, "\n")
	rank_abun <- out[[tax_rank]]$rel.abundances
	# Use syntactically-valid taxon names (e.g. nb1-j -> nb1.j) so they line up
	# with the cleaned names used for selection below.
	colnames(rank_abun) <- gsub("\\-|\\(|\\)| ", "\\.", colnames(rank_abun))
	# Rank taxa by prevalence; drop unassigned / "other" / rank-placeholder names.
	prev_top <- out[[tax_rank]]$prevalence[order(out[[tax_rank]]$prevalence$prevalence, decreasing = TRUE), ]
	most_abundant_taxa <- prev_top[, 1]
	most_abundant_taxa <- most_abundant_taxa[!grepl("unassigned|other|genus|family|order|^bacteria", most_abundant_taxa)][1:n.taxa]
	most_abundant_taxa <- gsub("\\-|\\(|\\)| ", "\\.", most_abundant_taxa)

	out_top10 <- rank_abun[, colnames(rank_abun) %in% most_abundant_taxa, drop = FALSE]
	out_top10$other <- 1 - rowSums(out_top10)
	# A few samples sum slightly above 1 (rounding); drop them.
	out_top10 <- out_top10[which(!rowSums(out_top10) > 1), ]

	ps.rank.filt <- prune_samples(sample_names(ps) %in% rownames(out_top10), ps)
	rank.df <- cbind(sample_data(ps.rank.filt)[, c("siteID", "plotID", "dateID", "sampleID", "dates", "plot_date")], out_top10)

	# order by date
	rank.df$dates <- as.Date(as.character(rank.df$dates), "%Y%m%d")
	rank.df <- rank.df[order(rank.df$dates), ]
	out.bac[[tax_rank]] <- rank.df
}
names(out.bac)[1:6] <- paste0(names(out.bac)[1:6], "_bac")

# Append the 2021 functional-group abundances
old_cal <- readRDS(here::here("data/clean/cal_groupAbundances_16S_2021.rds"))
old_val <- readRDS(here::here("data/clean/val_groupAbundances_16S_2021.rds"))
fg_list <- list()
for (i in 7:length(old_cal)) fg_list[[i]] <- rbind(old_cal[[i]], old_val[[i]])
fg_list <- fg_list[7:length(old_cal)]
names(fg_list) <- names(old_cal)[7:length(old_cal)]

out.bac_save <- c(out.bac, fg_list)

out_path <- file.path(OUT_DIR, "groupAbundances_16S_2023.rds")
saveRDS(out.bac_save, out_path)