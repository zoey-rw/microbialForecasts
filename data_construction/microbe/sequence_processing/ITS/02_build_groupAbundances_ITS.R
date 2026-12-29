# Build the ITS modeling abundance tables (groupAbundances_ITS_2023.rds) from the
# merged phyloseq produced by 01_build_phyloseq_ITS.R.
#
# For each of the five taxonomic ranks (phylum..genus) this keeps the top 20 taxa
# by prevalence (phylum and genus additionally require prevalence > 0.2), lumps
# the rest into "other" so each sample sums to 1, and attaches NEON sample
# metadata. 
#
# Run from the repo root after 01_*:
#   Rscript data_construction/microbe/sequence_processing/ITS/02_build_groupAbundances_ITS.R

source(here::here("source.R"))
library(phyloseq)
library(dplyr)

OUT_DIR <- getOption("mf_prep_outdir", Sys.getenv("MF_PREP_OUTDIR", here::here("data/clean")))
ps_its <- readRDS(file.path(OUT_DIR, "phyloseq_ITS.rds"))

# Per-rank relative abundances + prevalence (samples with >=3000 reads).
out <- get_tax_level_abun(ps_its,
												 tax_rank_list = colnames(tax_table(ps_its))[1:5],  # phylum..genus
												 min_seq_depth = 3000)

n.taxa <- 20
out.fun <- list()
ranks <- names(out)
ranks <- ranks[ranks != "kingdom"]
for (tax_rank in ranks) {
	cat(tax_rank, "\n")
	rank_abun <- out[[tax_rank]]$rel.abundances
	# Use syntactically-valid taxon names so they line up with the cleaned names
	# used for selection below.
	colnames(rank_abun) <- gsub("\\-|\\(|\\)| ", "\\.", colnames(rank_abun))
	prev_top <- out[[tax_rank]]$prevalence[order(out[[tax_rank]]$prevalence$prevalence, decreasing = TRUE), ]
	# Phylum/genus get an extra prevalence floor (these ranks have many rare taxa).
	if (tax_rank %in% c("phylum", "genus")) prev_top <- prev_top[prev_top$prevalence > .2, ]
	most_abundant_taxa <- prev_top[, 1]
	most_abundant_taxa <- most_abundant_taxa[!grepl("unassigned|other|genus|class|family|order|^fungi", most_abundant_taxa)][1:n.taxa]
	most_abundant_taxa <- gsub("\\-|\\(|\\)| ", "\\.", most_abundant_taxa)

	out_top10 <- rank_abun[, colnames(rank_abun) %in% most_abundant_taxa, drop = FALSE]
	out_top10$other <- 1 - rowSums(out_top10)
	out_top10 <- out_top10[which(!rowSums(out_top10) > 1), ]

	sample_dat <- parseNEONsampleIDs(rownames(out_top10)) %>%
		select(c("siteID", "plotID", "dateID", "sampleID", "dates", "plot_date"))
	rank.df <- cbind(sample_dat, out_top10)
	rank.df$dates <- as.Date(as.character(rank.df$dates), "%Y%m%d")
	rank.df <- rank.df[order(rank.df$dates), ]
	out.fun[[tax_rank]] <- rank.df
}
names(out.fun)[1:5] <- paste0(names(out.fun)[1:5], "_fun")

# Append the 2021 fungal-guild abundances
old_cal <- readRDS(here::here("data/clean/cal_groupAbundances_ITS_2021.rds"))
old_val <- readRDS(here::here("data/clean/val_groupAbundances_ITS_2021.rds"))
fg_list <- list()
for (i in 6:length(old_cal)) fg_list[[i]] <- rbind(old_cal[[i]], old_val[[i]])
fg_list <- fg_list[6:length(old_cal)]
names(fg_list) <- names(old_cal)[6:length(old_cal)]

out.fun_save <- c(out.fun, fg_list)

out_path <- file.path(OUT_DIR, "groupAbundances_ITS_2023.rds")
saveRDS(out.fun_save, out_path)
cat("Saved:", out_path, "(", length(out.fun_save), "tables )\n")
