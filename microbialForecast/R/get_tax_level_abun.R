# Summarize a phyloseq object into per-rank relative abundance tables.
#
# For each requested taxonomic rank, this collapses ESVs to that rank, casts to
# a sample-by-taxon table of read counts, adds an "other" column for the reads
# not captured at that rank, and converts to relative abundances. It also
# returns a prevalence (fraction of samples present) table per taxon. This is
# the builder behind the modeling groupAbundances tables.
#
# Source: https://github.com/zoey-rw/soil_bacteria_functional_groups (binTaxGroups.r)
#
# ps            a phyloseq object (raw read counts)
# tax_rank_list taxonomic ranks (column names of tax_table) to summarize
# min_seq_depth drop samples with fewer than this many total reads
#
# Returns a list keyed by rank; each element has $abundances, $rel.abundances,
# $seq.total, and $prevalence.
get_tax_level_abun <- function(ps,
                               tax_rank_list = c("phylum", "class", "order", "family", "genus"),
                               min_seq_depth = 1000) {
	require("phyloseq")
	require("speedyseq")
	require("dplyr")
	require("data.table")

	if (taxa_are_rows(ps)) { otu_table(ps) <- t(otu_table(ps)) }
	# Keep only samples above the read-depth floor, and one row per sampleID.
	ps_orig <- prune_samples(rowSums(otu_table(ps)) > min_seq_depth, ps)
	ps_orig <- prune_samples(!duplicated(sample_data(ps_orig)$sampleID), ps_orig)
	# Only sampleID (and dnaSampleID, if present) are used below; dropping the
	# other sample_data columns keeps psmelt narrow (large memory saving) without
	# changing the result.
	keep_sd <- intersect(c("sampleID", "dnaSampleID"), colnames(sample_data(ps_orig)))
	sample_data(ps_orig) <- sample_data(ps_orig)[, keep_sd, drop = FALSE]
	out.list <- list()

	for (r in 1:length(tax_rank_list)) {
		ps <- ps_orig
		tax_rank <- tax_rank_list[[r]]
		cat(paste("\nEvaluating at rank:", tax_rank))
		seq_total <- rowSums(otu_table(ps))

		# Reduce to just the working rank column before glomming: the glom, dcast,
		# and prevalence table all use only this column, so the result is identical
		# while psmelt avoids carrying the full ~66-column tax_table (large memory
		# saving on the dense 16S table).
		tax_table(ps) <- tax_table(ps)[, tax_rank]

		glom <- speedyseq::tax_glom(ps, taxrank = tax_rank)
		glom_melt <- speedyseq::psmelt(glom)

		if ("dnaSampleID" %in% colnames(glom_melt)) {
			form <- as.formula(paste0("dnaSampleID ~ ", tax_rank))
			glom_wide <- reshape2::dcast(glom_melt, form, value.var = "Abundance", fun.aggregate = sum)
			out_abun <- transform(glom_wide, row.names = dnaSampleID, dnaSampleID = NULL)
			out_abun <- out_abun[sample_data(ps)$dnaSampleID, ]
		} else {
			form <- as.formula(paste0("sampleID ~ ", tax_rank))
			glom_wide <- reshape2::dcast(glom_melt, form, value.var = "Abundance", fun.aggregate = sum)
			out_abun <- transform(glom_wide, row.names = sampleID, sampleID = NULL)
			out_abun <- out_abun[sample_data(ps)$sampleID, ]
		}
		# Reads not captured by the kept taxa at this rank become "other".
		out_abun$other <- NULL
		out_abun$other <- seq_total - rowSums(out_abun)

		# Convert counts to relative abundances (each row sums to 1).
		out_rel <- out_abun / rowSums(out_abun)

		# Prevalence: fraction of samples in which each taxon is present.
		prevdf <- apply(X = otu_table(glom), 2, function(x) { sum(x > 0) })
		N.SVs <- data.frame(table(tax_table(ps)[, tax_rank], exclude = NULL))
		colnames(N.SVs)[2] <- "N.SVs"
		prevdf <- data.frame(prevalence = prevdf / nsamples(glom),
												 totalAbundance = taxa_sums(glom),
												 tax_table(glom)[, tax_rank])
		prevdf <- merge(prevdf, N.SVs, by.x = colnames(prevdf)[3], by.y = "Var1", all.x = T)

		out <- list(out_abun, out_rel, seq_total, prevdf)
		names(out) <- c("abundances", "rel.abundances", "seq.total", "prevalence")
		out.list[[r]] <- out
	}
	names(out.list) <- tax_rank_list
	return(out.list)
}
