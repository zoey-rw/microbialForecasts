# Build the merged ITS modeling phyloseq from the ASV tables.
#
# The recent (post-2015 primers) and legacy (pre-2015 primers) fungal
# data were sequenced and assigned separately. 
#
# Run from the repo root:
#   Rscript data_construction/microbe/sequence_processing/ITS/01_build_phyloseq_ITS.R

source(here::here("source.R"))
library(phyloseq)

PREP <- getOption("mf_prep_inputs",
									Sys.getenv("MF_PREP_INPUTS", "~/Documents/microbial_prep_inputs"))
OUT_DIR <- getOption("mf_prep_outdir", Sys.getenv("MF_PREP_OUTDIR", here::here("data/clean")))

in_recent_otu <- file.path(PREP, "microbiome_ITS/NEON_ITS_ASV_subset.rds")          # recent
in_legacy_otu <- file.path(PREP, "microbiome_ITS/NEON_ITS_ASV_collapsed_legacy.rds") # legacy

tax_source <- here::here("data/clean/phyloseq_ITS.rds")
stopifnot(file.exists(in_recent_otu), file.exists(in_legacy_otu), file.exists(tax_source))

# Merge the two eras' ASV count tables.
otu_recent <- otu_table(readRDS(in_recent_otu), taxa_are_rows = FALSE)
otu_legacy <- otu_table(readRDS(in_legacy_otu), taxa_are_rows = FALSE)
ps_otu <- merge_phyloseq(phyloseq(otu_recent), phyloseq(otu_legacy))
cat("Merged ASV counts:", ntaxa(ps_otu), "ASVs x", nsamples(ps_otu), "samples\n")

# NEON sample metadata
sample_dat <- parseNEONsampleIDs(sample_names(ps_otu))
rownames(sample_dat) <- sample_names(ps_otu)

# Carry the assigned taxonomy + guild columns forward, aligned by ASV sequence.
tax_src <- tax_table(readRDS(tax_source))
stopifnot(all(taxa_names(ps_otu) %in% rownames(tax_src)))
tax_aligned <- tax_src[taxa_names(ps_otu), ]

ps_its <- phyloseq(otu_table(ps_otu), tax_table(tax_aligned), sample_data(sample_dat))

out_path <- file.path(OUT_DIR, "phyloseq_ITS.rds")
saveRDS(ps_its, out_path)
cat("Saved:", out_path, "(", ntaxa(ps_its), "ASVs x", nsamples(ps_its), "samples )\n")
