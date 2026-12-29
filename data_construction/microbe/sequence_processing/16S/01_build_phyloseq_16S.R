# Build the merged 16S modeling phyloseq from the per-era ASV tables + taxonomy.
#
# The "legacy" (pre-2015 primers) and "recent (post-2015 primers) were
# sequenced and taxonomically assigned separately, so each has its own ASV
# count table and its own taxonomy table.
#
# Run from the repo root:  Rscript data_construction/microbe/sequence_processing/16S/01_build_phyloseq_16S.R

source(here::here("source.R"))
library(phyloseq)
source(here::here("data_construction/microbe/R/bacterial_functional_groups.R"))  # createTaxFunction, addBacterialFunction

# ---- input/output paths --------------------------------------------------
PREP <- getOption("mf_prep_inputs",
									Sys.getenv("MF_PREP_INPUTS", "~/Documents/microbial_prep_inputs"))
OUT_DIR <- getOption("mf_prep_outdir", Sys.getenv("MF_PREP_OUTDIR", here::here("data/clean")))

in_recent_otu <- file.path(PREP, "harddrive/MCC_otu_16S.rds")
in_legacy_otu <- file.path(PREP, "harddrive/MCC_otu_16S_legacy.rds")
in_recent_tax <- file.path(PREP, "taxonomy_csv/16S_recent_final_tax_table.csv")
in_legacy_tax <- file.path(PREP, "taxonomy_csv/16S_legacy_final_tax_table.csv")
stopifnot(file.exists(in_recent_otu), file.exists(in_legacy_otu),
					file.exists(in_recent_tax), file.exists(in_legacy_tax))

# ----  build a per-era phyloseq from an ASV table + taxonomy CSV ----
# The taxonomy CSV is tab-separated with no header: V1 = ASV sequence,
# V2 = QIIME-style taxonomy string (k__..;p__..;...). parse_taxonomy_qiime turns
# each string into ranks; we name the first five Kingdom..Family (Genus/Species
# follow). Samples are described by parseNEONsampleIDs().
build_era_ps <- function(otu_path, tax_path) {
	seqtab <- readRDS(otu_path)
	taxa <- read.csv(tax_path, header = FALSE, sep = "\t")
	new_tax <- do.call(rbind, lapply(taxa$V2, parse_taxonomy_qiime))
	rownames(new_tax) <- taxa$V1
	colnames(new_tax)[1:5] <- c("Kingdom", "Phylum", "Class", "Order", "Family")
	sample_dat <- parseNEONsampleIDs(rownames(seqtab))
	phyloseq(otu_table(seqtab, taxa_are_rows = FALSE),
					 tax_table(new_tax), sample_data(sample_dat))
}

cat("Building recent-era phyloseq...\n")
ps_recent <- build_era_ps(in_recent_otu, in_recent_tax)
cat("Building legacy-era phyloseq...\n")
ps_legacy <- build_era_ps(in_legacy_otu, in_legacy_tax)

# Combine eras. ASVs are kept distinct between eras (different primers), so the
# merged taxon count is the sum of the two eras' ASVs. merge_phyloseq collapses
# the handful of samples sequenced under both names (exact-name overlaps).
ps <- merge_phyloseq(ps_recent, ps_legacy)

# ---- assign bacterial functional groups ----------------------------------
# Build the taxon->function lookup from the reference data, then tag each
# ASV with each functional group (value = group name, or "other"). Kingdom is
# excluded so the final tax_table is phylum..species + functional-group columns.
tax_ref <- createTaxFunction(
	ref.path = here::here("data/reference_data/bacteria_func_groups.csv"),
	N.path = here::here("data/reference_data/Npathways_Albright2018.csv"),
	C.path = here::here("data/reference_data/cellulolytic_Berlemont.csv"),
	Naylor.path = here::here("data/reference_data/functional_module_df.rds"))
tax_df <- as.data.frame(as(tax_table(ps), "matrix"))
new_tax <- addBacterialFunction(tax = tax_df[, !colnames(tax_df) %in% "Kingdom"], tax_fun_ref = tax_ref)
tax_table(ps) <- new_tax

# ---- store sequences, rename taxa, save ----------------------------------
# Move the ASV DNA sequences into the refseq slot and give taxa short names
# (ASV1..N) so downstream tables are readable.
dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))

out_path <- file.path(OUT_DIR, "phyloseq_16S.rds")
saveRDS(ps, out_path)