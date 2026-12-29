# Validate that the rebuilt microbial-prep outputs reproduce the committed ones.
#
# Compares the phyloseq + groupAbundances objects written by the 01_/02_ build
# scripts (into a scratch dir) against the committed data/clean/ files, and
# reports PASS/FAIL for every component. The rebuild is accepted only on an
# all-PASS result.
#
# Usage (after running the 01_/02_ scripts with MF_PREP_OUTDIR=<dir>):
#   MF_REBUILD_DIR=<dir> Rscript data_construction/microbe/sequence_processing/validate_reproduction.R
# Defaults to /tmp/rebuild.

source(here::here("source.R"))
suppressMessages(library(phyloseq))

REBUILD <- Sys.getenv("MF_REBUILD_DIR", "/tmp/rebuild")
COMMITTED <- here::here("data/clean")
fails <- 0
ok <- function(label, pass) {
	cat(sprintf("  [%s] %s\n", ifelse(pass, "PASS", "FAIL"), label))
	if (!pass) fails <<- fails + 1
}

# ---- phyloseq comparison (memory-aware: align then chunk the otu table) ----
compare_phyloseq <- function(amp) {
	cat("phyloseq_", amp, ":\n", sep = "")
	ex <- readRDS(file.path(COMMITTED, paste0("phyloseq_", amp, ".rds")))
	rb <- readRDS(file.path(REBUILD, paste0("phyloseq_", amp, ".rds")))
	ok("ntaxa", ntaxa(ex) == ntaxa(rb))
	ok("nsamples", nsamples(ex) == nsamples(rb))
	ok("sample_names setequal", setequal(sample_names(ex), sample_names(rb)))
	ok("taxa_names setequal", setequal(taxa_names(ex), taxa_names(rb)))
	if (!setequal(sample_names(ex), sample_names(rb)) || !setequal(taxa_names(ex), taxa_names(rb))) return()

	o_ex <- as(otu_table(ex), "matrix")                                   # samples x taxa
	o_rb <- as(otu_table(rb), "matrix")[sample_names(ex), taxa_names(ex)] # align
	otu_ident <- TRUE
	for (i in seq(1, ncol(o_ex), by = 4000)) {
		j <- min(i + 3999, ncol(o_ex))
		if (!identical(o_ex[, i:j], o_rb[, i:j])) { otu_ident <- FALSE; break }
	}
	ok("otu_table identical", otu_ident)
	rm(o_ex, o_rb); gc()

	t_ex <- as(tax_table(ex), "matrix")
	t_rb <- as(tax_table(rb), "matrix")
	ok("tax_table columns identical", identical(colnames(t_ex), colnames(t_rb)))
	ok("tax_table identical", identical(t_ex[taxa_names(ex), ], t_rb[taxa_names(ex), colnames(t_ex)]))

	sd_ex <- data.frame(sample_data(ex))[sample_names(ex), ]
	sd_rb <- data.frame(sample_data(rb))[sample_names(ex), ]
	ok("sample_data identical", identical(sd_ex, sd_rb))
}

# ---- groupAbundances comparison (per-list-element) ----
# Relative-abundance values are derived by division, so they reproduce only to
# floating-point precision (~1e-16), not bit-for-bit. Structure (names, dims,
# metadata columns, row order) must match exactly; numeric columns are compared
# with all.equal's tolerance.
compare_abun <- function(amp, year = "2023") {
	cat("groupAbundances_", amp, "_", year, ":\n", sep = "")
	ex <- readRDS(file.path(COMMITTED, paste0("groupAbundances_", amp, "_", year, ".rds")))
	rb <- readRDS(file.path(REBUILD, paste0("groupAbundances_", amp, "_", year, ".rds")))
	ok("element names identical", identical(names(ex), names(rb)))
	for (nm in intersect(names(ex), names(rb))) {
		a <- ex[[nm]]; b <- rb[[nm]]
		same <- identical(a, b) ||
			(identical(dim(a), dim(b)) && identical(colnames(a), colnames(b)) &&
			 	identical(rownames(a), rownames(b)) && isTRUE(all.equal(a, b)))
		ok(paste0("element ", nm, " matches"), same)
	}
}

for (amp in c("16S", "ITS")) {
	if (file.exists(file.path(REBUILD, paste0("phyloseq_", amp, ".rds")))) compare_phyloseq(amp)
	if (file.exists(file.path(REBUILD, paste0("groupAbundances_", amp, "_2023.rds")))) compare_abun(amp)
}

cat("\n", if (fails == 0) "ALL CHECKS PASSED" else paste(fails, "CHECK(S) FAILED"), "\n", sep = "")
quit(status = ifelse(fails == 0, 0, 1))
