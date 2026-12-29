# Bacterial functional-group assignment helpers.
#
# Source: https://github.com/zoey-rw/soil_bacteria_functional_groups
# (createTaxFunction.r, addBacterialFunction.r). Reference-data paths default to
# the repo-local copies in data/reference_data/.
#
# createTaxFunction() builds a taxon -> functional-group lookup table from four
# reference datasets (a literature-review CSV, the Albright N-cycle pathway
# table, the Berlemont cellulolytic table, and the Naylor substrate-module RDS).
# addBacterialFunction() uses that lookup to append a column per functional
# group to a bacterial taxonomy table, with each cell holding the group name or
# "other".

createTaxFunction <- function(ref.path = here::here("data/reference_data/bacteria_func_groups.csv"),
															N.path = here::here("data/reference_data/Npathways_Albright2018.csv"),
															C.path = here::here("data/reference_data/cellulolytic_Berlemont.csv"),
															Naylor.path = here::here("data/reference_data/functional_module_df.rds"),
															out.path = here::here("data/tax_function_ref.csv")) {
	require(data.table)
	require(tidyr)
	require(stringr)

	# Read in literature-review classifications
	fg <- read.csv(ref.path, stringsAsFactors = F)
	# Read in Albright et al. N-cycle pathway presence/absence
	N_cyclers_raw <- read.csv(N.path, stringsAsFactors = F)
	# Read in Berlemont and Martiny cellulolytic pathway presence/absence
	cellulolytic_raw <- read.csv(C.path, stringsAsFactors = F)

	#### 1. Format N-cycle dataset from Albright 2008 ####
	# Remove all columns except for taxonomy, environment, and pathways
	colnames(N_cyclers_raw)[[1]] <- "Samplename"
	N_cyclers <- N_cyclers_raw[, !colnames(N_cyclers_raw) %in%
														 	c("Samplename", "Genome", "StudyName", "Ecosystem",
														 		"Ecosystem.Category", "Ecosystem.Subtype", "Ecosystem.Type",
														 		"Environment", "Genome_size_assembled", "Gene_Count_assembled")]
	# Rename some pathways
	setnames(N_cyclers,
					 c("Nitrogen.Fixation", "Assimilatory.Nitrite.to.ammonia",
					 	"Dissimilatory.Nitrite.to.Ammonia", "Assimilatory.Nitrate.to.Nitrite",
					 	"Dissimilatory.Nitrate.to.Nitrite"),
					 c("N_fixation", "Assim_nitrite_reduction", "Dissim_nitrite_reduction",
					 	"Assim_nitrate_reduction", "Dissim_nitrate_reduction"))

	# Treat "incomplete" pathways as if they are absent
	N_cyclers[N_cyclers == "complete"] <- 1
	N_cyclers[N_cyclers == "incomplete" | N_cyclers == "None"] <- 0

	# Group partial nitrification with nitrification, partial denitrification with denitrification.
	N_cyclers[N_cyclers$Partial_Nitrification == 1, ]$Nitrification <- 1
	N_cyclers[N_cyclers$Partial_NO == 1 | N_cyclers$Partial_N2O == 1 |
							N_cyclers$Partial_N2 == 1, ]$Denitrification <- 1

	# Now we can remove the "partial" columns.
	N_cyclers[, c("Partial_Nitrification", "Partial_NO", "Partial_N2O", "Partial_N2")] <- NULL

	# Keep only genus-level
	N_cyclers$Taxonomic.level <- "Genus"
	N_cyclers$Taxon <- N_cyclers$Genus
	N_cyclers <- N_cyclers[, !colnames(N_cyclers) %in% c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")]

	#### 2. Format dataset of cellulolytic taxa from Berlemont et al. ####
	# Subset to genes primarily associated with exo- and endo-cellulases (Table 1 from Berlemont).
	# On the SCC the "Strain" column reads in as "X...Strain".
	cellulolytic <- cellulolytic_raw[, colnames(cellulolytic_raw) %in%
																	 	c("Strain", "X...Strain", "GH5", "GH6", "GH8", "GH9", "GH12", "GH44", "GH45", "GH48")]
	colnames(cellulolytic)[[1]] <- "Strain"
	# Create genus column
	cellulolytic$genus <- stringr::word(cellulolytic$Strain, 1)
	cellulolytic[cellulolytic$genus == "Candidatus", ]$genus <- # if first word is 'Candidatus,' grab two words
		stringr::word(cellulolytic$Strain[cellulolytic$genus == "Candidatus"], 1, 2)

	# assign taxa to cellulolytic group
	cellulolytic$Cellulolytic <- 0
	cellulolytic[apply(cellulolytic, 1, function(x) any(x == 1)), ]$Cellulolytic <- 1 # any pathway present -> cellulolytic
	cellulolytic$Taxonomic.level <- "Genus"
	cellulolytic$Taxon <- cellulolytic$genus
	cellulolytic <- cellulolytic[, c("Taxonomic.level", "Taxon", "Cellulolytic")]
	cellulolytic <- cellulolytic[cellulolytic$Cellulolytic == 1, ] # drop non-cellulolytic taxa

	#### 3. Format groups from literature review ####
	fg_lit <- fg[, !colnames(fg) %in% c("Classification.system", "Source", "Notes")]
	# Specify which groups to check the spreadsheet for
	groups <- c("Nitrification", "Denitrification", "N_fixation", "Assim_nitrite_reduction",
							"Dissim_nitrite_reduction", "Assim_nitrate_reduction", "Dissim_nitrate_reduction",
							"Cellulolytic", "Chitinolytic", "Lignolytic", "Methanotroph", "Copiotroph", "Oligotroph")
	# Loop through spreadsheet to check for each group
	for (g in 1:length(groups)) {
		group <- groups[[g]]
		fg_lit <- fg_lit %>%
			dplyr::mutate(!!group := dplyr::case_when(Classification == !!group ~ 1,
																								Classification != !!group ~ 0))
	}
	fg_lit$Classification <- NULL

	#### 4. Naylor ####
	naylor_orig <- readRDS(Naylor.path)
	naylor <- naylor_orig %>% pivot_longer(cols = c(Class, Genus),
																				 names_to = "Taxonomic.level", values_to = "Taxon") %>%
		mutate(ModuleName = gsub("-", "_", ModuleName))

	# Rename the modules to include their categories, combine the "stress" modules
	# from different substrates, and remove the soil controls.
	naylor <- naylor %>% mutate(
		Module = case_when(grepl("pH6", naylor$ModuleName) ~ "acidic_stress",
											 grepl("pH8", naylor$ModuleName) ~ "alkaline_stress",
											 grepl("light", naylor$ModuleName) ~ "light_stress",
											 grepl("PEG", naylor$ModuleName) ~ "osmotic_stress",
											 grepl("10%C", naylor$ModuleName) ~ "lowcarbon_stress",
											 grepl("late", naylor$ModuleName) ~ "late_stress",
											 grepl("pH6", naylor$ModuleName) ~ "acidic_stress",
											 grepl("salt", naylor$ModuleName) ~ "salt_stress",
											 grepl("heat", naylor$ModuleName) ~ "heat_stress",
											 grepl("2,4_D", naylor$ModuleName) ~ "herbicide_stress",
											 Category == "Polysaccharides" ~ paste0(ModuleName, "_complex"),
											 Category == "Simple Substrates" ~ paste0(ModuleName, "_simple"),
											 Category == "Antibiotics" ~ paste0(ModuleName, "_antibiotic"),
											 Category == "Anaerobic" ~ paste0(ModuleName, "_anaerobic"))) %>%
		filter(Category != "Soil") %>% unique()

	naylor_groups <- unique(naylor$Module)
	for (g in 1:length(naylor_groups)) {
		group <- naylor_groups[[g]]
		naylor <- naylor %>%
			dplyr::mutate(!!group := dplyr::case_when(Module == !!group ~ 1,
																								Module != !!group ~ 0))
	}
	naylor[, c('Category', 'ModuleName', 'Module')] <- NULL

	#### 5. Combine ####
	fg_out <- plyr::rbind.fill(cellulolytic, N_cyclers, fg_lit, naylor)
	fg_out[is.na(fg_out)] <- 0
	fg_out <- fg_out[!duplicated(fg_out), ]
	fg_out[, 1:2] <- apply(fg_out[, 1:2], 2, tolower)
	colnames(fg_out) <- tolower(colnames(fg_out))
	return(fg_out)
}

addBacterialFunction <- function(tax, tax_fun_ref = NULL) {
	if (is.null(tax_fun_ref)) {
		cat("tax_fun_ref argument is empty. Use 'createTaxFunction()' to create the required dataset.")
		return()
	}
	# save rownames for later
	tax <- as(tax, "matrix")
	rowname <- rownames(tax)
	colnames(tax) <- tolower(colnames(tax))
	tax <- as.data.frame(tax)
	tax <- data.frame(lapply(tax, function(x) tolower(x)), stringsAsFactors = FALSE)

	# Classifications from literature search (multiple taxon levels)
	pathway_names <- colnames(tax_fun_ref)[3:ncol(tax_fun_ref)]
	tax[, pathway_names] <- "other"

	# taxon assignments
	for (i in 1:length(pathway_names)) {
		pathway <- pathway_names[i]
		levels <- c("phylum", "class", "order", "family", "genus")
		for (j in 1:length(levels)) {
			taxon_level <- levels[j]
			taxa_with_pathway <- tax_fun_ref %>% # subset of taxa in group at the correct level
				dplyr::filter(tax_fun_ref[, !!pathway] == 1) %>%
				dplyr::filter(taxonomic.level == taxon_level)
			if (nrow(taxa_with_pathway) == 0) next()
			taxa_with_pathway <- taxa_with_pathway$taxon
			tax <- tax %>% # assign pathway present for those taxa, leave already-classified taxa alone
				dplyr::mutate(!!pathway := dplyr::case_when(tax[, !!taxon_level] %in% taxa_with_pathway ~ !!pathway,
																										tax[, !!pathway] == !!pathway ~ !!pathway,
																										TRUE ~ "other"))
		}
	}
	rownames(tax) <- rowname
	return(as.matrix(tax))
}
