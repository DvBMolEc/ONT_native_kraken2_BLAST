# Title: Obtaining species information from Naturalis' species list
# Author: Daniël van Berkel
# Date: 2025-08-19
# R version: 4.5.1

# Download specieslist from https://www.nederlandsesoorten.nl/linnaeus_ng/app/views/search/nsr_search_extended.php?epi=1
# Select either salt + brackisth water for a Marine habitat, or salt + brackisch + fresh water for all Aquatic species.
# Import csv
MarineSpecies <- read.delim("Marine_species.csv", sep = "\t", header = F)
AquaticSpecies <- read.delim("Aquatic_species.csv", sep = "\t", header = F)

# Tidy dataset
library("dplyr")
MarineSpecies <- as.data.frame(MarineSpecies[3:nrow(MarineSpecies), 1])
AquaticSpecies <- as.data.frame(AquaticSpecies[3:nrow(AquaticSpecies), 1])
colnames(MarineSpecies) <- "specieslist"
colnames(AquaticSpecies) <- "specieslist"
# Extract species names
library("stringr")
MarineSpecies$specieslist <- str_extract(MarineSpecies$specieslist, "[A-z]+ [A-z]+")
AquaticSpecies$specieslist <- str_extract(AquaticSpecies$specieslist, "[A-z]+ [A-z]+")
# Discard duplicates
MarineSpecies <- MarineSpecies %>% distinct(specieslist)
AquaticSpecies <- AquaticSpecies %>% distinct(specieslist)
# Obtain taxonomy, use an ENTREZ key to get higher rates
options(ENTREZ_KEY = "XXX")
library("taxize")
# Not 100% overlap between species, so need to find taxonomy for both datasets
AquaticSpeciesTaxonomyNCBI <- classification(AquaticSpecies$specieslist, db = "ncbi")
# • Total: 4891 
# • Found: 3716 
# • Not Found: 0

MarineSpeciesTaxonomyNCBI <- classification(MarineSpecies$specieslist, db = "ncbi")
# • Total: 2251 
# • Found: 1945 
# • Not Found: 0

#Tidy data
AquaticSpeciesTaxonomy <- do.call(rbind.data.frame, AquaticSpeciesTaxonomyNCBI)
# Make data more manageble; filter some of the ranks
AquaticSpeciesTaxonomy <- AquaticSpeciesTaxonomy %>% filter(rank %in% c("domain", "kingdom", "phylum", "class", "order", "family", "genus", "species"))
AquaticSpeciesTaxonomy$speciesname <- str_extract(rownames(AquaticSpeciesTaxonomy), "[A-z]+ [A-z]+")
rownames(AquaticSpeciesTaxonomy) <- c(1:nrow(AquaticSpeciesTaxonomy))
AquaticSpeciesTaxonomy <- AquaticSpeciesTaxonomy %>% pivot_wider(names_from = rank, values_from = name, id_cols = speciesname)

#Tidy data
MarineSpeciesTaxonomy <- do.call(rbind.data.frame, MarineSpeciesTaxonomyNCBI)
# Make data more manageble; filter some of the ranks
MarineSpeciesTaxonomy <- MarineSpeciesTaxonomy %>% filter(rank %in% c("domain", "kingdom", "phylum", "class", "order", "family", "genus", "species"))
MarineSpeciesTaxonomy$speciesname <- str_extract(rownames(MarineSpeciesTaxonomy), "[A-z]+ [A-z]+")
rownames(MarineSpeciesTaxonomy) <- c(1:nrow(MarineSpeciesTaxonomy))
MarineSpeciesTaxonomy <- MarineSpeciesTaxonomy %>% pivot_wider(names_from = rank, values_from = name, id_cols = speciesname)

# Filter steps to find animals, fish, etc.
AquaticFish <- AquaticSpeciesTaxonomy %>% filter(class %in% c("Actinopteri", "Chondrichthyes"))
MarineFish <- MarineSpeciesTaxonomy %>% filter(class %in% c("Actinopteri", "Chondrichthyes"))
Fish <- rbind(AquaticFish, MarineFish)
Fish <- Fish[!duplicated(Fish), ]

# Export species names including and exluding taxonomy
write.csv(AquaticSpeciesTaxonomy, "Naturalis_Aquatic_Species_Taxonomy.txt", quote = F, row.names = F)
write.csv(MarineSpeciesTaxonomy, "Naturalis_Marine_Species_Taxonomy.txt", quote = F, row.names = F)

write.csv(AquaticSpeciesTaxonomy[,1], "Naturalis_Aquatic_Speciesnames.txt", quote = F, row.names = F, col.names = F)
write.csv(MarineSpeciesTaxonomy[,1], "Naturalis_Marine_Speciesnames.txt", quote = F, row.names = F, col.names = F)

write.csv(Fish[,1], "Naturalis_Fish_Speciesnames.txt", quote = F, row.names = F, col.names = F)
