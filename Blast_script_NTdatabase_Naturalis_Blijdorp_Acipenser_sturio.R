# Title: Combining BLAST output of Naturalis fish species, specific Blijdorp species and Acipenser sturio
# Author: Daniël van Berkel
# R version: 4.3.3
# Date: 08-09-2025

# Load libraries
library(taxonomizr)
library(dplyr)
library(worrms)
library(stringr)
library(data.table)
library(tidyr)
library(reshape2)

# Load the final output file from BLAST from all three separate BLASTs.
datasetNaturalis  <- read.csv("Naturalis_Fish_BLAST_nt_euk.txt", header=FALSE, sep="\t", quote = "")
datasetBlijdorp <- read.csv("Blijdorp_BLAST_nt_euk.txt", header=FALSE, sep="\t", quote = "")
datasetA.sturio <- read.csv("Blast_results_K2_Acipenser_sturio.txt", header=FALSE, sep="\t", quote = "")

# Merge Naturalis & Blijdorp datasets
dataset <- rbind(datasetNaturalis, datasetBlijdorp)
# Get the taxonomy of the accession numbers from the accessionTaxa.sql
  # NEED TO CLARIFY ORIGIN OF accessionTaxa.sql file
dataset$accessionNumber <- sapply(strsplit(as.character(dataset[,16]),'\\|'),'[',4)
dataset$TaxID <- accessionToTaxa(dataset$accessionNumber, "/media/reindert/Data_SSD_2/Blast_DB_euk_20250822/accessionTaxa.sql" , version = c("version", "base"))
dataset$Taxonomy <-getTaxonomy(dataset$TaxID , "/media/reindert/Data_SSD_2/Blast_DB_euk_20250822/accessionTaxa.sql")
#Unnest Taxonomy column
dataset$superkingom <- dataset$Taxonomy[,"domain"]
dataset$phylum <- dataset$Taxonomy[,"phylum"]
dataset$class <- dataset$Taxonomy[,"class"]
dataset$order <- dataset$Taxonomy[,"order"]
dataset$family <- dataset$Taxonomy[,"family"]
dataset$genus <- dataset$Taxonomy[,"genus"]
dataset$species <- dataset$Taxonomy[,"species"]
dataset <- dataset %>% select(-Taxonomy)

# Add TaxID to Acipenser sturio dataset
datasetA.sturio$AccessionNumber <- "NA"
datasetA.sturio$TaxID <- "61674"
# Also add Taxonomy to Acipenser sturio dataset
datasetA.sturio$superkingdom <- "Eukaryota"
datasetA.sturio$phylum <- "Chordata"
datasetA.sturio$class <- "Chondrostei"
datasetA.sturio$order <- "Acipenseriformes"
datasetA.sturio$family <- "Acipenseridae"
datasetA.sturio$genus <- "Acipenser"
datasetA.sturio$species <- "Acipenser sturio"

#Set column headers
colnames(dataset) <- c("Read_ID", "PercIdent", "Alignmentlength", "Mismatch", "Gapopen", "QueryStart", "QueryEnd", "SubjectStart", "SubjectEnd", "Evalue", "Bitscore", "Querylength", "Subjectlength", "SubjectSeqID", "Description", "SubjectSeqID2", "AccessionNumber", "TaxID", "superkingdom", "phylum", "class", "order", "family", "genus", "species") 
colnames(datasetA.sturio) <- c("Read_ID", "PercIdent", "Alignmentlength", "Mismatch", "Gapopen", "QueryStart", "QueryEnd", "SubjectStart", "SubjectEnd", "Evalue", "Bitscore", "Querylength", "Subjectlength", "SubjectSeqID", "Description", "SubjectSeqID2", "AccessionNumber", "TaxID", "superkingdom", "phylum", "class", "order", "family", "genus", "species") 

# Merge Biesbosch, Blijdorp and A. sturio dataset
dataset <- base::rbind(dataset, datasetA.sturio)

# Sort data based on Evalue
dataset <- dataset[order(dataset$Evalue),] 
# keep the top 5 hits per sequence
dataset <- dataset %>% 
  arrange(Evalue) %>% 
  group_by(Read_ID) %>% slice(1:5) %>% ungroup()

#sort by SequenceID
dataset <- dataset[order(dataset$Read_ID),]

################################################################################################################################################################################################
# First remove the duplicates so only hits that are truely different are kept
dataset <- dataset %>% 
  distinct(Read_ID, Evalue, PercIdent, Alignmentlength, species, .keep_all=TRUE)

# Then based on all selected columns rename species that occur more then once for "unclassified" and put the original species name in a new column
# When only one species was present, then it shows "no problem" in the warning column

dataset <- dataset %>% 
group_by(Read_ID, Evalue, PercIdent, Alignmentlength) %>%
  mutate(warning = paste( species, collapse = " + ")) %>%
  mutate(phylum = ifelse(n_distinct(phylum) > 1, "unclassified", phylum)) %>%
  mutate(class = ifelse(n_distinct(class) > 1, "unclassified", class)) %>%
  mutate(order = ifelse(n_distinct(order) > 1, "unclassified", order)) %>%
  mutate(family = ifelse(n_distinct(family) > 1, "unclassified", family)) %>%
  mutate(genus = ifelse(n_distinct(genus) > 1, "unclassified", genus)) %>%
  mutate(species = ifelse(n_distinct(species) > 1, "unclassified", species)) %>%
  mutate(warning = ifelse(grepl("\\+", warning), warning, "No problem")) %>%
  ungroup()

# warning, but this just puts the whole "origninal_values list" so not perfect but ok
if (any(!is.na(dataset$warning))) {
  warning(paste("some taxa where not identified to species level, check column 'warning' in the R object "))
}

# Keep the highest scoring hit
dataset <- dataset %>%
  arrange(Evalue) %>% 
  group_by(Read_ID) %>% slice(1) %>% ungroup()

## Add consensus sequences to the dataset
Sequences <- read.delim("Combined_barcodes_DCS_omit.fasta", header = F, sep= ">")
#Change column names to something more appropriate
colnames(Sequences) <- c("Sequence", "Read_ID")
#Tidy up data (Shift SeqID and remove empty lines)
Sequences <- Sequences %>% mutate(Read_ID = lag(Read_ID))
Sequences <- Sequences[!apply(is.na(Sequences) | Sequences == "", 1, all),]
length(unique(Sequences$Read_ID))

#Merge two datasets (dataset and Sequences)
Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio <- merge(dataset, Sequences, by="Read_ID")
Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio.strict <- Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio %>% filter(PercIdent > 98.99) %>% filter(Querylength > 149) %>% filter(Alignmentlength/Querylength > 0.8)

################################################################################################################################################################################################
#Save and extract the final dataset
################################################################################################################################################################################################

save(Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio, file="Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio.RData")
save(Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio.strict, file="Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio.strict.RData")
