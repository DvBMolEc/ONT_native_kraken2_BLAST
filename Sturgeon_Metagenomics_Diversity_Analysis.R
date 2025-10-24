# title: "Visualisation BLASTed Metagenomics ONT data Acipenser sturio"
# author: "Daniël van Berkel"
# date: 09-09-2025
# Rversion: 4.5.1

##### Libraries #####
library("dplyr")
library("ggplot2")
library("reshape2")
library("stringr")
library("BSDA")

# ##### Input parameters #####
#load RObject from merging NCBI nt_euk BLAST and local A. sturio BLAST
load("Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio.RData")
#First, export list of ReadIDs of Homo sapiens, so these can be easily discarded later in order to upload the RAW data to ENA.
Homo_sapiens_ReadIDs <- Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio %>% filter(species == "Homo sapiens") %>% select(Read_ID)
#Homo_sapiens_ReadIDs <- as.data.frame(gsub("_barcode[0-9]*","", Homo_sapiens_reads$Read_ID))
write.table(Homo_sapiens_ReadIDs, "Homo_sapiens_ReadIDs.txt", quote = F, row.names = F, col.names = F, append = F)

# Continue with dataset, filter on PI, alignment length and coverage
Native_eDNA_Sturgeon_Sequencedataset_QC <- Native_eDNA_Sturgeon_Sequencedataset_Blijdorp_Biesbosch_A.sturio %>% filter(PercIdent > 98.99) %>% filter(Querylength > 149) %>% filter(Alignmentlength/Querylength > 0.8)
# Remove redundant columns
Native_eDNA_Sturgeon_Sequencedataset_QC <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% select(!(Subjectlength:TaxID))
#Pull barcode from Read_ID column
Native_eDNA_Sturgeon_Sequencedataset_QC$Barcode <- Native_eDNA_Sturgeon_Sequencedataset_QC$Read_ID
Native_eDNA_Sturgeon_Sequencedataset_QC$Barcode <- str_extract(string = Native_eDNA_Sturgeon_Sequencedataset_QC$Barcode, pattern = "barcode[0-9]*")
# Only keep fish
Native_eDNA_Sturgeon_Sequencedataset_QC <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(class %in% c("Actinopteri", "Chondrostei", "Chondrichthyes"))
# Add read count per barcode
BarcodeReadCount <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% group_by(Barcode) %>% summarise(Fish_ReadCount = n())
Native_eDNA_Sturgeon_Sequencedataset_QC <- left_join(Native_eDNA_Sturgeon_Sequencedataset_QC, BarcodeReadCount)
rm(BarcodeReadCount)

#### Quality control ####
#check unique species found
unique(sort(Native_eDNA_Sturgeon_Sequencedataset_QC$species))
#Use the warnings to change the species column to genus/family level
Native_eDNA_Sturgeon_Sequencedataset_QC <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% mutate(
  species = case_when(
    genus == "unclassified" ~ paste0(family, " sp."),
    species == "unclassified" ~ paste0(genus, " sp."),
    TRUE ~ species))

# Check how many warnings are present
length(sort(unique(Native_eDNA_Sturgeon_Sequencedataset_QC$warning)))
sort(table(Native_eDNA_Sturgeon_Sequencedataset_QC$warning))

#Check how often each species is found
sort(table(Native_eDNA_Sturgeon_Sequencedataset_QC$species), decreasing = T)

# Only keep species with a minimum read count of 10 across the total dataset AND ...
Abundantspecies <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% count(species, .drop = F) %>% filter(n > 9) %>% select(species)
Native_eDNA_Sturgeon_Sequencedataset_QC <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(species %in% Abundantspecies$species)
rm(Abundantspecies)

# ... at least 0.01% of Fish_ReadCount in a single barcode AND ...
AbundantspeciesBarcode <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% group_by(Barcode, species, Fish_ReadCount) %>% summarise(ReadCount = n())
AbundantspeciesBarcode$Abundance0.0001 <- ifelse(AbundantspeciesBarcode$ReadCount/AbundantspeciesBarcode$Fish_ReadCount <0.0001, "NO", "YES")
AbundantspeciesBarcode$Barcode_species <- paste0(AbundantspeciesBarcode$Barcode, "_", AbundantspeciesBarcode$species)
AbundantspeciesBarcode <- AbundantspeciesBarcode %>% ungroup() %>% select(Barcode_species, Abundance0.0001)
Native_eDNA_Sturgeon_Sequencedataset_QC$Barcode_species <- paste0(Native_eDNA_Sturgeon_Sequencedataset_QC$Barcode, "_", Native_eDNA_Sturgeon_Sequencedataset_QC$species)
Native_eDNA_Sturgeon_Sequencedataset_QC <- left_join(Native_eDNA_Sturgeon_Sequencedataset_QC, AbundantspeciesBarcode)
Native_eDNA_Sturgeon_Sequencedataset_QC <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(Abundance0.0001 == "YES")
rm(AbundantspeciesBarcode)

# ... at least a read count of 3 WITHIN A SINGLE BARCODE following this filtering step
SpeciesBarcode <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% group_by(Barcode, species, Fish_ReadCount) %>% summarise(ReadCount = n())
SpeciesBarcode$ThreeReads <- ifelse(SpeciesBarcode$ReadCount <3, "NO", "YES")
SpeciesBarcode$Barcode_species <- paste0(SpeciesBarcode$Barcode, "_", SpeciesBarcode$species)
SpeciesBarcode <- SpeciesBarcode %>% ungroup() %>% select(Barcode_species, ThreeReads)
Native_eDNA_Sturgeon_Sequencedataset_QC <- left_join(Native_eDNA_Sturgeon_Sequencedataset_QC, SpeciesBarcode)
Native_eDNA_Sturgeon_Sequencedataset_QC <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(ThreeReads == "YES")
rm(SpeciesBarcode)

#Load metadata
MetaData <- read.csv("Native_Sequencing_Barcode_allocation.csv", sep = ",")
#And add metadata to Sequencedataset
Native_eDNA_Sturgeon_Sequencedataset_QC <- left_join(Native_eDNA_Sturgeon_Sequencedataset_QC, MetaData)

#Get list of which species are present at Blijdorp
Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(Sample_Location == "Blijdorp") %>%
  filter(Filter_Type == "1.2_um") %>% select(species) %>% distinct() %>% arrange(species)
Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(Sample_Location == "Blijdorp") %>%
  filter(Filter_Type == "High_flow") %>% select(species) %>% distinct() %>% arrange(species)
# .. and Biesbosch
Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(Sample_Location == "Biesbosch") %>%
  filter(Filter_Type == "1.2_um") %>% select(species) %>% distinct() %>% arrange(species)
Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(Sample_Location == "Biesbosch") %>%
  filter(Filter_Type == "High_flow") %>% filter(Filter_volume == "2L") %>% select(species) %>% distinct() %>% arrange(species)
# Biesbosch Smax only
Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(Sample_Location == "Biesbosch") %>%
  filter(Barcode == "barcode09") %>% select(species) %>% distinct() %>% arrange(species)

# Manual deletion of reads identified to family level and unclassified sp.
Native_eDNA_Sturgeon_Sequencedataset_QC <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(species != "Leuciscidae sp.") %>% filter(species != "unclassified sp.")
# Merge any Acipenser sp. to Acipenser sturio
Native_eDNA_Sturgeon_Sequencedataset_QC$species[Native_eDNA_Sturgeon_Sequencedataset_QC$genus == "Acipenser"] <- "Acipenser sturio"

# Calculate Metazoan Read count
FishReadCount <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% select(Barcode, species) %>% group_by(Barcode) %>% summarise(Fish_ReadCount =  n())

# Calculate species read count
SpeciesRatiosMetagenomics <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% select(Barcode, species, Fish_ReadCount) %>% group_by(Barcode, species, Fish_ReadCount) %>% summarise(Read_Count =  n())
SpeciesRatiosMetagenomics$Percentage <- SpeciesRatiosMetagenomics$Read_Count/SpeciesRatiosMetagenomics$Fish_ReadCount*100

# Convert to smaller dataframe
Sequencedataset_plotting <- Native_eDNA_Sturgeon_Sequencedataset_QC %>%
  group_by(species, Barcode, Sample_ID, Sample_Location, Filter_Type, Filter_volume) %>% 
  select(Barcode, superkingdom:species, Sample_ID:Filter_volume) %>%
  summarise(Read_Count = n())

# Total read count
sum(Sequencedataset_plotting$Read_Count)
# Mean read count + SD for each SampleID
Sequencedataset_plotting %>% group_by(Sample_ID) %>%
  summarise(sum = sum(Read_Count)) %>%
  summarise(mean = mean(sum),
            sd = sd(sum),
            median = median(sum),
            IQR = IQR(sum))
# Average N50 (Querylength)
Native_eDNA_Sturgeon_Sequencedataset_QC %>%
  group_by(Sample_ID) %>%
  summarise(y = sum(Querylength)) %>%
  summarise(mean = mean(y),
            sd = sd(y),
            median = median(y),
            IQR = IQR(y))
# Average N50 per location (Querylength)
Native_eDNA_Sturgeon_Sequencedataset_QC %>%
  group_by(Sample_Location) %>%
  summarise(y = mean(Querylength))
Native_eDNA_Sturgeon_Sequencedataset_QC %>% group_by(Sample_Location, Filter_Type, Filter_volume) %>%
  summarise(mean = mean(Querylength),
            sd = sd(Querylength),
            median = median(Querylength),
            IQR = IQR(Querylength),
            n = n()) %>%
  ungroup() %>%
  as.data.frame
# Average N50 for each filter type and location
SummaryStats <- Native_eDNA_Sturgeon_Sequencedataset_QC %>%
  group_by(Filter_Type, Sample_Location) %>%
  summarise(mean = mean(Querylength),
            sd = sd(Querylength),
            median = median(Querylength),
            IQR = IQR(Querylength),
            n = n()) %>%
  ungroup() %>%
  as.data.frame

# T tests on differences between N50
#Biesbosch 1.2 versus high-flow
tsum.test(mean.x = SummaryStats[1,3], s.x = SummaryStats[1,4], n.x = 3,
          mean.y = SummaryStats[4,3], s.y = SummaryStats[4,4], n.y = 3,
          alternative = "two.sided")
#Biesbosch Bucket 1.2 versus high-flow
tsum.test(mean.x = SummaryStats[2,3], s.x = SummaryStats[2,4], n.x = 3,
          mean.y = SummaryStats[5,3], s.y = SummaryStats[5,4], n.y = 3,
          alternative = "two.sided")
#Blijdorp 1.2 versus high-flow
tsum.test(mean.x = SummaryStats[3,3], s.x = SummaryStats[3,4], n.x = 3,
          mean.y = SummaryStats[6,3], s.y = SummaryStats[6,4], n.y = 3,
          alternative = "two.sided")


# Fraction of Acipenser sturio in total and per barcode
Sturio <- Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(species == "Acipenser sturio")
Sturio <- Sturio %>% group_by(Barcode, Fish_ReadCount) %>% summarise(ReadCount = n())
Sturio$Ratio <- Sturio$ReadCount/Sturio$Fish_ReadCount*100
Sturio <- as.data.frame(Sturio)
# A. sturio N50 of each filter type and location
Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(species == "Acipenser sturio") %>% group_by(Sample_Location, Filter_Type, Filter_volume) %>%
  summarise(mean = mean(Querylength),
            sd = sd(Querylength),
            median = median(Querylength),
            IQR = IQR(Querylength),
            n = n()) %>%
  ungroup() %>%
  as.data.frame

Native_eDNA_Sturgeon_Sequencedataset_QC %>% filter(species == "Acipenser sturio") %>% group_by(Sample_Location, Filter_volume) %>%
  summarise(mean = mean(Querylength),
            sd = sd(Querylength),
            median = median(Querylength),
            IQR = IQR(Querylength),
            n = n()) %>%
  ungroup() %>%
  as.data.frame

# Make species palette
species.palette <- distinctColorPalette(length(unique(Sequencedataset_plotting$species)))

#Plot normalised species read count for each Ecological_collection_location
#You can change the dataset to MiFish, COI and 2kb, depending on the question. You can also play around with plotting species/family/class.
Sequencedataset_plotting %>% 
  filter(Filter_volume == "2L") %>% 
  ggplot() +
  geom_bar(aes(y = Read_Count, x = Sample_Location, fill = species), stat="identity", position = "fill") + 
  scale_fill_manual("legend", values = species.palette) + 
  theme(axis.text.x=element_text(angle = 90, vjust = 0.4, size = 12)) +
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank()) +
  #scale_x_discrete(limits = PlotOrder_xaxis) +
  guides(fill=guide_legend(ncol=1, title = "Species")) +
  scale_y_continuous(expand = c(0,0)) +
  facet_grid(rows = "Filter_Type") +
  theme(panel.spacing = unit(2, "lines"))
