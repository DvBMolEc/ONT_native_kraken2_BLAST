# title: "Visualisation BLASTed ONT data Acipenser sturio MiFish, COI, 2kb"
# author: "Daniël van Berkel"
# date: "18-9-2020"
# revised: 22-05-2025
# Rversion: 4.4.3

##### Libraries #####
library("dplyr")
library("ggplot2")
library("reshape2")
library("randomcoloR")

# ##### Input parameters #####
#load MiFish RObject from decona
load("/Decona_MiFish/result/reclustered/Decona_R_Object.Rdata")
#Remove any lines without Read_Counts, and clear up the taxonomic names
Sequencedataset.MiFish <- Sequencedataset %>% filter(!is.na(Sequencedataset$Read_Count)) %>% select(!Taxonomy)
rm(Sequencedataset)
#Check total Read Count
sum(Sequencedataset.MiFish$Read_Count)
#Pull barcode from SeqID column
Sequencedataset.MiFish$Barcode <- Sequencedataset.MiFish$uniqueID
Sequencedataset.MiFish <- tidyr::separate(data = Sequencedataset.MiFish, col = "Barcode", into = "Barcode", sep = "_", )
# Calculate Total_readcount, just to be sure (some decona versions have an issues with this)
TotalReadCount.MiFish <- Sequencedataset.MiFish %>% group_by(Barcode) %>% summarise(Total_Readcount = sum(Read_Count))
Sequencedataset.MiFish <- left_join(Sequencedataset.MiFish, TotalReadCount.MiFish)
rm(TotalReadCount.MiFish)
Sequencedataset.MiFish <- Sequencedataset.MiFish %>% select(!Total_readcount)

#### Quality control ####
#check unique species found
unique(sort(Sequencedataset.MiFish$species))
#Lots of Bacteria, remove those from the dataset first
Sequencedataset.MiFish <- Sequencedataset.MiFish %>% filter(class %in% c("Actinopteri", "Chondrostei", "Chondrichthyes"))
#Sequencedataset.MiFish <- Sequencedataset.MiFish[!(Sequencedataset.MiFish$class == "Aves"), ]
Sequencedataset.MiFish <- Sequencedataset.MiFish %>% filter(!is.na(Sequencedataset.MiFish$Read_Count))
#check unique species found
unique(sort(Sequencedataset.MiFish$species))
#Use the warnings to change the species column to genus/family level
Sequencedataset.MiFish <- Sequencedataset.MiFish %>% mutate(
  species = case_when(
    genus == "unclassified" ~ paste0(family, " sp."),
    species == "unclassified" ~ paste0(genus, " sp."),
    TRUE ~ species))

  #### Sequence quality ####
#Filter on Percentage Identity and Alignment length
Sequencedataset.MiFish <- Sequencedataset.MiFish %>% filter(PercIdent > 99) %>% filter(Alignmentlength > 160)
# Check how many reads remain
sum(Sequencedataset.MiFish$Read_Count)

# Check warnings and adjust species accordingly
sort(unique(Sequencedataset.MiFish$warning))

#Check how often each species is found
table(Sequencedataset.MiFish$species)

#Load metadata
MetaData <- read.csv("PCR_MiFish_COI_2kb_Barcode_allocation.csv", sep = ",")
#Select relevant columns
MetaData.MiFish <- MetaData %>% filter(Primer == "MiFish") %>% select(c("Barcode", "Ecological_Collection_Location", "Filter_type", "Filter_volume", "SampleID"))
#And add metadata to Sequencedataset
Sequencedataset.MiFish <- left_join(Sequencedataset.MiFish, MetaData.MiFish)

#Sum values within one PCR replicate (barcode)
Sequencedataset.MiFish <- Sequencedataset.MiFish %>% group_by(Barcode, species, Ecological_Collection_Location, Filter_type, Filter_volume, SampleID, Total_Readcount) %>% summarise(
  Read_Count_Sum = sum(Read_Count)
) %>% ungroup()

# Remove species entries which have low read counts and low presence rate.
# Retain entry if abundance is >0.1% relative read count AND is detected in at least 2 of the three PCR replicates
# Retain entry if abundance is >1% relaive read cound AND is detected in at least 1 PCR replicates.
# In this case, each barcode is a single PCR replicate.
# Add species with > 1% read count
Sequencedataset.MiFish$Abundance0.01 <- ifelse(Sequencedataset.MiFish$Read_Count_Sum/Sequencedataset.MiFish$Total_Readcount <0.01, "NO", "YES")
# And check which species have >0.1% read count
Sequencedataset.MiFish$Abundance0.001 <- ifelse(Sequencedataset.MiFish$Read_Count_Sum/Sequencedataset.MiFish$Total_Readcount <0.001, "NO", "YES")
# Calculate number of PCR replicates for each SampleID (Biological replicate) and add to Sequencedataset
PCR_Replicates <- Sequencedataset.MiFish %>% ungroup() %>% select(Barcode, SampleID) %>% distinct() %>% count(SampleID, name = "PCR_Replicates")
Sequencedataset.MiFish <- left_join(Sequencedataset.MiFish, PCR_Replicates)
# Calculate number of occurrences of each species in each SampleID (All PCR replicates)
Species.SampleID <- as.data.frame.matrix(table(Sequencedataset.MiFish$SampleID, Sequencedataset.MiFish$species))
Species.SampleID$SampleID <- rownames(Species.SampleID)
Species.SampleID <- tidyr::pivot_longer(Species.SampleID, !SampleID, names_to = "species", values_to = "PCR_Counts")
Sequencedataset.MiFish <- left_join(Sequencedataset.MiFish, Species.SampleID, by = c("species", "SampleID"))
Sequencedataset.MiFish$KeepEntry <- ifelse(Sequencedataset.MiFish$Abundance0.01 == "YES", "YES", 
                                           ifelse(Sequencedataset.MiFish$Abundance0.001 == "YES" & !Sequencedataset.MiFish$PCR_Counts <2, "YES", "NO"))
Sequencedataset.MiFish <- Sequencedataset.MiFish %>% filter(KeepEntry == "YES")

#Get list of which species are present at Blijdorp
Sequencedataset.MiFish %>% filter(Ecological_Collection_Location == "Blijdorp") %>%
  filter(Filter_type == "Normal") %>% select(species) %>% distinct()
Sequencedataset.MiFish %>% filter(Ecological_Collection_Location == "Blijdorp") %>%
  filter(Filter_type == "High_flow") %>% select(species) %>% distinct()
# .. and Biesbosch
Sequencedataset.MiFish %>% filter(Ecological_Collection_Location == "Biesbosch_Holding_tank") %>%
  filter(Filter_type == "Normal") %>% select(species) %>% distinct()
Sequencedataset.MiFish %>% filter(Ecological_Collection_Location == "Biesbosch_Holding_tank") %>%
  filter(Filter_type == "High_flow") %>% select(species) %>% distinct()

# Read statistics
# Total read count after all filtering steps
sum(Sequencedataset.MiFish$Read_Count_Sum)
# Mean read count + SD for each SampleID
Sequencedataset.MiFish %>% group_by(SampleID) %>%
  filter(SampleID != "-DNA") %>%
  summarise(sum = sum(Read_Count_Sum)) %>%
  summarise(mean = mean(sum),
            sd = sd(sum),
            median = median(sum),
            IQR = IQR(sum))
# Total Fish read count
Fish_ReadCount <- Sequencedataset.MiFish %>% select(Barcode, Read_Count_Sum) %>% group_by(Barcode) %>% summarise(FishReadCount =  sum(Read_Count_Sum))

      #### COI ####

#load COI RObject from decona
load("/Decona_COI/result/reclustered/Decona_R_Object.Rdata")
#Remove any lines without Read_Counts, and clear up the name
Sequencedataset.COI <- Sequencedataset %>% filter(!is.na(Sequencedataset$Read_Count)) %>% select(!Taxonomy)
rm(Sequencedataset, Sequencedataset_qualityfiltered)
#See total Read Count
sum(Sequencedataset.COI$Read_Count)
#Pull barcode from SeqID column
Sequencedataset.COI$Barcode <- Sequencedataset.COI$uniqueID
Sequencedataset.COI <- tidyr::separate(data = Sequencedataset.COI, col = "Barcode", into = "Barcode", sep = "_", )
# Calculate Total_Readcount, just to be sure (some decona versions have an issues with this)
TotalReadCount.COI <- Sequencedataset.COI %>% group_by(Barcode) %>% summarise(Total_Readcount = sum(Read_Count))
Sequencedataset.COI <- left_join(Sequencedataset.COI, TotalReadCount.COI)
rm(TotalReadCount.COI)
Sequencedataset.COI <- Sequencedataset.COI %>% select(!Total_readcount)
#### Quality control ####
#Check all phyla found
sort(unique(Sequencedataset.COI$phylum))
# Only select fish
Sequencedataset.COI <- Sequencedataset.COI %>% filter(class %in% c("Actinopteri", "Chondrostei", "Chondrichthyes"))
#Check how many reads are left
sum(Sequencedataset.COI$Read_Count)

#Use the warnings to change the species column to genus/family level
library("dplyr")
Sequencedataset.COI <- Sequencedataset.COI %>% mutate(
  species = case_when(
    genus == "unclassified" ~ paste0(family, " sp."),
    species == "unclassified" ~ paste0(genus, " sp."),
    TRUE ~ species))

#Remove all additional identifiers following sp., cf. and aff. (Remove anything with a period, followed by a space and any character(s))
Sequencedataset.COI$species <- gsub("\\. +.*", "\\.", Sequencedataset.COI$species)

#Filter on Percentage Identity and Alignment length
Sequencedataset.COI <- Sequencedataset.COI %>% filter(PercIdent > 99) %>% filter(Alignmentlength > 250)
sum(Sequencedataset.COI$Read_Count)
#Add metadata to Sequencedataset
MetaData.COI <- MetaData %>% filter(Primer == "COI") %>% select(c("Barcode", "Ecological_Collection_Location", "Filter_type", "Filter_volume", "SampleID"))
#And add metadata to Sequencedataset
Sequencedataset.COI <- left_join(Sequencedataset.COI, MetaData.COI)

#Sum values within one barcode (three PCR replicates)
Sequencedataset.COI <- Sequencedataset.COI %>% group_by(Barcode, species, Ecological_Collection_Location, Filter_type, Filter_volume, SampleID, Total_Readcount) %>% summarise(
  Read_Count_Sum = sum(Read_Count)
)

# Remove species entries which have low read counts and low presence rate, and are thus likely to be contamination of some sort.
# 1) Retain entry if abundance is >0.1% relative read count AND is detected in at least 2 of the three PCR replicates
# 2) Retain entry if abundance is >1% relaive read cound AND is detected in at least 1 PCR replicates.
# In this case, each barcode is a pool of three PCR replicates. It is therefore not possible to check the second rule.
# Add species with > 1% read count
Sequencedataset.COI$Abundance0.01 <- ifelse(Sequencedataset.COI$Read_Count_Sum/Sequencedataset.COI$Total_Readcount <0.01, "NO", "YES")
Sequencedataset.COI <- Sequencedataset.COI %>% filter(Abundance0.01 == "YES")
Sequencedataset.COI <- ungroup(Sequencedataset.COI)

# Obtain read count following all filtering steps
sum(Sequencedataset.COI$Read_Count_Sum)

#Get list of which species are present at Blijdorp
Sequencedataset.COI %>% filter(Ecological_Collection_Location == "Blijdorp") %>%
  filter(Filter_type == "Normal") %>% select(species) %>% distinct()
Sequencedataset.COI %>% filter(Ecological_Collection_Location == "Blijdorp") %>%
  filter(Filter_type == "High_flow") %>% select(species) %>% distinct()
# .. and Biesbosch
Sequencedataset.COI %>% filter(Ecological_Collection_Location == "Biesbosch_Holding_tank") %>%
  filter(Filter_type == "Normal") %>% select(species) %>% distinct()
Sequencedataset.COI %>% filter(Ecological_Collection_Location == "Biesbosch_Holding_tank") %>%
  filter(Filter_type == "High_flow") %>% select(species) %>% distinct()

# Read statistics
# Total read count after all filtering steps
sum(Sequencedataset.COI$Read_Count_Sum)
# Mean read count + SD for each SampleID
Sequencedataset.COI %>% group_by(SampleID) %>%
  filter(SampleID != "-PCR") %>%
  summarise(sum = sum(Read_Count_Sum)) %>%
  summarise(mean = mean(sum),
            sd = sd(sum),
            median = median(sum),
            IQR = IQR(sum))


      #### 2kb ####

#load 2kb RObject from decona
load("/Decona_2kb/result/reclustered/Decona_R_Object.Rdata")
#Remove any lines without Read_Counts, and clear up the name
Sequencedataset.2kb <- Sequencedataset %>% filter(!is.na(Sequencedataset$Read_Count)) %>% select(!Taxonomy)
rm(Sequencedataset, Sequencedataset_qualityfiltered)
#See total Read Count
sum(Sequencedataset.2kb$Read_Count)
#Pull barcode from SeqID column
Sequencedataset.2kb$Barcode <- Sequencedataset.2kb$uniqueID
Sequencedataset.2kb <- tidyr::separate(data = Sequencedataset.2kb, col = "Barcode", into = "Barcode", sep = "_", )
# Calculate Total_Readcount, just to be sure (some decona versions have an issues with this)
TotalReadCount.2kb <- Sequencedataset.2kb %>% group_by(Barcode) %>% summarise(Total_Readcount = sum(Read_Count))
Sequencedataset.2kb <- left_join(Sequencedataset.2kb, TotalReadCount.2kb)
rm(TotalReadCount.2kb)
Sequencedataset.2kb <- Sequencedataset.2kb %>% select(!Total_readcount)
#### Quality control ####
# Only select fish
Sequencedataset.2kb <- Sequencedataset.2kb %>% filter(class %in% c("Actinopteri", "Chondrostei", "Chondrichthyes"))
#Use the warnings to change the species column to genus/family level
library("dplyr")
Sequencedataset.2kb <- Sequencedataset.2kb %>% mutate(
  species = case_when(
    genus == "unclassified" ~ paste0(family, " sp."),
    species == "unclassified" ~ paste0(genus, " sp."),
    TRUE ~ species))

#Remove all additional identifiers following sp., cf. and aff. (Remove anything with a period, followed by a space and any character(s))
Sequencedataset.2kb$species <- gsub("\\. +.*", "\\.", Sequencedataset.2kb$species)

#Filter on Percentage Identity and Alignment length
Sequencedataset.2kb <- Sequencedataset.2kb %>% filter(PercIdent > 99) %>% filter(Alignmentlength > 1600)
sum(Sequencedataset.2kb$Read_Count)
#Add metadata to Sequencedataset
MetaData.2kb <- MetaData %>% filter(Primer == "2_kb") %>% select(c("Barcode", "Ecological_Collection_Location", "Filter_type", "Filter_volume", "SampleID"))
#And add metadata to Sequencedataset
Sequencedataset.2kb <- left_join(Sequencedataset.2kb, MetaData.2kb)

#Sum values within one barcode (three PCR replicates)
Sequencedataset.2kb <- Sequencedataset.2kb %>% group_by(Barcode, species, Ecological_Collection_Location, Filter_type, Filter_volume, SampleID, Total_Readcount) %>% summarise(
  Read_Count_Sum = sum(Read_Count)
) %>% ungroup()

# Remove species entries which have low read counts and low presence rate, and are thus likely to be contamination of some sort.
# 1) Retain entry if abundance is >0.1% relative read count AND is detected in at least 2 of the three PCR replicates
# 2) Retain entry if abundance is >1% relaive read cound AND is detected in at least 1 PCR replicates.
# In this case, each barcode is a pool of three PCR replicates. It is therefore not possible to check the second rule.
# Add species with > 1% read count
Sequencedataset.2kb$Abundance0.01 <- ifelse(Sequencedataset.2kb$Read_Count_Sum/Sequencedataset.2kb$Total_Readcount <0.01, "NO", "YES")
Sequencedataset.2kb <- Sequencedataset.2kb %>% filter(Abundance0.01 == "YES")

#Get list of which species are present at Blijdorp
Sequencedataset.2kb %>% filter(Ecological_Collection_Location == "Blijdorp") %>%
  filter(Filter_type == "Normal") %>% select(species) %>% distinct()
Sequencedataset.2kb %>% filter(Ecological_Collection_Location == "Blijdorp") %>%
  filter(Filter_type == "High_flow") %>% select(species) %>% distinct()
# .. and Biesbosch
Sequencedataset.2kb %>% filter(Ecological_Collection_Location == "Biesbosch_Holding_tank") %>%
  filter(Filter_type == "Normal") %>% select(species) %>% distinct()
Sequencedataset.2kb %>% filter(Ecological_Collection_Location == "Biesbosch_Holding_tank") %>%
  filter(Filter_type == "High_flow") %>% select(species) %>% distinct()

# Read statistics
# Total read count after all filtering steps
sum(Sequencedataset.2kb$Read_Count_Sum)
# Mean read count + SD for each SampleID
Sequencedataset.2kb %>% group_by(SampleID) %>%
  summarise(sum = sum(Read_Count_Sum)) %>%
  summarise(mean = mean(sum),
            sd = sd(sum),
            median = median(sum),
            IQR = IQR(sum))

# Calculate Metazoan Read Count and export
FishReadCount <- rbind(Sequencedataset.MiFish[, 1:9], Sequencedataset.COI[, 1:9], Sequencedataset.2kb[, 1:9])
FishReadCount <- FishReadCount %>% select(Barcode, Read_Count_Sum, Ecological_Collection_Location) %>% group_by(Barcode, Ecological_Collection_Location) %>% summarise(FishReadCount =  sum(Read_Count_Sum))

# Calculate species proportions per barcode and export
SpeciesRatiosMetabarcoding <- rbind(Sequencedataset.MiFish[, 1:9], Sequencedataset.COI[, 1:9], Sequencedataset.2kb[, 1:9])
SpeciesRatiosMetabarcoding <- left_join(SpeciesRatiosMetabarcoding, FishReadCount)
SpeciesRatiosMetabarcoding$Proportion <- SpeciesRatiosMetabarcoding$Read_Count_Sum/SpeciesRatiosMetabarcoding$FishReadCount*100
SpeciesRatiosMetabarcoding <- SpeciesRatiosMetabarcoding %>% select(Ecological_Collection_Location, Barcode, species, Read_Count_Sum, FishReadCount, Proportion, Total_Readcount)

##### Basic visualizations #####
#Make plotorder that visually makes sense (Close to turbine to further away)
#PlotOrder_xaxis <-c("Turbine_1", "Turbine_2", "Turbine_3", "Sand_IN_OWF", "Sand_OUT_OWF", "Control_COAST")

#Generate colour palette. Each time you run this, a new palette is generated. 
#If you're happy with the palette, make sure to save it for future use.
#Depending on what you would like to plot (species, family, order, class), you can might need a new palette
species.palette <- distinctColorPalette(length(unique(Sequencedataset.MiFish$species)))

#Plot normalised species read count for each Ecological_collection_location
#You can change the dataset to MiFish, COI and 2kb, depending on the question. You can also play around with plotting species/family/class.
Sequencedataset.MiFish %>% 
  filter(Filter_volume == "2L") %>% 
  ggplot() +
  geom_bar(aes(y = Read_Count_Sum, x = Ecological_Collection_Location, fill = species), stat="identity", position = "fill") + 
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
  facet_grid(rows = "Filter_type") +
  theme(panel.spacing = unit(2, "lines"))
Trophic_levels <- Trophic_levels %>% select(Species, FoodTroph)
