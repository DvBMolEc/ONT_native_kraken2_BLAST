#title: "Acipenser_sturio_eDNA_methylation.R"
#author: "Daniël van Berkel"
#date: "2025-08-08"
#Rversion: 4.5.1
  
  # Load libraries
if (!require("BiocManager", quietly = TRUE))
     install.packages("BiocManager")
BiocManager::install("methylKit")
library("methylKit")
library("ggplot2")
library("tidyr")
library("dplyr")
library("pheatmap")
library("RColorBrewer")

# Import methRead for all individuals with minimal coverage of 3
file.list.data.5mCG = list(
  file.path("/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_S_filtered.txt"),
  file.path("/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_N_filtered.txt"),
  file.path("/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_S_filtered.txt"),
  file.path("/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_N_filtered.txt"),
  file.path("/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode07_filtered.txt"),
  file.path("/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode08_filtered.txt"),
  file.path("/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode09_filtered.txt")
  )
file.list.data.5mC = list(
  file.path("/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_S_filtered.txt"),
  file.path("/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_N_filtered.txt"),
  file.path("/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_S_filtered.txt"),
  file.path("/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_N_filtered.txt"),
  file.path("/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode07_filtered.txt"),
  file.path("/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode08_filtered.txt"),
  file.path("/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode09_filtered.txt")
)
file.list.data.6mA = list(
  file.path("/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_S_filtered.txt"),
  file.path("/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_N_filtered.txt"),
  file.path("/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_S_filtered.txt"),
  file.path("/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_N_filtered.txt"),
  file.path("/Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode07_filtered.txt"),
  file.path("/Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode08_filtered.txt"),
  file.path("/Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode09_filtered.txt")
)

# Unite data. Add environment as treatment
# 0 = Biesbosch
# 1 = Blijdorp
# 2 = Biesbosch Bucket
myobj.data.5mC = methRead(file.list.data.5mC,
                          sample.id = list("Bies S", "Bies N", "Blij S", "Blij N", "Bies SE", "Bies NE", "Bies Smax"),
                          assembly = "AY544133",
                          treatment = c(1, 1, 0, 0, 2, 2, 1),
                          context = "CHH", mincov = 3)
myobj.data.5mCG = methRead(file.list.data.5mCG,
                      sample.id = list("Bies S", "Bies N", "Blij S", "Blij N", "Bies SE", "Bies NE", "Bies Smax"),
                      assembly = "AY544133",
                      treatment = c(1, 1, 0, 0, 2, 2, 1),
                      context = "CpG", mincov = 3)
myobj.data.6mA = methRead(file.list.data.6mA,
                           sample.id = list("Bies S", "Bies N", "Blij S", "Blij N", "Bies SE", "Bies NE", "Bies Smax"),
                           assembly = "AY544133",
                           treatment = c(1, 1, 0, 0, 2, 2, 1),
                           context = "6mA", mincov = 3)
#Unite the data
meth.5mC = methylKit::unite(myobj.data.5mC)
meth.5mCG = methylKit::unite(myobj.data.5mCG)
meth.6mA = methylKit::unite(myobj.data.6mA)

# Visualise differences
getCorrelation(meth.5mC, plot = T)
getCorrelation(meth.5mCG, plot = T)
getCorrelation(meth.6mA, plot = T)
clusterSamples(meth.5mC)
clusterSamples(meth.5mCG)
clusterSamples(meth.6mA)
PCASamples(meth.5mC)
PCASamples(meth.5mCG)
PCASamples(meth.6mA)

# Here, we specify filter used and add it as a covariate (High flow filter = 0, conventional filter = 1)
covariates_filter.type = data.frame(filter_type=c(1, 0, 1, 0, 1, 0, 1))

meth.5mC.corrected.covar <- calculateDiffMeth(meth.5mC, covariates = covariates_filter.type, overdispersion = "MN")
meth.5mCG.corrected.covar <- calculateDiffMeth(meth.5mCG, covariates = covariates_filter.type, overdispersion = "MN")
meth.6mA.corrected.covar <- calculateDiffMeth(meth.6mA, covariates = covariates_filter.type, overdispersion = "MN")

meth.sampleAnnotation = data.frame(Location=c("Biesbosch_Holding_tank", "Biesbosch_Bucket", "Blijdorp", "Blijdorp", 
                                       "Biesbosch_Holding_tank", "Biesbosch_Bucket", "Biesbosch_Holding_tank"), 
                            filter.type = c("Low_cost", "Standard", "Low_cost", "Standard", 
                                            "Low_cost", "Standard", "Low_cost"))
assocComp(meth.5mC, sampleAnnotation = meth.sampleAnnotation)
assocComp(meth.5mCG, sampleAnnotation = meth.sampleAnnotation)
assocComp(meth.6mA, sampleAnnotation = meth.sampleAnnotation)

# Pairwise comparison of eDNA samples based on differentially methylated sites.
SAMPLES <- c("Bies S", "Bies N", "Blij S", "Blij N", "Bies SE", "Bies NE", "Bies Smax")
meth.5mC.PW <- reorganize(meth.6mA, sample.ids = c(SAMPLES[1], SAMPLES[2]), treatment = c(1,0))
PW <- calculateDiffMeth(meth.5mC.PW)
PW$pvalue[temp$start == 1717]


# Methylation statistics
  # Methylation coverage 5mC
Methylation.coverage.5mC <- as.data.frame(meth.5mC@.Data)
colnames(Methylation.coverage.5mC) <- colnames(meth.5mC)
Methylation.coverage.5mC <- Methylation.coverage.5mC %>% select(contains("coverage"))
# Overall mean + SD
mean(as.matrix(Methylation.coverage.5mC))
sd(as.matrix(Methylation.coverage.5mC))
# Mean + SD per (pooled) sample
Methylation.coverage.5mC %>% summarise(across(.cols = everything(), .fns = list(Mean = mean, SD = sd)))
# Overall methylation rate
mean(percMethylation(methylBase.obj = meth.5mC))
sd(percMethylation(methylBase.obj = meth.5mC))
# Methylation rate per (pooled) sample
Methylation.rate.5mC <- as.data.frame(percMethylation(methylBase.obj = meth.5mC))
Methylation.rate.5mC.summary <- Methylation.rate.5mC %>% summarise(across(.cols = everything(), .fns = list(Mean = mean, SD = sd)))
# Statistical differences between samples
  # Transform data
Methylation.rate.5mC <- pivot_longer(Methylation.rate.5mC, cols = c("Bies S", "Bies N", "Blij S", "Blij N", "Bies SE", "Bies NE", "Bies Smax"))
kruskal.test(name ~ value, Methylation.rate.5mC)

# Methylation coverage 5mCG
Methylation.coverage.5mCG <- as.data.frame(meth.5mCG@.Data)
colnames(Methylation.coverage.5mCG) <- colnames(meth.5mCG)
Methylation.coverage.5mCG <- Methylation.coverage.5mCG %>% select(contains("coverage"))
# Overall mean + SD
mean(as.matrix(Methylation.coverage.5mCG))
sd(as.matrix(Methylation.coverage.5mCG))
# Mean + SD per (pooled) sample
Methylation.coverage.5mCG %>% summarise(across(.cols = everything(), .fns = list(Mean = mean, SD = sd)))
# Overall methylation rate
mean(percMethylation(methylBase.obj = meth.5mCG))
sd(percMethylation(methylBase.obj = meth.5mCG))
# Methylation rate per (pooled) sample
Methylation.rate.5mCG <- as.data.frame(percMethylation(methylBase.obj = meth.5mCG))
Methylation.rate.5mCG.summary <- Methylation.rate.5mCG %>% summarise(across(.cols = everything(), .fns = list(Mean = mean, SD = sd)))
# Statistical differences between samples
  # Transform data
Methylation.rate.5mCG <- pivot_longer(Methylation.rate.5mCG, cols = c("Bies S", "Bies N", "Blij S", "Blij N", "Bies SE", "Bies NE", "Bies Smax"))
kruskal.test(name ~ value, Methylation.rate.5mCG)

# Methylation coverage 6mA
Methylation.coverage.6mA <- as.data.frame(meth.6mA@.Data)
colnames(Methylation.coverage.6mA) <- colnames(meth.6mA)
Methylation.coverage.6mA <- Methylation.coverage.6mA %>% select(contains("coverage"))
# Overall coverage mean + SD
mean(as.matrix(Methylation.coverage.6mA))
sd(as.matrix(Methylation.coverage.6mA))
# Mean + SD coverage per (pooled) sample
Methylation.coverage.6mA %>% summarise(across(.cols = everything(), .fns = list(Mean = mean, SD = sd)))
# Methylation rate per (pooled) sample
Methylation.rate.6mA <- as.data.frame(percMethylation(methylBase.obj = meth.6mA))
Methylation.rate.6mA.summary <- Methylation.rate.6mA %>% summarise(across(.cols = everything(), .fns = list(Mean = mean, SD = sd)))
# Statistical differences between samples
  # Transform data
Methylation.rate.6mA <- pivot_longer(Methylation.rate.6mA, cols = c("Bies S", "Bies N", "Blij S", "Blij N", "Bies SE", "Bies NE", "Bies Smax"))
kruskal.test(name ~ value, Methylation.rate.6mA)
