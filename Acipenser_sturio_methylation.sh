# This file describes methylation calling from metagenomics native ONT eDNA sequencing
# Programs/packages and versions:
# pip
# pod5
# samtools version 1.17
# dorado 0.7.0
# The expected input is raw .pod5 files

# Try to obtain methylation (patterns) for all Acipenser sturio reads.
# Methylation needs to be called on .pod5 files, so first we need to extract all A. sturio reads from the .pod5 files
# All A. sturio reads are already present in a .RData file (filtered on > 98.999 PI, Coverage > 0.8, Query.length > 149)
Native_eDNA_Sturgeon_Sequencedataset_nt_euk_A_sturio.RData
# Load the .Rdata in Rstudio, then export as .txt
Native_eDNA_Sturgeon_Sequencedataset_nt_euk_A_sturio_QC.txt

# We can use the pod5 filter function to obtain just the pod5 files that are classified as (potentially) A. sturio
# Obtain ReadIDs from local A. sturio blast and cut the "_barcodeXX" from each line
cat Native_eDNA_Sturgeon_Sequencedataset_nt_euk_A_sturio_QC.txt | awk '{print $1}' | uniq | cut -d_ -f1 > Native_eDNA_Sturgeon_Sequencedataset_nt_euk_A_sturio_QC_ReadIDS.txt
# Extract these IDs from the various .pod5 files
pod5 filter /RAW_DATA/pod5/*.pod5 --output Acipenser_sturio_QC.pod5 --ids Native_eDNA_Sturgeon_Sequencedataset_nt_euk_A_sturio_QC_ReadIDS.txt --missing-ok

# All reads mapped to Acipenser sturio are in a seperate .pod 5 file: Acipenser_sturio_QC.pod5
# Call methylation on this .pod5 and demux
cd /dorado/dorado_0.7.0/bin/
# 5mC_5hmC
./dorado basecaller dna_r10.4.1_e8.2_400bps_sup@v4.3.0 Acipenser_sturio_QC.pod5 --modified-bases-models dna_r10.4.1_e8.2_400bps_sup@v4.3.0_5mC_5hmC@v1 --kit-name SQK-NBD114-24 --min-qscore 10  > Acipenser_sturio_5mC_5hmC.bam
mkdir Demux_5mC_5hmC
./dorado demux Acipenser_sturio_5mC_5hmC.bam --kit-name SQK-NBD114-24 --barcode-both-ends --output-dir Demux_5mC_5hmC
# 5mCG_5hmCG
./dorado basecaller dna_r10.4.1_e8.2_400bps_sup@v4.3.0 Acipenser_sturio_QC.pod5 --modified-bases-models dna_r10.4.1_e8.2_400bps_sup@v4.3.0_5mCG_5hmCG@v1 --kit-name SQK-NBD114-24  --min-qscore 10 > Acipenser_sturio_5mCG_5hmCG.bam
mkdir Demux_5mCG_5hmCG
./dorado demux Acipenser_sturio_5mCG_5hmCG.bam --kit-name SQK-NBD114-24 --barcode-both-ends --output-dir Demux_5mCG_5hmCG
# 6mA
./dorado basecaller dna_r10.4.1_e8.2_400bps_sup@v4.3.0 Acipenser_sturio_QC.pod5 --modified-bases-models dna_r10.4.1_e8.2_400bps_sup@v4.3.0_6mA@v2 --kit-name SQK-NBD114-24  --min-qscore 10 > Acipenser_sturio_6mA.bam
mkdir Demux_6mA
./dorado demux Acipenser_sturio_6mA.bam --kit-name SQK-NBD114-24 --barcode-both-ends --output-dir Demux_6mA

# Map Acipenser sturio reads to publicly available 18S gene: AY544133
# 5mC/5hmC
./dorado aligner Acipenser_sturio_18S_AY544133.fasta Acipenser_sturio_5mC_5hmC.bam > Acipenser_sturio_5mC_5hmC_Aligned_AY544133.bam
# Select only primary mappings
samtools view -b -h -F 0x900 Acipenser_sturio_5mC_5hmC_Aligned_AY544133.bam > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_filtered.bam
samtools sort Acipenser_sturio_5mC_5hmC_Aligned_AY544133_filtered.bam > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted.bam
samtools index Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted.bam
# 5mCG/5hmCG
./dorado aligner Acipenser_sturio_18S_AY544133.fasta Acipenser_sturio_5mCG_5hmCG.bam > Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133.bam
samtools view -b -h -F 0x900 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133.bam > Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_filtered.bam
samtools sort Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_filtered.bam > Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted.bam
samtools index Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted.bam
# 6mA
./dorado aligner Acipenser_sturio_18S_AY544133.fasta Acipenser_sturio_6mA.bam > Acipenser_sturio_6mA_Aligned_AY544133.bam
samtools view -b -h -F 0x900 Acipenser_sturio_6mA_Aligned_AY544133.bam > Acipenser_sturio_6mA_Aligned_AY544133_filtered.bam
samtools sort Acipenser_sturio_6mA_Aligned_AY544133_filtered.bam > Acipenser_sturio_6mA_Aligned_AY544133_sorted.bam
samtools index Acipenser_sturio_6mA_Aligned_AY544133_sorted.bam

# Split .bam files for each barcode (tag == BC)
# 5mC_5hmC
mkdir Demux_5mC_5hmC_Aligned_AY544133
cd Demux_5mC_5hmC_Aligned_AY544133
samtools split -d BC -u Demux_5mC_5hmC_Aligned_AY544133/no_tag.bam Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted.bam
# 5mCG_5mhCG
mkdir Demux_5mCG_5hmCG_Aligned_AY544133
cd Demux_5mCG_5hmCG_Aligned_AY544133
samtools split -d BC -u Demux_5mCG_5hmCG_Aligned_AY544133/no_tag.bam Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted.bam
# 6mA
mkdir Demux_6mA_Aligned_AY544133
cd Demux_6mA_Aligned_AY544133
samtools split -d BC -u Demux_6mA_Aligned_AY544133/no_tag.bam Acipenser_sturio_6mA_Aligned_AY544133_sorted.bam

# Some barcodes have too little coverage, and it's best to pool biological replcates.
# Merge all biological replicates, map against 18S, then prepare for methylKit using modkit
# 5mCG_5mhCG
samtools merge -o Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_S.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode01.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode02.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode03.bam
samtools merge -o Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_N.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode04.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode05.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode06.bam
samtools merge -o Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_S.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode10.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode11.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode12.bam
samtools merge -o Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_N.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode13.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode14.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_SQK-NBD114-24_barcode15.bam

## Need index files for modkit
samtools index /Demux_5mCG_5hmCG_Aligned_AY544133/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_S.bam
samtools index /Demux_5mCG_5hmCG_Aligned_AY544133/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_N.bam
samtools index /Demux_5mCG_5hmCG_Aligned_AY544133/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_S.bam
samtools index /Demux_5mCG_5hmCG_Aligned_AY544133/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_N.bam

# Make .bed file
modkit pileup --cpg --ref Acipenser_sturio_18S_AY544133.fasta \
 --log-filepath /logfiles/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_S.txt \
 /Demux_5mCG_5hmCG_Aligned_AY544133/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_S.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_S.bed

modkit pileup --cpg --ref /Acipenser_sturio_18S_AY544133.fasta \
 --log-filepath /logfiles/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_N.txt \
 /Demux_5mCG_5hmCG_Aligned_AY544133/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_N.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_N.bed

modkit pileup --cpg --ref /Acipenser_sturio_18S_AY544133.fasta \
 --log-filepath /logfiles/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_S.txt \
 /Demux_5mCG_5hmCG_Aligned_AY544133/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_S.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_S.bed

modkit pileup --cpg --ref /Acipenser_sturio_18S_AY544133.fasta \
 --log-filepath /logfiles/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_N.txt \
 /Demux_5mCG_5hmCG_Aligned_AY544133/Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_N.bam \
 Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_N.bed

# Filter on methylated, not hypermethylated, minimum 60% coverage of that site, print fraction of unmodified bases and add tabs as seperators.
cat Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_S.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_S_filtered.txt

cat Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_N.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Bies_N_filtered.txt

cat Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_S.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_S_filtered.txt

cat Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_N.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mCG_5hmCG_Aligned_AY544133_sorted_Blij_N_filtered.txt

# Repeat the procedure done for 5mCG on 5mC and 6mA.
# Merge all biological replicates, map against 18S, then prepare for methylKit using modkit
cd /Demux_5mC_5hmC_Aligned_AY544133/
samtools merge -o Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_S.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode01.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode02.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode03.bam
samtools merge -o Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_N.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode04.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode05.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode06.bam
samtools merge -o Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_S.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode10.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode11.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode12.bam
samtools merge -o Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_N.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode13.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode14.bam \
 Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode15.bam

## Need index files for modkit
samtools index /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_S.bam
samtools index /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_N.bam
samtools index /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_S.bam
samtools index /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_N.bam

#5mC_5hmC
modkit pileup --ref Acipenser_sturio_18S_AY544133.fasta /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_S.bam  Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_S.bed
modkit pileup --ref Acipenser_sturio_18S_AY544133.fasta /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_N.bam Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_N.bed
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_S.bam Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_S.bed
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_N.bam Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_N.bed
# Filter on methylated, not hypermethylated, minimum 60% coverage of that site, print fraction of unmodified bases and add tabs as seperators.
cat Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_S.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_S_filtered.txt
cat Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_N.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Bies_N_filtered.txt
cat Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_S.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_S_filtered.txt
cat Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_N.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_Blij_N_filtered.txt

# Repeat for 6mA
# Merge all biological replicates, map against 18S, then prepare for methylKit using modkit
cd /Demux_6mA_Aligned_AY544133/
samtools merge -o Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_S.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode01.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode02.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode03.bam
samtools merge -o Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_N.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode04.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode05.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode06.bam
samtools merge -o Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_S.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode10.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode11.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode12.bam
samtools merge -o Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_N.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode13.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode14.bam \
 Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode15.bam

## Need index files for modkit
samtools index /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_S.bam
samtools index /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_N.bam
samtools index /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_S.bam
samtools index /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_N.bam

# 6mA
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_S.bam Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_S.bed
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_N.bam Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_N.bed
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_S.bam Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_S.bed
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_N.bam Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_N.bed

# Filter on methylated, not hypermethylated, minimum 60% coverage of that site, print fraction of unmodified bases and add tabs as seperators.
cat Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_S.bed \
 | awk -F " " '$4=="a" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_S_filtered.txt
cat Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_N.bed \
 | awk -F " " '$4=="a" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_6mA_Aligned_AY544133_sorted_Bies_N_filtered.txt
cat Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_S.bed \
 | awk -F " " '$4=="a" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_S_filtered.txt
cat Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_N.bed \
 | awk -F " " '$4=="a" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_6mA_Aligned_AY544133_sorted_Blij_N_filtered.txt

# Also need to index barcode07-barcode09 seperately, as they don't have any replicates (Bies SE, Bies NE, Bies Smax)
# 5mC + 6mA
samtools index /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode07.bam
samtools index /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode08.bam
samtools index /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode09.bam
samtools index /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode07.bam
samtools index /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode08.bam
samtools index /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode09.bam
# modkit 5mC
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode07.bam Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode07.bed
 modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode08.bam Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode08.bed
 modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_5mC_5hmC_Aligned_AY544133/Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_SQK-NBD114-24_barcode09.bam Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode09.bed
#6mA
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode07.bam Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode07.bed
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode08.bam Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode08.bed
modkit pileup --ref /Acipenser_sturio_18S_AY544133.fasta /Demux_6mA_Aligned_AY544133/Acipenser_sturio_6mA_Aligned_AY544133_sorted_SQK-NBD114-24_barcode09.bam Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode09.bed

# Prepare files for methylKit
cat Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode07.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode07_filtered.txt
cat Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode08.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode08_filtered.txt
cat Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode09.bed \
 | awk -F " " '$4=="m" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_5mC_5hmC_Aligned_AY544133_sorted_barcode09_filtered.txt
# 6mA
cat Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode07.bed \
 | awk -F " " '$4=="a" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode07_filtered.txt
cat Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode08.bed \
 | awk -F " " '$4=="a" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode08_filtered.txt
cat Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode09.bed \
 | awk -F " " '$4=="a" {print$0}' | awk -F " " '$10/($15+$10)>.599 {print}' | awk -F " " '{print$0" "'100'}' | awk -F " " '{a=$19-$11; print$0,a;}'| awk -F " " '{print$1"."$2"\t"$1"\t"$2"\t"$6"\t"$5"\t"$11"\t"$20}' \
 > Acipenser_sturio_6mA_Aligned_AY544133_sorted_barcode09_filtered.txt

# Continue with produced .txt files in R & Rstudio, file:
Acipenser_sturio_eDNA_methylation.R
