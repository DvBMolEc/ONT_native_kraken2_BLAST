# This script describes the species identification of metagenomics native ONT sequencing data
# The expected input are raw .pod5 files
# Packages and versions:
# decona1.5
# samtools
# kraken2

## SUMMARY OF CONTENTS ##
# Sequenced metagenomics of eDNA collected in Biesbosch during sturgeon release and at Blijdorp from sturgeon tank
# This document describes all methods used to classify and identify metagenomic reads
# The TL:DR from 26-08-2025 is: download specieslist from Naturalis, obtain taxonomy uzing taxonomizr in R
# Find taxids of relevant (read: fish) species using ncbi-datasets
# Use taxids to download fish available genomes
# Don't forget to include non-Dutch species from Blijdorp. Look at metabarcoding to see which animals to include.
# Use kraken2 to find potential fish reads
# Use NCBI's nt_euk BLAST to classifiy to species

# General tips
# It is VERY important to obtain the actual species for the kraken2 reference
# Despite it broad detection range, sister species pick up significantly less reads
# To work efficiently, ONLY download genomes of species of interest. There is absolutely 0 need to include plants and funghi.

# SUP-basecall all data, adjust as needed
cd /dorado_0.7.0/bin/
./dorado basecaller dna_r10.4.1_e8.2_400bps_sup@v4.3.0 -r --kit-name SQK-NBD114-24 /input_folder/ --min-qscore 10 > data.bam
# Demux .bam file
./dorado demux data.bam --kit-name SQK-NBD114-24 --barcode-both-ends --output-dir /Demux

# Convert to fastq
cd /Demux
conda activate decona1.5
for file in /Demux/*.bam ; do
samtools bam2fq $file > ${file%%.*}.fastq
done

# Add barcode identifier to read ID
for i in {1..9} ; do
cat /Demux/SQK-NBD114-24_barcode0${i}.fastq | \
sed '1~4 s/$/_barcode0'${i}'/g' >> /Demux/Combined_barcodes.fastq
done
for i in {10..24} ; do
cat /Demux/SQK-NBD114-24_barcode${i}.fastq | \
sed '1~4 s/$/_barcode'${i}'/g' >> /Demux/Combined_barcodes.fastq
done

# As the ONT DCS was used to promote sequencing, this will be removed before any kraken2 or BLAST classification 
# Rename the ONT DCS strand .fasta to any accession number of your choice that will NOT be present in your sequenced sample. This makes it possible to easily remove the DCS.
# Download taxonomy, add Nanopore control strand to a new kraken2 library, then build database
k2 download-taxonomy --db Kraken2_DCS
kraken2-build --add-to-library ONT_Control_Strand.fasta --db Kraken2_DCS --no-masking
kraken2-build --build --db Kraken2_DCS

kraken2 --db Kraken2_DCS /Demux/Combined_barcodes.fastq --confidence 0.75 --report Kraken_DCS.report > Kraken_DCS_report.txt
# Write headers classified as DCS to new file
cat Kraken_DCS_report.txt | awk -F "\t" '$1 == "C" {print $2}' > K2_DCS_classified_headers.txt
# Remove sequences which matched to DCS
conda install -n DvB_kraken2 seqkit
seqkit grep -c -v -f /K2_DCS_classified_headers.txt /Demux/Combined_barcodes.fastq > /Demux/Combined_barcodes_DCS_omit.fastq
# Convert fastq to fasta
seqkit fq2fa Demux/Combined_barcodes_DCS_omit.fastq -o /Demux/Combined_barcodes_DCS_omit.fasta

# As we have sequenced eDNA related to Acipenser sturio, of which the genome is not publicly available, we will make a local kraken2 and BLAST database
#According to Blast (https://www.ncbi.nlm.nih.gov/books/NBK569841/) you can us a fsa file as database
makeblastdb -in Acipenser_sturio.dna.fa -title "Acipenser_sturio_Genome" -parse_seqids -dbtype nucl -max_file_sz 3GB -taxid 61674

# While it is possible to directly BLAST all (25 M) eDNA reads, it is probably quicker to make a kraken2 database first.
# Add the new genome to new Kraken2 database: Kraken2_Acipenser_sturio
kraken2-build --add-to-library Acipenser_sturio.dna.fa --db Kraken2_Acipenser_sturio

# Need to add an identifier to each sequence in, so the taxid and taxonomy is recognized
# We can add the identifier from the Acipenser sturio mitogenome: KP997216.1
sed 's/^>\(HiC_scaffold_[0-9]\+\)/>KP997216.1 | \1/' Acipenser_sturio.dna.fa > Acipenser_sturio_Genome_Updated_headers.fasta

# Add genome with updated headers to kraken2
kraken2-build --add-to-library Acipenser_sturio_Genome_Updated_headers.fasta --db Kraken2_20250416_Acipenser_sturio

# Copy taxonomy from another folder
rsync -avh /taxonomy /A_sturio_taxonomy/

# Build the actual database
kraken2-build --build --db Kraken2_20250416_Acipenser_sturio --threads 28

# Run Kraken 
kraken2 --db Kraken2_20250416_Acipenser_sturio /Demux/Combined_barcodes.fastq --threads 28 --confidence 0.25 --report K2_20250516_Acipenser_sturio.report > K2_20250516_Acipenser_sturio.txt

# Filter out all unclassified reads and output the headers
cat K2_20250516_Acipenser_sturio.txt | awk -F "\t" '$1 == "C" {print $2}' > /K2_Classified_headers_Acipenser_sturio.txt

# Find headers in .fastq file and extract all matching sequences 
cat /Demux/Combined_barcodes.fastq | \
    # Combine fastq and and Classified headers
    grep -f K2_Classified_headers_Acipenser_sturio.txt -A 1 | \
    # Tidy output
    sed 's/^@/>/' | grep -v "^--" > \
    K2_Unique_classified_headers_Acipenser_sturio.fasta

# BLAST classified headers
blastn -num_threads 28 -max_target_seqs 15 -max_hsps 5 -dust yes \
 -outfmt "6 qseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sseqid salltitles sallseqid" \
 -query K2_Unique_classified_headers_Acipenser_sturio.fasta \
 -db Acipenser_sturio.dna.fa \
 -out Blast_results_K2_Acipenser_sturio.txt

# Now, we can start with preparing our files for kraken2
# We will use a custom database that we will build later


# It would be best to rerun the data analysis, now including freshwater fish as well
# Obtain a .csv or .txt file containing all species of interest. One species per line
# Obtain taxids using ncbi's datasets
conda activate ncbi_datasets
datasets download taxonomy taxon \
 --inputfile Fish_Speciesnames.txt \
 --api-key XXX
# taxids of 240 fish are downloaded in taxonomy_summary.tsv
# Tidy file to use as inputstring for datasets download
cut -f2 taxonomy_summary.tsv | tail -n +2 > Naturalis_Fish_taxids.txt
datasets download genome taxon --inputfile Naturalis_Fish_taxids.txt \
 --reference --api-key XXX --filename Genomes_NCBI.zip
# Unzip 
unzip Fish_Genomes_NCBI.zip

# Add fish genomes to new  kraken2 database
for file in /Naturalis_Fish_Genomes_NCBI/data/*/*.fna
do
    kraken2-build --add-to-library $file --db Fish_kraken2
done

# Next to all the full genomes, it would be to good known mitogenomes as well.
# This does not seem possible through ncbi datasets, so manually download Actinopterygii and Elasmobranchii mitogenomes from https://www.ncbi.nlm.nih.gov/datasets/organelle/?taxon=2759&type=Mitochondrion
kraken2-build --add-to-library NCBI_Mitogenomes_Actinopterygii_Elasmobranchii_20250822/ncbi_dataset/data/genome.fna --db Fish_kraken2 --threads 28

# We should also add a human genome. Not only to just classify, but also to make it easier to discard these reads later on.
datasets download genome taxon human --reference --filename Human_genome.zip
unzip Human_genome.zip
# Add to kraken2 reference database
kraken2-build --add-to-library Human_genome/ncbi_dataset/data/GCF_000001405.40/GCF_000001405.40_GRCh38.p14_genomic.fna --db Fish_kraken2 --threads 28

# Copy taxonomy 
rsync -avh /taxonomy Fish_kraken2/

# Build the kraken2 database
kraken2-build --build --db Fish_kraken2 --threads 28

# Run kraken on fasta file(s)
kraken2 --db Fish_kraken2 /Demux/Combined_barcodes_DCS_omit.fasta --confidence 0.25 --report Fish_kraken2.report > Fish_kraken2_report.txt

# Extract Read IDs from Classified kraken2 reads
cat Fish_kraken2_report.txt | awk -F "\t" '$1 == "C" {print $2}' > Fish_kraken2_report_headers.txt
# Find headers of classified reads in .fastq file and extract all matching sequences 
cat /Demux/Combined_barcodes_DCS_omit.fasta | grep -f Fish_kraken2_report_headers.txt -A 1 > Fish_kraken2_report_headers.fasta
# Make the .fasta an actual .fasta file
cat Fish_kraken2_report_headers.fasta | sed 's/^@/>/' > Fish_kraken2_report_headers_1.fasta
cat Fish_kraken2_report_headers_1.fasta | grep -v "^--" > Fish_kraken2_report_headers_2.fasta

#Run blast on nt_euk
blastn -num_threads 28 -max_target_seqs 15 -max_hsps 5 -dust yes \
 -outfmt "6 qseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sseqid salltitles sallseqid" \
 -query Fish_kraken2_report_headers_2.fasta \
 -db /Blast_DB_euk_20250822/nt_euk \
 -out Fish_BLAST_nt_euk.txt

# Merge the two BLAST outputs (nt_euk + local A. sturio) to get best hit for each read.
# Done in R: Blast_script_NTdatabase_and_Acipenser_sturio_20250520_Tidy.r


