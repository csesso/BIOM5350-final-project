# BIOM5350-final-project
Final project code base for BIOM5350

## Pipeline Goal
Generate two graphs comparing the effect size of sentinel SNPs that are significant in both bipolar disorder and either schizophrenia or major depressive disorder.

## Repository Contents
README.md file containing full end-to-end Unix pipeline

Two commented R scripts to be used in the pipeline:
- SummaryStatsFormatting.R
  - Formats GWAS summary statistics files into BED files containing only genome-wide significant SNPs.
- EffectSizePlotMaking.R
  - Takes resulting BED files from bedtools intersect and filters them to only include sentinel SNPs, then creates plots comparing SNP effect sizes for each pair of disorders.

## Usage
In order to run this pipeline, you need a data folder containing eight items: the two R scripts in this repository and the six downloaded datasets listed in the Data Information section below.

**IMPORTANT**: The R scripts utilized in this pipeline currently set the working directory to ~/P00_Final_Project_Data in Cocalc. If the pipeline is run elsewhere, it is necessary to change the working directory in setwd() in both R scripts to the correct location, where all the data files are located and will be output.

Once this is all in place, run the following Unix commands end-to-end:
```
# move into data directory (change command depending on wd)
cd ~/P00_Final_Project_Data/
```
```
# unzip downloaded summary statistics files, keeping originals
gunzip -k bip2024_multianc_no23andMe.gz 
gunzip -k PGC3_SCZ_wave3.primary.autosome.public.v3.vcf.tsv.gz
gunzip -k pgc-mdd2025_no23andMe_div_v3-49-46-01.tsv.gz
```
```
# remove commented-out headers from summary statistics files as needed
grep -v '##' PGC3_SCZ_wave3.primary.autosome.public.v3.vcf.tsv >SCZ_summarystats_full.txt
grep -v '##' pgc-mdd2025_no23andMe_div_v3-49-46-01.tsv | awk ' {sub(/#CHROM/, "CHROM"); print} ' >MDD_summarystats_full.txt
```
```
# run R script to filter and format these into BED files
# IMPORTANT: this took about four minutes to run on Cocalc when I tested it due to imported file size
Rscript SummaryStatsFormatting.R
```
```
# run bedtools intersect to find overlapping significant SNPs, outputting number of overlaps then saving as a new BED file
bedtools intersect -a BD_SNPs.bed -b SCZ_SNPs.bed | wc -l
bedtools intersect -a BD_SNPs.bed -b SCZ_SNPs.bed >BD_SCZ_intersect.bed
bedtools intersect -a BD_SNPs.bed -b MDD_SNPs.bed | wc -l
bedtools intersect -a BD_SNPs.bed -b MDD_SNPs.bed >BD_MDD_intersect.bed
```
```
# run R script to filter and format these into plots comparing SNP effect size
# IMPORTANT: this also took about four minutes to run on Cocalc
Rscript EffectSizePlotMaking.R
```
The expected output for the pipeline is two effect size plots saved as .png files to the working directory (BD_SCZ_plot.png and BD_MDD_plot.png) which should match the plots pasted in the write-up. They will also be jointly saved in Rplots.pdf.

## Data Information
All supplementary data came from publicly-available download links from publications on PubMed, and summary statistics were downloaded from the [Psychiatric Genetics Consortium](https://pgc.unc.edu/for-researchers/download-results/). Specific files are listed below:

Bipolar disorder GWAS (doi:10.1038/s41586-024-08468-9)
- Downloaded Supplementary Tables (NIHMS2084063-supplement-Supplementary_Tables.xlsx), utilized sheet S12.
- File downloaded from PGC was bip2024_multianc_no23andMe.gz

Schizophrenia GWAS (doi:10.1038/s41586-022-04434-5)
- Downloaded Supplementary Table S1 (NIHMS1824605-supplement-Table_S1.xls)
- File downloaded from PGC was PGC3_SCZ_wave3.primary.autosome.public.v3.vcf.tsv.gz

Major depressive disorder GWAS (doi:10.1016/j.cell.2024.12.002)
- Downloaded Supplementary Table S2 (NIHMS2048064-supplement-5.xlsx), utilized sheet B (All Results DIV).
- File downloaded from PGC was pgc-mdd2025_no23andMe_div_v3-49-46-01.tsv.gz

These data are all currently located in the ~/P00_Final_Project_Data/ folder on Cocalc.

NOTE: As I was working on Mac, I could not use wget for these files, and when I tried to use curl, the files would appear to download but would be unopenable, so all of the files were downloaded manually.

## Author
Claudia Sesso

Last edited: 12/7/2026

