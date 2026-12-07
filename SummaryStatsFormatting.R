## R script 1: formatting summary statistics files into BED files
## utilize within the final project unix pipeline (see README)

# install necessary packages
# note: the following command should be run in a local R environment, but cannot be run in Cocalc (which already has tidyverse installed)
# install.packages("tidyverse")

# load necessary packages
library(tidyverse)

# set working directory to data folder
setwd("~/P00_Final_Project_Data")

# load in GWAS summary stats tables as tidy data
BD_stats_full <- read.table("bip2024_multianc_no23andMe", header = TRUE, sep = " ") %>% as_tibble()
SCZ_stats_full <- read.table("SCZ_summarystats_full.txt", header = TRUE, sep = "\t") %>% as_tibble()
MDD_stats_full <- read.table("MDD_summarystats_full.txt", header = TRUE, sep = "\t") %>% as_tibble()

# filter tables to only include SNPs with genome-wide-significant p-values (p < 5e-8) and order by ascending chromosome number
BD_SNPs_significant <- BD_stats_full %>% filter(P < 5e-8) %>% arrange(CHR)
SCZ_SNPs_significant <- SCZ_stats_full %>% filter(PVAL < 5e-8) %>% arrange(CHROM)
# note: the MDD table includes X chromosome data (where CHROM = 23), so this will also be filtered out
MDD_SNPs_significant <- MDD_stats_full %>% filter(PVAL < 5e-8) %>% arrange(CHROM) %>% filter(CHROM != 23)

# convert to bed file format
# note: SNP coordinates are 1-based, so the "start" column will be that coordinate-1 to be zero-based
BD_SNPs_bed <- BD_SNPs_significant %>% select(CHR, BP, SNP) %>% rename(chrom = CHR) %>% mutate(start = BP - 1) %>% rename(end = BP) %>% relocate(start, .before = end)
SCZ_SNPs_bed <- SCZ_SNPs_significant %>% select(CHROM, POS, ID) %>% rename(chrom = CHROM) %>% mutate(start = POS - 1) %>% rename(end = POS) %>% relocate(start, .before = end)
MDD_SNPs_bed <- MDD_SNPs_significant %>% select(CHROM, POS, ID) %>% rename(chrom = CHROM) %>% mutate(start = POS - 1) %>% rename(end = POS) %>% relocate(start, .before = end)

# write the bed files out to the working directory
write.table(BD_SNPs_bed, file = "BD_SNPs.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
write.table(SCZ_SNPs_bed, file = "SCZ_SNPs.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
write.table(MDD_SNPs_bed, file = "MDD_SNPs.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)

# output session info
sessionInfo()