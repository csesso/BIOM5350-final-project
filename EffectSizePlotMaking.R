## R script 2: filtering intersection files and plotting data
## utilize within the final project unix pipeline (see README)

# install necessary packages
# note: the following command should be run in a local R environment, but cannot be run in Cocalc (which already has tidyverse installed)
# install.packages("tidyverse")

# Load necessary packages
library(tidyverse)
library(readxl)
library(ggplot2)

# set working directory to data folder
setwd("~/P00_Final_Project_Data")

## data importing

# load in GWAS summary stats tables as tidy data again for filtering
BD_stats_full <- read.table("bip2024_multianc_no23andMe", header = TRUE, sep = " ") %>% as_tibble()
SCZ_stats_full <- read.table("SCZ_summarystats_full.txt", header = TRUE, sep = "\t") %>% as_tibble()
MDD_stats_full <- read.table("MDD_summarystats_full.txt", header = TRUE, sep = "\t") %>% as_tibble()

# import the Unix-generated bedtools intersect files, add column names
BD_SCZ_intersect <- read.table("BD_SCZ_intersect.bed", header = FALSE, sep = "\t") %>% rename(CHR = V1, start = V2, end = V3, SNP = V4)
BD_MDD_intersect <- read.table("BD_MDD_intersect.bed", header = FALSE, sep = "\t") %>% rename(CHR = V1, start = V2, end = V3, SNP = V4)

# import the sentinel SNP lists from their respective GWAS supplementary files
BD_lead_SNPs <- read_excel("NIHMS2084063-supplement-Supplementary_Tables.xlsx", sheet = 13, skip = 20, col_names = TRUE)
# note: the SCZ table needs further filtering since it includes SNPs with p < 1e-6
SCZ_lead_SNPs <- read_excel("NIHMS1824605-supplement-Table_S1.xls", col_names = TRUE) %>% filter(P < 5e-8)
MDD_lead_SNPs <- read_excel("NIHMS2048064-supplement-5.xlsx", sheet = 3, skip = 1, col_names = TRUE)

## filtering and plot-making for BD/SCZ intersect

# filter BD/SCZ intersect file to include only SNPs present in each condition's sentinel SNP list
BD_lead_SNPs_SCZintersect <- inner_join(BD_lead_SNPs, BD_SCZ_intersect, by = "SNP")
SCZ_lead_SNPs_BDintersect <- inner_join(SCZ_lead_SNPs, BD_SCZ_intersect, by = "SNP")

# combine into one list of lead SNPs that are significant in both disorders
BD_SCZ_leadSNPs <- full_join(BD_lead_SNPs_SCZintersect, SCZ_lead_SNPs_BDintersect, by = "SNP")

# join this lead SNP list with summary stats tables to include beta values for each SNP in each disorder
# note 1: we need to rename some columns from the SCZ table for consistency
SCZ_stats_full <- rename(SCZ_stats_full, SNP = ID, SCZ_BETA = BETA)
# note 2: BD summary stats have an odds ratio (OR) instead of a beta value, so we need to take the ln of that column
BD_SCZ_leadSNP_summary <- BD_stats_full %>% mutate(BD_BETA = log(OR)) %>% right_join(BD_SCZ_leadSNPs, by = "SNP") %>% inner_join(SCZ_stats_full, by = "SNP")

# calculate linear regression between SCZ and BD beta values, save R squared and P-values
BD_SCZ_lm <- lm(SCZ_BETA ~ BD_BETA, data = BD_SCZ_leadSNP_summary) %>% summary()
BD_SCZ_r2 <- signif(BD_SCZ_lm$r.squared, 3)
BD_SCZ_p <- signif(BD_SCZ_lm$coefficients[2,4], 3)
# plot the SCZ vs. BD beta values of shared sentinel SNPs on an XY plot, including and labeling a regression line
BD_SCZ_plot <- BD_SCZ_leadSNP_summary %>% 
  ggplot(aes(x = BD_BETA, y = SCZ_BETA)) + 
  geom_point(aes(color = SNP)) + 
  geom_smooth(method = "lm", se = FALSE, color = "BLACK") + 
  labs(x = "BD beta value", y = "SCZ beta value", title = "Effect sizes of significant sentinel SNPs in both BD and SCZ") + 
  annotate("text", x = 0.02, y = -0.02, label = paste("R2 =", BD_SCZ_r2, sep = " ")) +
  annotate("text", x = 0.02, y = -0.03, label = paste("p = ", BD_SCZ_p, sep = " ")) +
  theme_minimal()
BD_SCZ_plot
ggsave("BD_SCZ_plot.png", plot = BD_SCZ_plot)

## filtering/plot-making for BD/MDD intersect

# filter BD/MDD intersect file to include only SNPs present in each condition's sentinel SNP list
BD_lead_SNPs_MDDintersect <- inner_join(BD_lead_SNPs, BD_MDD_intersect, by = "SNP")
MDD_lead_SNPs_BDintersect <- inner_join(MDD_lead_SNPs, BD_MDD_intersect, by = "SNP")

# combine into one list of lead SNPs that are significant in both disorders
BD_MDD_leadSNPs <- full_join(BD_lead_SNPs_MDDintersect, MDD_lead_SNPs_BDintersect, by = "SNP")

# add beta columns to this table from summary stats
# note: need to rename some columns from the MDD table for consistency
MDD_stats_full <- rename(MDD_stats_full, SNP = ID, MDD_BETA = BETA)
BD_MDD_leadSNP_summary <- BD_stats_full %>% mutate(BD_BETA = log(OR)) %>% right_join(BD_MDD_leadSNPs, by = "SNP") %>% inner_join(MDD_stats_full, by = "SNP")

# linear regression analysis of MDD vs. BD
BD_MDD_lm <- lm(MDD_BETA ~ BD_BETA, data = BD_MDD_leadSNP_summary) %>% summary()
BD_MDD_r2 <- signif(BD_MDD_lm$r.squared, 3)
BD_MDD_p <- signif(BD_MDD_lm$coefficients[2,4], 3)
# creating XY plot of MDD vs. BD effect size
BD_MDD_plot <- BD_MDD_leadSNP_summary %>% 
  ggplot(aes(x = BD_BETA, y = MDD_BETA)) + 
  geom_point(aes(color = SNP)) + 
  geom_smooth(method = "lm", se = FALSE, color = "BLACK") + 
  labs(x = "BD beta value", y = "MDD beta value", title = "Effect sizes of significant sentinel SNPs in both BD and MDD") + 
  annotate("text", x = -0.02, y = 0.005, label = paste("R2 =", BD_MDD_r2, sep = " ")) +
  annotate("text", x = -0.02, y = 0.003, label = paste("p = ", BD_MDD_p, sep = " ")) +
  theme_minimal()
BD_MDD_plot
ggsave("BD_MDD_plot.png", plot = BD_MDD_plot)

# output session info
sessionInfo()