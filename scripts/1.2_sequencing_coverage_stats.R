library(dplyr)
library(ggplot2)

#read in mapping/coverage stats
cov_stats<-read.csv("./data/ocelot_spec_qualimap_summary.csv", header = TRUE)

#clean SampleID
cov_stats<-cov_stats %>%
  mutate(INDV = gsub("-.*", "", Sample))

wild_origins<-read.delim("./data/inputs/wild_subset.txt", header = FALSE, sep = "\t") #read in wild_subset.txt
wild_origins<-wild_origins[,-1]
colnames(wild_origins) <- c("INDV", "pop")
wild_origins<-wild_origins %>%
  mutate(INDV = gsub("-.*", "", INDV))

cov_stats<-left_join(cov_stats, wild_origins, by = "INDV")

#remove zoo cats
cov_stats_wild<-cov_stats %>%
 filter(!is.na(pop))

#mean coverage 
mean(cov_stats_wild$mean_coverage)
#24.44294

#mean sequenced bases
mean(cov_stats_wild$sequenced_bases)
# 60303848833

#in Gb
mean(cov_stats_wild$sequenced_bases)/1e9
# 60.30385
