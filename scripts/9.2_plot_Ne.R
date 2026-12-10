library(dplyr)
library(ggplot2)
library(tidyr)
library(cowplot)

###plotting Ne
setwd("./results/current_Ne/")

###compare maf
#Since GONE2 uses only polymorphic loci, pre-filtered with --mac 1 in plink
no_maf<-read.delim("./gone2_update_r1_1_x_E_M0_standard_polymorphic_GONE2_mix_density.tsv")
# Number of markers in the input file: 609292
# Number of SNPs included in the analysis (only polymorphic and with less than 20% missing data):20000
maf01<-read.delim("./gone2_update_r1_1_x_E_M01_standard_polymorphic_GONE2_mix_density.tsv")
# Number of markers in the input file: 609292
# Number of SNPs included in the analysis (only polymorphic and with less than 20% missing data): 20000
maf05<-read.delim("./gone2_update_r1_1_x_E_M05_standard_polymorphic_GONE2_mix_density.tsv")
# Number of markers in the input file: 609292
# Number of SNPs included in the analysis (only polymorphic and with less than 20% missing data): 18628
no_maf_NT<-read.delim("./gone2_update_r1_1_x_E_M0_standard_polymorphic_GONE2_mix_Ne")
maf01_NT<-read.delim("./gone2_update_r1_1_x_E_M01_standard_polymorphic_GONE2_mix_Ne")
maf05_NT<-read.delim("./gone2_update_r1_1_x_E_M05_standard_polymorphic_GONE2_mix_Ne")

no_maf_NT$maf<-rep(0, length(no_maf_NT$Generation))
maf01_NT$maf<-rep(0.01, length(maf01_NT$Generation))
maf05_NT$maf<-rep(0.05, length(maf05_NT$Generation))


compare_maf<-rbind(no_maf_NT,maf01_NT, maf05_NT)
gens<-compare_maf$Generation
years<-7*gens
compare_maf$years<-years
compare_maf$maf<-as.character(compare_maf$maf)

no_maf$maf<-rep(0, length(no_maf$Generation))
maf01$maf<-rep(0.01,length(maf01$Generation))
maf05$maf<-rep(0.05, length(maf05$Generation))

combo_density<-rbind(no_maf,maf01,maf05)
combo_density$maf<-as.character(combo_density$maf)

summary_density<-combo_density%>%
  group_by(maf, Generation)%>%
  summarize(
    Count = n(),
    mean = mean(Ne),
    sd= sd(Ne),
    median = median(Ne),
    max = max(Ne),
    min = min(Ne)
  )

summary_all<- left_join(summary_density, compare_maf, by = c("maf","Generation"))

ggplot(summary_all, aes(x = years, y = N_T, color = maf))+
  geom_ribbon(aes(x = years, ymax = N_T + sd, ymin = N_T -sd, fill = maf, color = maf), alpha = 0.3)+
  geom_step(linewidth = 1, alpha = 0.3)+
  labs(x= "Years Ago", y = expression(N[e]), fill = "MAF", color = "MAF")+
  scale_color_manual(values = c("hotpink","goldenrod1","deepskyblue"),
                     limits = c("0.05", "0.01", "0"))+
  scale_fill_manual(values = c("hotpink","goldenrod1","deepskyblue"),
                    limits = c("0.05", "0.01", "0"))+
  scale_y_continuous(expand = c(0,0), limits = c(-15,400))+
  scale_x_continuous(expand = c(0,0))+
  theme_bw()+
  theme(
        axis.text.x = element_text(size = 10, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.title.x = element_text(size = 11),
        axis.title.y = element_text(size = 11))

ggsave("../../figures/ne_for_maf.png", dpi = 1200) #change to .pdf for pdf; .png for png



#########################################
sample_years<-read.csv("../../data/inputs/sample_years.csv", header = TRUE)

summary(sample_years$collection_year, na.rm = TRUE)
#Min.    1st Qu.  Median    Mean  3rd Qu.    Max.    NA's 
# 2012    2018    2022    2021    2024      2025      1 

#use median year for plotting
only_no_maf<- summary_all%>%
  filter(maf == "0")
median_year<-median(sample_years$collection_year, na.rm = TRUE)

Ne<-ggplot(only_no_maf, aes(x = years, y = N_T))+
  annotate("rect",xmin = (median_year-1905), xmax = (median_year-1853), ymin = 0, ymax =400, fill = "gray70",  alpha = 0.4 )+
  annotate("rect",xmin = (median_year-1981), xmax = (median_year-1905), ymin = 0, ymax = 400, fill = "#faa19c",  alpha = 0.4 )+
  annotate("rect", xmin = (median_year-1492), xmax = 1050, ymin = 0, ymax = 400, fill = "gray70",  alpha = 0.4)+
  geom_ribbon(aes(x = years, ymax = N_T + sd, ymin = N_T -sd),  fill = "gray50")+
  geom_step(linewidth = 0.7, color = "black")+
  labs(x= "Years since 2022", y = expression(N[e]))+
  scale_y_continuous(expand = c(0,0), limits = c(-15,400))+
  scale_x_continuous(expand = c(0,0))+
  theme_minimal()+
  theme(
    axis.text.x = element_text(size = 10, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 11),
    axis.title.y = element_text(size = 11))

Ne_final<-ggdraw(Ne)+
  draw_label("Arkansas specimen collected", x = 0.2, y = 0.695, size = 9, color = "gray30", angle = 90)+
  draw_label("Limited detections", x = 0.145, y = 0.68, size = 9, color = "#ca4239", angle = 90)+
  #draw_label("1492 CE", x = 0.53, y = 0.58, size = 10, color = "gray30", angle = 90)+
  draw_label("Pre-Columbian era", x = 0.55, y = 0.43, size = 9, color = "gray30", angle= 90)


