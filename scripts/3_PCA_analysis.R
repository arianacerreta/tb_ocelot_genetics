#PCA Analysis
##PCA on Wild individuals

##Original author: Tyler Bostwick
##Edits: Ariana Cerreta

#library
library(dplyr)
library(ggplot2)

#clean your environment
rm(list = ls())

##Set paths
PLINKpath<-"./path/Plink_files/WindowsPLINK" #update with the path to PLINK on your computer
BFILEpath<-"./data/processed/MAF_filtered/MAF05_filtered"
OUTPUTpath<-"./results/pca"

dir.create(OUTPUTpath)

###reading in data
system(paste0(PLINKpath,"/plink --bfile ", BFILEpath," --pca --chr-set 17 --out ", OUTPUTpath, "/pca_wild"))#run the pca code, specified the number of chromosomes

pca.data.wild <- read.table("./results/pca/pca_wild.eigenvec", header=FALSE) #load pca results from the eigenvec file
colnames(pca.data.wild)[2] <- "ID" #rename second column to allow for appending pop assignment later
eigenvalues <- read.table("./results/pca/pca_wild.eigenval", header=FALSE)$V1 #read in eigenvalues to calc variance

#calc variance
total_variance <- sum(eigenvalues)
pc1_variance <- round((eigenvalues[1] / total_variance) * 100, 2) #percent variance explained PC1
pc2_variance <- round((eigenvalues[2] / total_variance) * 100, 2) #percent variance explained PC2

#adding population information
wild_origins<-read.delim("./data/inputs/wild_subset.txt", header = FALSE, sep = "\t") #read in wild_subset.txt
wild_origins<-wild_origins[,-1]
colnames(wild_origins)<- c("ID", "Pop")
pca.data.wild.origins <- left_join(pca.data.wild, wild_origins, by = "ID") #append origin data to pca data
pca.data.wild.origins <- pca.data.wild.origins %>%
  mutate(ID = gsub("-.*", "", ID))

#plotting
wild_pca <- ggplot(pca.data.wild.origins, aes(x=V3,y=V4)) +  #plot with individual ID's and by origin
  geom_point(aes(shape = Pop, color = Pop), size = 2.5, alpha = 0.65) +
  geom_rect(data = subset(pca.data.wild.origins, ID %in% c("E35M", "LO01F")),
            aes(xmin = min(V3) - 0.03, xmax = max(V3) + 0.055,
                ymin = min(V4) - 0.03, ymax = max(V4) + 0.04),
            fill = NA, color = "black", linewidth = 0.75, linetype = "dashed") +
  xlim(c(-0.18, 0.325))+
  geom_text(data = subset(pca.data.wild.origins, ID %in% c("E32M")),  #in correct position
            aes(label=ID), vjust=0.6, hjust=-0.18, size=2.5, color = "#004166") + 
  geom_text(data = subset(pca.data.wild.origins, ID %in% c("E29M")), #in correct position
            aes(label=ID), vjust=0.7, hjust=1.15, size=2.5, color = "#004166")+
  geom_text(data = subset(pca.data.wild.origins, ID %in% c("LO03M")), #in correct position
            aes(label=ID), vjust=0.5, hjust=1.15, size=2.5, color = "#004166") + 
  geom_text(data = subset(pca.data.wild.origins, ID %in% c("OM331")), #in correct position
            aes(label=ID), vjust=0.65, hjust=1.1, size=2.5, color = "#004166") + 
  geom_text(data = subset(pca.data.wild.origins, ID %in% c("E35M")), #in correct position
            aes(label=ID), vjust=-0.5, hjust=-0.07, size=2.5, color = "#bc5300") + 
  geom_text(data = subset(pca.data.wild.origins, ID %in% c("LO01F")), #in correct position
            aes(label=ID), vjust=-0.5, hjust=-0.07, size=2.5, color = "#004166") + 
  scale_color_manual(name = "Population", labels = c("refuge"= "Refuge","ranch" = "Ranch"), values = c("refuge" = "#0072B2", "ranch" = "#D55E00")) + #palette colors from "Okabe-Ito" designed for color vision deficiencies
  scale_shape_manual(name = "Population", labels = c("refuge"= "Refuge","ranch" = "Ranch"), values = c("refuge" = 19, "ranch" = 17)) +
  labs(x = paste0("PC1 (", pc1_variance, "%)"),
       y = paste0("PC2 (", pc2_variance, "%)")) +
  theme_minimal() +
  theme(
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.position = c(0.98,0.98),
    legend.justification = c("right", "top"),
    legend.box.background = element_rect(color = "#e5e5e5", fill = "#f9f9f9", size = 0.5),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text = element_text(size = 10)
  )
wild_pca

ggsave("./figures/wild_pca_plot.pdf", dpi = 1200)
