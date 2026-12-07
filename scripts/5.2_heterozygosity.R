####heterozygosity####
#Autosomal heterozygosity ####
#Autosomal heterozygosity = number of heterozygous loci/all called loci
#use standard 1,570,988 SNPs

#libraries
library(dplyr)
library(plinkQC)

##update with your path to PLINK and PLINK2
PLINKpath<-"path/Plink_files/WindowsPLINK"

#clean your environment
rm(list=setdiff(ls(),c("wild_pca","kinship_plot"))) 

#create directory
dir.create("./results/diversity/het")
#autosomal heterozygosity: each population separately ####
#ranch: all individuals
system(paste0(PLINKpath, "/plink --bfile ./data/processed/standard/standard --chr-set 17 --keep-allele-order --keep ./data/inputs/ranch_subset_vcftools.txt --het --out ./results/diversity/het/standard_ranch_allindiv"))
#Total genotyping rate in remaining samples is 0.935272.
#1570988 variants and 23 samples pass filters and QC.
#--het: 578127 variants scanned, report written to
#./results/diversity/het/standard_ranch_allindiv.het

#refuge: all individuals
system(paste0(PLINKpath, "/plink --bfile ./data/processed/standard/standard --chr-set 17 --keep-allele-order --remove ./data/inputs/ranch_subset_vcftools.txt --het --out ./results/diversity/het/standard_refuge_allindiv"))
#Total genotyping rate in remaining samples is 0.932258.
#1570988 variants and 21 samples pass filters and QC.
#--het: 573325 variants scanned, report written to
#./results/diversity/het/standard_refuge_allindiv.het

#filter for relatedness ####
relatedness<-read.csv("./results/kinship/wild_pairwise_kinship_manu.csv")
#reformat for function
relate<-relatedness%>%
  select(KINSHIP,IID1,IID2)

#read in pop ID information
wild_origins<-read.delim("./data/inputs/wild_subset.txt", header = FALSE, sep = "\t") #read in wild_subset.txt
wild_origins<-wild_origins[,-1]
colnames(wild_origins) <- c("INDV", "pop")
wild_origins_simple<-wild_origins%>%
  mutate(INDV = gsub("-.*", "", INDV))

relate<-left_join(relate,wild_origins_simple, by = c("IID1" = "INDV"))%>%
  dplyr::rename(pop1 = pop)

relate<-left_join(relate,wild_origins_simple, by = c("IID2" = "INDV"))%>%
  dplyr::rename(pop2 = pop)

relate_ranch<-relate %>%
  filter(pop1 == "ranch", pop2 =="ranch")

relate_refuge<-relate %>%
  filter(pop1 == "refuge", pop2 == "refuge")

relate_results_ranch<-relatednessFilter(relate_ranch, relatednessTh = 0.177, #Relationship bins based on the KING-robust estimator were defined as >0.177 for 1st-degree (i.e., parent-offspring, full-sibling), 0.0884 - 0.177 for 2nd-degree (i.e., grandparent-offspring, half-sibling), 0.0442-0.0884 for 3rd degree (1st cousins), and <0.0442 for unrelated (Manichaikul et al. 2010)
                                        relatednessIID1 = "IID1",
                                        relatednessIID2 = "IID2",
                                        relatednessRelatedness = "KINSHIP",
                                        verbose = TRUE)

relate_results_refuge<-relatednessFilter(relate_refuge, relatednessTh = 0.177,
                                         relatednessIID1 = "IID1",
                                         relatednessIID2 = "IID2",
                                         relatednessRelatedness = "KINSHIP",
                                         verbose = TRUE)

censor_list<-c(relate_results_refuge$failIDs[,1], relate_results_ranch$failIDs[,1])

#new filter files to remove
censor_refuge_cats<-relate_results_refuge$failIDs[,1]
censor_ranch_cats<-relate_results_ranch$failIDs[,1]

#read in original .txt reference
reference_forkeep<-read.delim("./data/inputs/wild_subset.txt", header = FALSE, sep = "\t") #read in wild_subset.txt
colnames(reference_forkeep)<-c("FID", "IID", "POP")

reference_forkeep<-reference_forkeep %>%
  mutate(INDV = gsub("-.*", "", IID)) #add for pop join

reference_ranch_norelatives<-reference_forkeep %>%
  filter(POP == "ranch")%>% #only ranch
  filter(!INDV %in% censor_ranch_cats) #filter out censored ranch cats

reference_ranch_norelatives<-reference_ranch_norelatives %>%
  select(FID, IID, POP) #keep only what PLINK wants in file

write.table(reference_ranch_norelatives, "./results/diversity/het/ranch_norel.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)

reference_refuge_norelatives<-reference_forkeep%>%
  filter(POP == "refuge")%>% #only refuge
  filter(!INDV %in% censor_refuge_cats) #filter out censored refuge cats

reference_refuge_norelatives<-reference_refuge_norelatives %>%
  select(FID, IID, POP) #keep only what PLINK wants in file

write.table(reference_refuge_norelatives, "./results/diversity/het/refuge_norel.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)
#autosomal heterozygosity: remove related individuals ####
#ranch: no 1st degree relatives
system(paste0(PLINKpath, "/plink --bfile ./data/processed/standard/standard --chr-set 17 --keep-allele-order --keep ./results/diversity/het/ranch_norel.txt --het --out ./results/diversity/het/standard_ranch_norel"))
#Total genotyping rate in remaining samples is 0.939669.
#1570988 variants and 15 samples pass filters and QC.
#--het: 567607 variants scanned, report written to
#./results/diversity/het/standard_ranch_norel.het

#refuge: no 1st degree relatives
system(paste0(PLINKpath, "/plink --bfile ./data/processed/standard/standard --chr-set 17 --keep-allele-order --keep ./results/diversity/het/refuge_norel.txt --het --out ./results/diversity/het/standard_refuge_norel"))
#Total genotyping rate in remaining samples is 0.940955.
#1570988 variants and 12 samples pass filters and QC.
#--het: 567723 variants scanned, report written to
#./results/diversity/het/standard_refuge_norel.het

#SNP heterozygosity: each population separately ####
# use common loci dataset (542,160 SNPs)

#ranch: all individuals
system(paste0(PLINKpath, "/plink --bfile ./data/processed/common_loci/common_loci --chr-set 17 --keep-allele-order --keep ./data/inputs/ranch_subset_vcftools.txt --het --out ./results/diversity/het/common_loci_ranch_allindiv"))
#Total genotyping rate in remaining samples is 0.936219.
#542160 variants and 23 samples pass filters and QC.
#--het: 542160 variants scanned, report written to
#./results/diversity/het/common_loci_ranch_allindiv.het

#refuge: all individuals
system(paste0(PLINKpath, "/plink --bfile ./data/processed/common_loci/common_loci --chr-set 17 --keep-allele-order --remove ./data/inputs/ranch_subset_vcftools.txt --het --out ./results/diversity/het/common_loci_refuge_allindiv"))
#Total genotyping rate in remaining samples is 0.932506.
#542160 variants and 21 samples pass filters and QC.
#--het: 542160 variants scanned, report written to
#./results/diversity/het/common_loci_refuge_allindiv.het

#ranch: no 1st degree relatives
system(paste0(PLINKpath, "/plink --bfile ./data/processed/common_loci/common_loci --chr-set 17 --keep-allele-order --keep ./results/diversity/het/ranch_norel.txt --het --out ./results/diversity/het/common_loci_ranch_norel"))
#Total genotyping rate in remaining samples is 0.940197.
#542160 variants and 15 samples pass filters and QC.
#--het: 537635 variants scanned, report written to
#./results/diversity/het/common_loci_ranch_norel.het
system(paste0(PLINKpath, "/plink --bfile ./data/processed/common_loci/common_loci --chr-set 17 --keep-allele-order --keep ./results/diversity/het/refuge_norel.txt --het --out ./results/diversity/het/common_loci_refuge_norel"))
#Total genotyping rate in remaining samples is 0.941291.
#542160 variants and 12 samples pass filters and QC.
#--het: 539801 variants scanned, report written to
#./results/diversity/het/common_loci_refuge_norel.het 

#calculation
missing_stand<-read.table("./data/processed/standard/standard.imiss", header = TRUE)

#read in all het files (4 autosomal; 4 SNP)
  #autosomal estimates from standard
stand.het.refuge.allindiv<-read.table("./results/diversity/het/standard_refuge_allindiv.het", header = TRUE)
stand.het.ranch.allindiv<-read.table("./results/diversity/het/standard_ranch_allindiv.het", header = TRUE)
stand.het.refuge.norel<-read.table("./results/diversity/het/standard_refuge_norel.het", header = TRUE)
stand.het.ranch.norel<-read.table("./results/diversity/het/standard_ranch_norel.het", header = TRUE)
  #SNP estimates from common loci
common.het.refuge.allindiv<-read.table("./results/diversity/het/common_loci_refuge_allindiv.het", header = TRUE)
common.het.ranch.allindiv<-read.table("./results/diversity/het/common_loci_ranch_allindiv.het", header = TRUE)
common.het.refuge.norel<-read.table("./results/diversity/het/common_loci_refuge_norel.het", header = TRUE)
common.het.ranch.norel<-read.table("./results/diversity/het/common_loci_ranch_norel.het", header = TRUE)

#add columns and rbind into long format
stand.het.refuge.allindiv$filter<- rep("standard", length(stand.het.refuge.allindiv$IID))
stand.het.refuge.allindiv$rel<- rep(TRUE, length(stand.het.refuge.allindiv$IID)) #relatives TRUE = includes relatives; FALSE = no relatives
stand.het.refuge.allindiv$pop<-rep("refuge", length(stand.het.refuge.allindiv$IID))

stand.het.ranch.allindiv$filter<- rep("standard", length(stand.het.ranch.allindiv$IID))
stand.het.ranch.allindiv$rel<- rep(TRUE, length(stand.het.ranch.allindiv$IID))
stand.het.ranch.allindiv$pop<-rep("ranch", length(stand.het.ranch.allindiv$IID))

stand.het.refuge.norel$filter<- rep("standard", length(stand.het.refuge.norel$IID))
stand.het.refuge.norel$rel<- rep(FALSE, length(stand.het.refuge.norel$IID)) #relatives TRUE = includes relatives; FALSE = no relatives
stand.het.refuge.norel$pop<-rep("refuge", length(stand.het.refuge.norel$IID))

stand.het.ranch.norel$filter<- rep("standard", length(stand.het.ranch.norel$IID))
stand.het.ranch.norel$rel<- rep(FALSE, length(stand.het.ranch.norel$IID))
stand.het.ranch.norel$pop<-rep("ranch", length(stand.het.ranch.norel$IID))

common.het.refuge.allindiv$filter<- rep("common", length(common.het.refuge.allindiv$IID))
common.het.refuge.allindiv$rel<- rep(TRUE, length(common.het.refuge.allindiv$IID)) #relatives TRUE = includes relatives; FALSE = no relatives
common.het.refuge.allindiv$pop<-rep("refuge", length(common.het.refuge.allindiv$IID))

common.het.ranch.allindiv$filter<- rep("common", length(common.het.ranch.allindiv$IID))
common.het.ranch.allindiv$rel<- rep(TRUE, length(common.het.ranch.allindiv$IID))
common.het.ranch.allindiv$pop<-rep("ranch", length(common.het.ranch.allindiv$IID))

common.het.refuge.norel$filter<- rep("common", length(common.het.refuge.norel$IID))
common.het.refuge.norel$rel<- rep(FALSE, length(common.het.refuge.norel$IID)) #relatives TRUE = includes relatives; FALSE = no relatives
common.het.refuge.norel$pop<-rep("refuge", length(common.het.refuge.norel$IID))

common.het.ranch.norel$filter<- rep("common", length(common.het.ranch.norel$IID))
common.het.ranch.norel$rel<- rep(FALSE, length(common.het.ranch.norel$IID))
common.het.ranch.norel$pop<-rep("ranch", length(common.het.ranch.norel$IID))

all_stand<-rbind(stand.het.refuge.allindiv, stand.het.refuge.norel,
           stand.het.ranch.allindiv, stand.het.ranch.norel)

all_common<-rbind(common.het.refuge.allindiv, common.het.refuge.norel,
           common.het.ranch.allindiv, common.het.ranch.norel)

missing_stand<-missing_stand %>%
  mutate(INDV = IID)

all_stand<- left_join(all_stand, missing_stand, by = "IID") #need info on all loci called (monomorphic and polymorphic)


all_stand$called_sites<-all_stand$N_GENO - all_stand$N_MISS #all called sites poly and monomorphic
#autosomal het (i.e. inlcude invariant sites)  
all_stand$O_het_auto <- (all_stand$N.NM. - all_stand$O.HOM.) / all_stand$called_sites #O.HET/called_sites
all_stand$O_hom_auto <- all_stand$O.HOM. / all_stand$called_sites #O.HOM/called_sites
all_stand$E_hom_auto <- all_stand$E.HOM. / all_stand$called_sites #E.HOM/called_sites
all_stand$E_het_auto <- (all_stand$N.NM. - all_stand$E.HOM.) / all_stand$called_sites #E.HET/called_sites

#for comparison with ROH; include all individuals rel = TRUE
standard_auto_het_runsep<-all_stand %>%
  filter(rel == TRUE)
write.csv(standard_auto_het_runsep, "./results/diversity/het/standard_auto_het_runsep.csv")

#summary
all_stand_auto_het <- all_stand %>%
  group_by(rel, pop) %>%
  summarise(Count = n(),
            AvgHo_auto = mean(O_het_auto, na.rm = TRUE),
            StdDev_Ho_auto = sd(O_het_auto, na.rm = TRUE),
            StdError_Ho_auto = (sd(O_het_auto, na.rm = TRUE)/sqrt(n())),
            AvgHe_auto = mean(E_het_auto, na.rm = TRUE),
            StdDev_He_auto = sd(E_het_auto, na.rm = TRUE),
            StdError_He_auto = (sd(E_het_auto, na.rm = TRUE)/sqrt(n())),
            Average.F = mean(F, na.rm = TRUE),
            popHo_auto = ((sum(N.NM.)-sum(O.HOM.))/sum(called_sites)),
            popHe_auto = ((sum(N.NM.)-sum(E.HOM.))/sum(called_sites)),
            calcFis_auto = 1-(popHo_auto/popHe_auto))

write.csv(all_stand_auto_het, "./results/diversity/het/auto_het_fis.csv")

all_stand_allindiv<-all_stand %>%
  filter(rel == TRUE)

all_stand_norel<-all_stand %>%
  filter(rel == FALSE)

t.all_stand_allindv<-t.test(O_het_auto ~ pop, data = all_stand_allindiv,
       alternative = "two.sided",
       var.equal = FALSE,
       paired = FALSE,
       conf.level = 0.95)

t.all_stand_norel<-t.test(O_het_auto ~ pop, data = all_stand_norel,
                            alternative = "two.sided",
                            var.equal = FALSE,
                            paired = FALSE,
                            conf.level = 0.95)

#common loci SNP het
all_common$O_het_SNP <- (all_common$N.NM. - all_common$O.HOM.) / all_common$N.NM. #O.HET/polymorphic sites
all_common$O_hom_SNP <- all_common$O.HOM. / all_common$N.NM. #O.HOM/polymorphic sites
all_common$E_hom_SNP <- all_common$E.HOM. / all_common$N.NM. #E.HOM/polymorphic sites
all_common$E_het_SNP <- (all_common$N.NM. - all_common$E.HOM.) / all_common$N.NM. #E.HET/polymorphic sites

all_common_snp_het <- all_common %>%
  group_by(rel, pop) %>%
  summarise(Count = n(),
            AvgHo_SNP = mean(O_het_SNP, na.rm = TRUE),
            StdDev_Ho_SNP = sd(O_het_SNP, na.rm = TRUE),
            StdError_Ho_SNP = (sd(O_het_SNP, na.rm = TRUE)/sqrt(n())),
            AvgHe_SNP = mean(E_het_SNP, na.rm = TRUE),
            StdDev_He_SNP = sd(E_het_SNP, na.rm = TRUE),
            StdError_He_SNP = (sd(E_het_SNP, na.rm = TRUE)/sqrt(n())),
            Average.F = mean(F, na.rm = TRUE),
            popHo_SNP = ((sum(N.NM.)-sum(O.HOM.))/sum(N.NM.)),#over polymorphic loci
            popHe_SNP = ((sum(N.NM.)-sum(E.HOM.))/sum(N.NM.)), #over polymorphic loci
            calcFis_SNP = 1-(popHo_SNP/popHe_SNP))

write.csv(all_common_snp_het, "./results/diversity/het/snp_het_fis.csv")

all_common_allindiv<-all_common %>%
  filter(rel == TRUE)

all_common_norel<-all_common %>%
  filter(rel == FALSE)

t.all_common_allindv<-t.test(O_het_SNP ~ pop, data = all_common_allindiv,
                            alternative = "two.sided",
                            var.equal = FALSE,
                            paired = FALSE,
                            conf.level = 0.95)

t.all_common_norel<-t.test(O_het_SNP ~ pop, data = all_common_norel,
                          alternative = "two.sided",
                          var.equal = FALSE,
                          paired = FALSE,
                          conf.level = 0.95)

p_all_unadjusted<-c(t.all_stand_allindv$p.value,t.all_stand_norel$p.value,
                    t.all_common_allindv$p.value, t.all_common_norel$p.value)

p_all_bonferroni<-p.adjust(p_all_unadjusted,
         method = "bonferroni")

p_summary<-cbind(p_all_unadjusted,p_all_bonferroni)


####with ROH LD filtering settings for Figure 3b ####
#run separately and join
#ranch: all indiv
system(paste0(PLINKpath, "/plink --bfile ./data/processed/LD_pruned/LD_pruned --chr-set 17 --keep-allele-order --keep ./data/inputs/ranch_subset_vcftools.txt --het --out ./results/diversity/het/LD_pruned_ranch_allindiv"))
#refuge: all indiv
#ranch: all indiv
system(paste0(PLINKpath, "/plink --bfile ./data/processed/LD_pruned/LD_pruned --chr-set 17 --keep-allele-order --remove ./data/inputs/ranch_subset_vcftools.txt --het --out ./results/diversity/het/LD_pruned_refuge_allindiv"))

#read in output
LD_refuge.het <- read.table("./results/diversity/het/LD_pruned_refuge_allindiv.het", header = TRUE)
LD_ranch.het <- read.table("./results/diversity/het/LD_pruned_ranch_allindiv.het", header = TRUE)

LD.het<-rbind(LD_refuge.het, LD_ranch.het)

#SNP heterozygosity
LD.het$O_het <- (LD.het$N.NM. - LD.het$O.HOM.) / LD.het$N.NM.
LD.het$O_hom <- LD.het$O.HOM. / LD.het$N.NM.
LD.het$E_hom <- LD.het$E.HOM. / LD.het$N.NM.
LD.het$E_het <- (LD.het$N.NM. - LD.het$E.HOM.) / LD.het$N.NM.

write.csv(LD.het, "./results/diversity/het/LD_pruned_het_runsep.csv")
