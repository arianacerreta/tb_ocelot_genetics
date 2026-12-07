#Pre-Analysis formatting with PLINK
##Original author: Tyler Bostwick
##Edits: Ariana Cerreta, 02-Sept-2026

##Common pitfalls: 1) wrong PLINK binary called (i.e. trying to run MAC-OS executable on Windows/Linux, 
##2) check your paths, 3) check how your paths are printed if cloud storage added pesky spaces and & symbols)

#Define paths
##update with your path to PLINK and PLINK2
PLINKpath<-"path/Plink_files/WindowsPLINK"

##inputs on Zenodo (https://doi.org/10.5281/zenodo.23545042): allInd_SNPs_autosomes_bi_gq9.vcf.gz
##update with your path
ZenodoVCFpath<-"path/allInd_SNPs_autosomes_bi_gq9.vcf.gz" #2,950,351 SNPs

##output path
OUT<- paste0(getwd(), "/data/processed/")
OUT_name<-shQuote(paste0(OUT, "SNP_AllChrom_AllInd_dp7_gq9_bi"), type = "cmd") #change type as appropriate for your OS shell

#Setup PLINK format files
##creating plink files from the base file created from BCFtools with applied depth of 7-24
system(paste0(PLINKpath,"/plink2 --vcf ", ZenodoVCFpath," --keep-allele-order --allow-extra-chr --vcf-min-dp 7 --vcf-max-dp 24 --max-alleles 2 --chr-set 17 --make-bed --out ", OUT_name))
### 89individuals, 2950351 variants remaining after main filters

#set working directory for shorter pathing
setwd("./data/processed")

###renaming chromosomes to a standard number based, which is what plink is expecting
bim <- read.table("SNP_AllChrom_AllInd_dp7_gq9_bi.bim", stringsAsFactors = FALSE)
colnames(bim) <- c("chr", "snp", "cm", "pos", "a1", "a2")
###get the unique chr names
unique_chrs <- unique(bim$chr)
print(unique_chrs)
chr_map <- data.frame(
  old_chr = unique_chrs,
  new_chr = 1:length(unique_chrs),
  stringsAsFactors = FALSE
)
print(chr_map)

###apply that to the bim file directly
for (i in 1:nrow(chr_map)) {
  bim$chr[bim$chr == chr_map$old_chr[i]] <- chr_map$new_chr[i]
}
###write updated bim file
write.table(bim, "SNP_AllInd_unfilt_chrfix.bim", quote = FALSE, sep = "\t", 
            row.names = FALSE, col.names = FALSE)

##have plink write new bim bam bed files with the new bim file we created
system(paste0(PLINKpath,"/plink --bed SNP_AllChrom_AllInd_dp7_gq9_bi.bed --bim SNP_AllInd_unfilt_chrfix.bim --fam SNP_AllChrom_AllInd_dp7_gq9_bi.fam --make-bed --out SNP_AllChrom_AllInd_dp7_gq9_bi_chrfix"))

###give snp ids -- labels every snp with a unique code
system(paste0(PLINKpath,"/plink2 --bfile SNP_AllChrom_AllInd_dp7_gq9_bi_chrfix --chr-set 17 --set-all-var-ids @_# --new-id-max-allele-len 20 --make-bed --out SNP_AllChrom_AllInd_dp7_gq9_bi_chrfix_uniqueID"))

###subset data -- remove mountain lion and duplicates, for manuscript 1 keeping only wild populations
system(paste0(PLINKpath,"/plink --bfile SNP_AllChrom_AllInd_dp7_gq9_bi_chrfix_uniqueID --keep ../inputs/wild_subset.txt --chr-set 17 --make-bed --out SNP_wild_dp7_gq9_bi"))
#Not filtered for missingness yet
#Total genotyping rate in remaining samples is 0.89637; 2,950,351 variants and 44 samples pass filters and QC.

#Standard dataset ####
  #already has --vcf-min-dp 7 --vcf-max-dp 24 in SNP_wild_dp7_gq9_bi
#make it its own directory
dir.create("./standard")
  #add --geno 0.1 for maximum per-variant missingness of 10%
  #add --hwe 1e-6 to remove loci indicative of genotyping error; p = 1.0 x 10-6
#used for autosomal heterozygosity, FIS, and kinship
system(paste0(PLINKpath,"/plink --bfile ./SNP_wild_dp7_gq9_bi --chr-set 17 --keep-allele-order --geno 0.1 --hwe 1e-6 --make-bed --out ./standard/standard"))
#Total genotyping rate is 0.89637.
#1378618 variants removed due to missing genotype data (--geno).
#--hwe: 745 variants removed due to Hardy-Weinberg exact test.
#1570988 variants and 44 samples pass filters and QC.

####Export full vcf
system(paste0(PLINKpath, "/plink2 --bfile ./standard/standard --chr-set 17 --export vcf-4.2 bgz --out ./standard/standard"))
#make .raw file to work with heterozygosity moving window code
system(paste0(PLINKpath,"/plink --bfile ./standard/standard --chr-set 17 --recode A --out ./standard/standard_allele"))

#Polymorphic standard dataset ####
dir.create("./standard_polymorphic")
#use standard as input
  #has --vcf-min-dp 7 --vcf-max-dp 24 --geno 0.1 --hwe 1e-6
  #add --mac 1 to filter out monomorphic loci 
system(paste0(PLINKpath,"/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --mac 1 --make-bed --out ./standard_polymorphic/standard_polymorphic"))
#Total genotyping rate is 0.933833.
#961696 variants removed due to minor allele threshold(s)
#609292 variants and 44 samples pass filters and QC.

####Export full vcf
system(paste0(PLINKpath, "/plink2 --bfile ./standard_polymorphic/standard_polymorphic --chr-set 17 --export vcf-4.2 bgz --out ./standard_polymorphic/standard_polymorphic"))
#unzip file in console and keep original file for Ne analyses (gunzip -dk standard_polymorphic.vcf.gz)

##split into ranch and refuge for separate estimates
#this sorts them based on how they were grouped in the PCA: i.e. LO03M, OM331, E32M, E29M were all grouped as Ranch
##even thought they were captured in Refuge; admixed individuals stayed Ranch (E35M) or Refuge (LO01F) based on capture location
system(paste0(PLINKpath,"/plink --bfile ./standard_polymorphic/standard_polymorphic --keep ../inputs/ranch_subset_vcftools_source_pop.txt --chr-set 17 --make-bed --out ./standard_polymorphic/standard_polymorphic_ranch"))#ranch
system(paste0(PLINKpath, "/plink --bfile ./standard_polymorphic/standard_polymorphic --remove ../inputs/ranch_subset_vcftools_source_pop.txt --chr-set 17 --make-bed --out ./standard_polymorphic/standard_polymorphic_refuge")) #refuge

#export subset files
system(paste0(PLINKpath,"/plink2 --bfile ./standard_polymorphic/standard_polymorphic_ranch --chr-set 17 --export vcf-4.2 bgz --out ./standard_polymorphic/standard_polymorphic_ranch"))
system(paste0(PLINKpath,"/plink2 --bfile ./standard_polymorphic/standard_polymorphic_refuge --chr-set 17 --export vcf-4.2 bgz --out ./standard_polymorphic/standard_polymorphic_refuge"))
#unzip files in console

#MAF-filtered dataset ####
dir.create("./MAF_filtered")
#use standard as input
  #has --vcf-min-dp 7 --vcf-max-dp 24 --geno 0.1 --hwe 1e-6
  #add --maf 0.05
system(paste0(PLINKpath, "/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --maf 0.05 --make-bed --out ./MAF_filtered/MAF05_filtered"))
#Total genotyping rate is 0.933833.
#1002163 variants removed due to minor allele threshold(s)
#568825 variants and 44 samples pass filters and QC.

####Export full wild standard vcf
system(paste0(PLINKpath, "/plink2 --bfile ./MAF_filtered/MAF05_filtered --chr-set 17 --export vcf-4.2 bgz --out ./MAF_filtered/MAF05_filtered"))

##split into ranch and refuge for population level nucleotide diversity
system(paste0(PLINKpath,"/plink --bfile ./MAF_filtered/MAF05_filtered --keep ../inputs/ranch_subset_vcftools.txt --chr-set 17 --make-bed --out ./MAF_filtered/MAF05_filtered_ranch"))#ranch
system(paste0(PLINKpath, "/plink --bfile ./MAF_filtered/MAF05_filtered --remove ../inputs/ranch_subset_vcftools.txt --chr-set 17 --make-bed --out ./MAF_filtered/MAF05_filtered_refuge")) #refuge

#export subset files
system(paste0(PLINKpath,"/plink2 --bfile ./MAF_filtered/MAF05_filtered_ranch --chr-set 17 --export vcf-4.2 bgz --out ./MAF_filtered/MAF05_filtered_ranch"))
system(paste0(PLINKpath,"/plink2 --bfile ./MAF_filtered/MAF05_filtered_refuge --chr-set 17 --export vcf-4.2 bgz --out ./MAF_filtered/MAF05_filtered_refuge"))

#common loci ####
#generate frq.strat and missingness for later
#use standard as input
  #has --vcf-min-dp 7 --vcf-max-dp 24 --geno 0.1 --hwe 1e-6
  #do --freq --within
system(paste0(PLINKpath, "/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --missing --freq --within ../inputs/wild_subset.txt --out ./standard/standard"))

library(dplyr)
###whitelist of variable SNPs in both pops from frq.strat ####
frq.strat<-read.table("./standard/standard.frq.strat", header = TRUE)
#remove any locus with MAF = 0
whitelist<-frq.strat %>%
  filter(!MAF == 0) %>% #remove any SNPs that are MAF == 0
  group_by(SNP) %>% #group by SNP
  filter(n() == 2, #there should be exactly 2 
         n_distinct(CLST) == 2) %>% #only from two clusters (ranch and refuge) so only keep those
  ungroup()

rm(frq.strat)#free up space

whitelist<-whitelist%>%
  distinct(SNP) #542160

write.table(whitelist, "./standard/whitelist.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)

dir.create("./common_loci")
#filter standard to whitelist (542160 SNPs)
system(paste0(PLINKpath, "/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --extract ./standard/whitelist.txt --make-bed --out ./common_loci/common_loci"))
#Total genotyping rate is 0.934447.
#542160 variants and 44 samples pass filters and QC.


#LD-pruning
dir.create("./LD_pruned")

#LD pruning
system(paste0(PLINKpath,"/plink --bfile ./standard/standard --chr-set 17 --keep-allele-order --indep-pairwise 50 5 0.5 --out ./LD_pruned/LD_pruned")) #makes an out and in files of SNPs to keep and SNPs to remove
system(paste0(PLINKpath,"/plink --bfile ./standard/standard --extract ./LD_pruned/LD_pruned.prune.in --chr-set 17 --make-bed --out ./LD_pruned/LD_pruned")) #extract SNPs and create new files

#Total genotyping rate is 0.93263; 104,509 variants and 44 samples pass filters and QC
#write vcf
system(paste0(PLINKpath,"/plink2 --bfile ./LD_pruned/LD_pruned --chr-set 17 --export vcf-4.2 bgz --out ./LD_pruned/LD_pruned"))

#make .raw file to work with heterozygosity moving window code
system(paste0(PLINKpath,"/plink --bfile ./LD_pruned/LD_pruned --chr-set 17 --recode A --out ./LD_pruned/LD_pruned_allele"))

#go back to project directory
setwd("../..")
