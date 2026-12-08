## Conservation genomics of ocelots (*Leopardus pardalis*) in the United States

#### T. A. Bostwick^, A. L. Cerreta^, R. W. DeYoung, M. M. Smith, L. C. Spetic da Selva, B. Davis, J. Janecka, A. M. Martin, A. R. Reeves, M. E. Tewes, and L. S. Petracca. 

###### ^Both authors led writing and analysis

##### Please contact the first author for questions about the code or data: Tyler Bostwick (tbostwick56@gmail.com)
##### Secondary contact: Lisanne Petracca (Lisanne.Petracca@tamuk.edu)

_______________________________________________________________________________________

## Abstract

Management of endangered species involves maintaining genetic diversity and 
connectivity among populations. Ocelots are a federally listed felid species 
in the United States, with less than 100 individuals in two remnant South Texas 
populations. The populations have been isolated from each other and neighboring 
populations in Mexico. We used genomic data from 44 wild ocelots from both wild 
populations (Ranch n= 23, Refuge n=21) to quantify inbreeding, identify population 
bottlenecks, and assess population structure. Based on runs of homozygosity (ROH), 
we observed an average inbreeding coefficient (FROH) of 26.45% in the Ranch population 
and 34.4% in the Refuge. ROH suggest severe recent inbreeding as well as a historically 
decreased genetic diversity, coinciding with estimated extirpation from a majority 
of their range in Texas. Effective population size was historically lower than 
expected (Ne of 289 individuals approximately 600 years ago), suggesting a long 
history of fragmentation and small population sizes; Ne has declined to present-day 
effective population size of 38.7 individuals. We found the first evidence of 
bi-directional dispersal in >30 years, with five dispersing individuals and two 
first-generation offspring. Both offspring had half of the ROH present than the 
average of their natal population, suggesting an increase in genetic diversity 
from outbreeding. The accumulation of inbreeding in both populations threatens 
the long-term viability of Texas ocelots, though restoration of gene flow via 
natural dispersal or human-assisted translocation could increase genetic diversity 
in both populations. 

### Table of Contents 

### [Scripts](./scripts)

Contains scripts to run all analyses. Analyses were primarily conducted in R, 
however some shell code is also included when necessary. 
 
### [Data](./data) 

Contains input files, which are small files used to subset data. Raw data will 
need to be downloaded from [Zenodo](https://doi.org/10.5281/zenodo.23545042) and stored locally on your device 
due to file size constraints. If you fork this repository and run the code, it 
will create directories for processed data locally. These folders are not pushed 
to the GitHub repository due to file size. You will need to download the ocelot genome,
[GCA_058742865.1](https://ncbi.nlm.nih.gov/datasets/genome/GCA_058742865.1/), for normalization.  

### [Results](./results)

Contains most results. Admixture results are not pushed to the GitHub repo. They 
should be generated to your local directories using the scripts.

### [Figures](./figures)

Contains pdf versions of all figures in manuscript or supplementals. 

### Required Packages, Programs, and Versions Used 

R packages:

dplyr_1.2.1

ggplot2_4.0.3

tidyr_1.3.2

stringr_1.6.0

forcats_1.0.1

cowplot_1.2.0

scales_1.4.0

gridGraphics_0.5-1

qpdf_1.4.1

karyoploteR_1.28.0

regioneR_1.34.0

GenomicRanges_1.54.1

data.table_1.18.6.1

IRanges_2.36.0

GenomicAlignments_1.38.2

sf_1.1-3

rnaturalearth_1.2.0

rnaturalearthdata_1.0.0

terra_1.8-29

tidyterra_1.3.0

raster_3.6-32

tidyverse_2.0.0

prismatic_1.1.2

ggmap_4.0.2

patchwork_1.3.2

ggspatial_1.1.11

plinkQC_1.1.0

Additional Programs:

[bcftools](https://samtools.github.io/bcftools/howtos/index.html) v1.24

[PLINK](https://www.cog-genomics.org/plink/1.9/) v1.9.0-b.7.11

[PLINK](https://www.cog-genomics.org/plink/2.0/) v2.0.0-a.7.4

[ADMIXTURE](https://dalexander.github.io/admixture/) v1.3.0

[vcftools](https://vcftools.github.io/man_latest.html) v0.1.17

[currentNe2](https://github.com/esrud/currentNe2) v2.0

[GONE2](https://github.com/esrud/GONE2) v2.0

### Details of Article 

Bostwick, T. A., A. L. Cerreta, R. W. DeYoung, M. M. Smith, L. C. Spetic da Selva, B. Davis, 
J. Janecka, A. M. Martin, A. R. Reeves, M. E. Tewes, and L. S. Petracca. 
Conservation genomics of ocelots (*Leopardus pardalis*) in 
the United States. In prep.

### How to Use this Repository 

Fork this repository to your computer. Download additional input files from 
[Zenodo](https://doi.org/10.5281/zenodo.23545042). Download [ocelot reference genome](https://ncbi.nlm.nih.gov/datasets/genome/GCA_058742865.1/). 
Original input file ```joint_call.LAO03M.20251202.vcf.gz``` exceeds 
file size limits on Zenodo but can be made available upon reasonable request for use with [1.1_bcftools_preprocessing.sh](./scripts/1.1_bcftools_preprocessing.sh).  
To avoid long processing times in pre-processing steps, begin with intermediate file ```allInd_SNPs_autosomes_bi_gq9.vcf.gz```and [2_PLINK_preanalysis.R](./scripts/2_PLINK_preanalysis.R). 

*Most* paths are internally referenced within the code with notable exceptions 
being your path to bcftools, PLINK, ADMIXTURE, vcftools, and original input files downloaded 
from Zenodo. Paths that will need to be updated are annotated within the code or are indicated with ```/path/```.

#### Filtering steps/coverage stats

[1.1_bcftools_preprocessing.sh](./scripts/1.1_bcftools_preprocessing.sh)

- skip this step if starting with ```allInd_SNPs_autosomes_bi_gq9.vcf.gz```

- select autosomes, remove indels and non-biallelic snps, filter for genotype quality >9 

[1.2_sequencing_coverage_stats.R](./scripts/1.2_sequencing_coverage_stats.R)

- calculate coverage

[2_PLINK_preanalysis.R](./scripts/2_PLINK_preanalysis.R)

- rename chromosomes, give unique IDs to SNPs, subset to wild individuals, filtering

#### Analyses

[3_PCA_analysis.R](./scripts/3_PCA_analysis.R)

- perform PCA on wild ocelots and plot

[4_KING-robust_analysis.R](./scripts/4_KING-robust_analysis.R)

- calls PLINK2 to calculate KING-robust kinship estimator for WILD individuals and plots

[5.1_vcftools_pi.sh](./scripts/5.1_vcftools_pi.sh)

- calculates π with vcftools

[5.2_heterozygosity.R](./scripts/5.2_heterozygosity.R)

- calls PLINK to calculate heterozygosity; calculates SNP and autosomal heterozygosity

[5.3_diversity_stats_plotting.R](./scripts/5.3_diversity_stats_plotting.R)

- uses outputs from ```5.1_vcftools_pi.sh``` summarize and plot data

[6.1_admixture_analysis.sh](./scripts/6.1_admixture_analysis.sh)

- calls and runs ADMIXTURE; creates summary cross validation files for plotting in followling script

[6.2_admixture_plotting.R](./scripts/6.2_admixture_plotting.R)

- reads in results from ADMIXTURE runs for plotting

[7.1_ROH_bcftools.sh](./scripts/7.1_ROH_bcftools.sh)

- calls bcftools to perform ROH analysis

[7.2.1_ROH_plotting_LD.R](./scripts/7.2.1_ROH_plotting_LD.R)

- plots results from ROH analysis for the LD-pruned dataset

[7.2.2_ROH_plotting_noLD.R](./scripts/7.2.2_ROH_plotting_noLD.R)

- plots results from ROH analysis for the standard dataset

[8_study_map.R](./scripts/8_study_map.R)

- make panels A and B of study map figure

[9.1_currentNe2_GONE2_analysis.sh](./scripts/9.1_currentNe2_GONE2_analysis.sh)

- code to run currentNe2 and GONE2 in docker to estimate effective population size

[9.2_plot_Ne.R](./scripts/9.2_plot_Ne.R)

- R script to plot results from GONE2