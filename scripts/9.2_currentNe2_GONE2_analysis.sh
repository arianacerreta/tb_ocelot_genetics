#If running in docker on a Mac:
##Set up an image called ne-tools with both currentne2, gone2, gone2_tui installed and compiled
##set up a folder called ne_analysis where results will be written

#currentNe2
#use polymorphic standard
###with structure population flag

docker run --rm -v ~/ne_analysis:/data ne-tools currentne2 -r 1.1 -x -o currentNe2_r1.1_x_standard_polymorphic.txt standard_polymorphic.vcf

###with no structure population flag
docker run --rm -v ~/ne_analysis:/data ne-tools currentne2 -r 1.1 -o currentNe2_r1.1_no-x_standard_polymorphic.txt standard_polymorphic.vcf

##run separately for ranch and refuge; no structure flag; grouped by genetic group from PCA and ADMIXTURE see 2_PLINK_preanalysis for more details
#ranch
docker run --rm -v ~/ne_analysis:/data ne-tools currentne2 -r 1.1 -o currentNe2_r1.1_no-x_standard_polymorphic_ranch.txt standard_polymorphic_ranch.vcf

#ranch
docker run --rm -v ~/ne_analysis:/data ne-tools currentne2 -r 1.1 -o currentNe2_r1.1_no-x_standard_polymorphic_refuge.txt standard_polymorphic_refuge.vcf

#GONE2
docker run --rm -v ~/ne_analysis:/data ne-tools gone2 -g 0 -x -r 1.1 -o gone2_update_r1_1_x_E_M0_standard_polymorphic -E -M 0.00 standard_polymorphic.vcf
###Loading data files
###Reading the input file/s took 1.12 sec
###Measuring d²
###Resampled -x: 10 converged round(s), 99 usable bin(s).
###Fitting Ne(t)
###Combo kept: L2 (bin-weighted d² residual 0.000001)

#maf0.01
docker run --rm -v ~/ne_analysis:/data ne-tools gone2 -g 0 -x -r 1.1 -o gone2_update_r1_1_x_E_M01_standard_polymorphic -E -M 0.01 standard_polymorphic.vcf
###Loading data files
###Reading the input file/s took 0.43 sec
###Measuring d²
###Resampled -x: 10 converged round(s), 99 usable bin(s).
###Fitting Ne(t)
### Combo kept: L2 (bin-weighted d² residual 0.000001)

#maf0.05
docker run --rm -v ~/ne_analysis:/data ne-tools gone2 -g 0 -x -r 1.1 -o gone2_update_r1_1_x_E_M05_standard_polymorphic -E -M 0.05 standard_polymorphic.vcf
###Loading data files
###Reading the input file/s took 0.45 sec
###Measuring d²
###Resampled -x: 10 converged round(s), 99 usable bin(s).
###Fitting Ne(t)
### Combo kept: L2 (bin-weighted d² residual 0.000001)
