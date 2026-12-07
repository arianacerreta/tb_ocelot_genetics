#paths (edit according your directory set up)
export VCFTOOLS="/path/local/bin" #directory to your executable vcftools 
export PATH="/c/msys64/ucrt64/bin:$PATH" #to make it work in the console in R on a Windows computer; mileage may vary with MAC
mkdir -p "./results/diversity"

#command for producing windowed pi with vcftools, done for both populations:
zcat ./data/processed/MAF_filtered/MAF05_filtered_refuge.vcf.gz | "${VCFTOOLS}"/vcftools --vcf - --window-pi 50000 --out ./results/diversity/refuge-nucleotide
zcat ./data/processed/MAF_filtered/MAF05_filtered_ranch.vcf.gz | "${VCFTOOLS}"/vcftools --vcf - --window-pi 50000 --out ./results/diversity/ranch-nucleotide
