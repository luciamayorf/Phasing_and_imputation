#!/bin/bash
#SBATCH -e /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/imputation_GLIMPSE/filtering/slurm-%j.err
#SBATCH -o /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/imputation_GLIMPSE/filtering/slurm-%j.out

sample=$1
VCF=$2
mkdir -p filters/

# Extract the VCF for this sample
bcftools view -s $sample ${VCF} -Oz -o filters/temp1_sample_${sample}.vcf.gz
bcftools index filters/temp1_sample_${sample}.vcf.gz

for maxgp_filter in 0.70 0.80 0.90 0.95 0.99; do

  filter_name=$(echo "${maxgp_filter}" | cut -f2 -d'.') 

  # Filter the VCF based on the GP value
  bcftools filter -i "FORMAT/GP >= ${maxgp_filter}" filters/temp1_sample_${sample}.vcf.gz -Oz -o filters/temp_${sample}.GP${filter_name}.vcf.gz
  bcftools index -f filters/temp_${sample}.GP${filter_name}.vcf.gz
  
done

rm filters/temp1_sample_${sample}.vcf.gz
rm filters/temp1_sample_${sample}.vcf.gz.csi
