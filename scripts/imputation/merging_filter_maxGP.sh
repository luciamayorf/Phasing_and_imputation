#!/bin/bash
#SBATCH -e /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/imputation_GLIMPSE/filtering/slurm-%j.err
#SBATCH -o /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/imputation_GLIMPSE/filtering/slurm-%j.out

module load bcftools

maxgp_filter=$1
batch_name=$2
refpanel_vcf=$3

# Define variables
filter_name=$(echo "${maxgp_filter}" | cut -f2 -d'.') 

# First we merge the individual datasets
bcftools merge filters/temp_*.GP${filter_name}.vcf.gz -Oz -o filters/temp_GP${filter_name}_filtered.vcf.gz
bcftools +fill-tags filters/temp_GP${filter_name}_filtered.vcf.gz -- -t AF > filters/${batch_name}_autosomes.GP${filter_name}.freqs.vcf
bgzip -f filters/${batch_name}_autosomes.GP${filter_name}.freqs.vcf
bcftools index -f filters/${batch_name}_autosomes.GP${filter_name}.freqs.vcf.gz

# Then we merge them with the reference panel
echo "Merging maxGP>${filter_name} with the reference panel"

bcftools merge -m none -Oz -o filters/temp_${batch_name}_refpanel_autosomes.GP${filter_name}.vcf.gz ${refpanel_vcf} filters/${batch_name}_autosomes.GP${filter_name}.freqs.vcf.gz
bcftools +fill-tags filters/temp_${batch_name}_refpanel_autosomes.GP${filter_name}.vcf.gz -- -t AF > filters/${batch_name}_refpanel_autosomes.GP${filter_name}.freqs.vcf
bgzip -f filters/${batch_name}_refpanel_autosomes.GP${filter_name}.freqs.vcf
bcftools index -f filters/${batch_name}_refpanel_autosomes.GP${filter_name}.freqs.vcf.gz
