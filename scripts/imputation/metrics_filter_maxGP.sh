#!/bin/bash
#SBATCH -e /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/imputation_GLIMPSE/filtering/slurm-%j.err
#SBATCH -o /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/imputation_GLIMPSE/filtering/slurm-%j.out

maxgp_filter=$1
vcf=$2

filter_name=$(echo "${maxgp_filter}" | cut -f2 -d'.') 
echo -e "Sample\tMaxGP${filter_name}" > imp_metrics/maxGP${filter_name}_per_sample.txt

for sample in $(bcftools query -l ${vcf}); do
echo "Processing ${sample} and maxgp filter ${maxgp_filter}"

  MAXGP=$(zgrep "${sample}" imp_metrics/maxGP_per_sample.txt.gz | awk -v maxgp="$maxgp_filter" '$2 >= maxgp' | wc -l)
  TOTAL=$(zgrep "${sample}" imp_metrics/maxGP_per_sample.txt.gz | wc -l)
  PERCENTAGE=$(echo "scale=5; ($MAXGP / $TOTAL) * 100" | bc)
  echo -e "${sample}\t${PERCENTAGE}" >> imp_metrics/maxGP${filter_name}_per_sample.txt
done
