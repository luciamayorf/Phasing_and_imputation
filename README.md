# Phasing and imputation

This repository contains the scripts for  phasing and imputation of WGS data sequenced at low-coverage, using a reference panel of 50 individuals of high-coverage (~35X) Iberian lynx individuals (see [Imputation in the Wild: Genome-Wide Robustness and Fine-Scale Limitations of Low-Coverage Genomes in Endangered Species](https://onlinelibrary.wiley.com/doi/full/10.1111/1755-0998.70179) for reference panel generation details). 

Bionformatic analyses regarding sequencing reads quality assessment, filtering and alignments, and variant calling and filtering can be found at [Data_preprocessing_alignment](https://github.com/luciamayorf/Data_preprocessing_alignment) and [Variant_calling_and_filtering](https://github.com/luciamayorf/Variant_calling_and_filtering) repositories.

---

## 1. Reference panel VCF phasing

First of all, we need to phase the VCF of the reference panel. For that, I will used the combined [WhatsHap v1.1](https://whatshap.readthedocs.io/en/latest/index.html) and [SHAPEIT4](https://odelaneau.github.io/shapeit4/) approach, as in [Enrico's Lynxtrongression repository](https://github.com/Enricobazzi/Lynxtrogression).

The following pipeline first uses WhatsHap to create phase sets from individual read and population data. The output of WhatsHap is then passed to SHAPEIT4, that will infer the haplotypes of each sample for each chromosome.

I need to change the name of the samples again in the VCF because they need to match the read groups from the BAM files for WhatsHap (carefull, the order of the samples was alphabetically changed in the step 2 of the filtering):

```bash
module load samtools
bcftools reheader -s <(sort -k2 /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/lynx_genome/lynx_data/FASTQ_files/novogene_lp_sept2023/fastq_samples_list.txt | cut -f1,2 -d'_' | uniq) -o c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_originalnames.vcf c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.vcf
```

### Splitting the VCF into chromosomes

To divide my VCF into single chromosome VCFs, I ran a custom bash script [chr_vcf_split.sh](https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/phasing/chr_vcf_split.sh) <input_vcf> <chr_bed>. We first decide to keep the autosomes the 18 autosomes and the X chromosome.

```bash
sbatch --mem=5GB -t 00:15:00 /home/csic/eye/lmf/scripts/Phasing_and_imputation/chr_vcf_split.sh /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/lynx_genome/lynx_data/mLynPar1.2_ref_vcfs/novogene_lp_sept23/c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_originalnames.vcf /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/reference_genomes/lynx_pardinus_mLynPar1.2/mLynPar1.2.big_chromosomes.bed
```

### Generate genetic map

To run SHAPEIT4, I also need to provide a genetic map for the SNPs to phase. As we don't have one, we will manually generate a genetic map by multiplying the physical distance in bp between SNPs and genome wide average recombination rate of the domestic cat (1.9 cM/Mbp). By cumulatively summing the multiplication of the physical distance from previous the SNP by 0.0000019, we obtain the cM value of each SNP. To generate the map, I wrote a custom script [make_chr_gmap.sh](https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/phasing/make_chr_gmap.sh) <input_vcf> <chr_bed>, which will output a gmap table for each chromosome, made of 3 columns: position, chromosome, cM (format useful for SHAPEIT4).

```bash
sbatch --mem=5GB -t 00:30:00 /home/csic/eye/lmf/scripts/Phasing_and_imputation/make_chr_gmap.sh /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/lynx_genome/lynx_data/mLynPar1.2_ref_vcfs/novogene_lp_sept23/c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_originalnames.vcf /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/reference_genomes/lynx_pardinus_mLynPar1.2/mLynPar1.2.big_chromosomes.bed
```

### Generate Phase sets with WhatsHap

For a more precise phasing, we first run the software WhatsHap using the --tag=PS (see link). Phase sets were generated from the VCF of each chromosome of each population by running in parallel a custom script [chr_vcf_whatshap.sh](https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/phasing/chr_vcf_whatshap.sh) <input_vcf> <bams_directory>.

```bash
for input_vcf in $(ls /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/lynx_genome/lynx_data/mLynPar1.2_ref_vcfs/novogene_lp_sept23/chr_vcfs/c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_originalnames_*.vcf); do 
  job_id=$(sbatch /home/csic/eye/lmf/scripts/Phasing_and_imputation/chr_vcf_whatshap.sh ${input_vcf} /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/lynx_genome/lynx_data/mLynPar1.2_ref_bams/novogene_lp_sept23 | awk '{print $4}')
    echo "${job_id} ${input_vcf}" >> /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/phasing/job_ids_chr_vcf_whatshap_novogene_lp_sept2023.txt
done
```

### Phase using SHAPEIT4

The data is now ready to be phased using SHAPEIT4. To do so in parallel, I used a custom made script [chr_vcf_shapeit.sh](https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/phasing/chr_vcf_shapeit.sh) <input_vcf>, that runs SHAPEIT4 for each chromosome, zipping the file and indexing it (necessary to run SHAPEIT4). MCMC iterations were set to "10b,1p,1b,1p,1b,1p,1b,1p,10m", as suggested by the SHAPEIT4 manual.

```bash
for input_vcf in $(ls /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/lynx_genome/lynx_data/mLynPar1.2_ref_vcfs/novogene_lp_sept23/chr_vcfs/*_ps.vcf); do 
  job_id=$(sbatch /home/csic/eye/lmf/scripts/Phasing_and_imputation/chr_vcf_shapeit.sh ${input_vcf} | awk '{print $4}')
    echo "${job_id} ${input_vcf}" >> /mnt/lustre/scratch/nlsas/home/csic/eye/lmf/logs/phasing/job_ids_chr_vcf_shapeit_novogene_lp_sept2023.txt
done 
```

We decide to keep the imputed genotypes (they are very few, as we applied a very strict missingness filter for the reference panel VCF generation: maximum one missing genotype allowed per SNP). If at some point we are interested in setting those genotypes as missing for downstream analysis, check Enrico's [gt_masker_pop_chr_vcf.sh](https://github.com/Enricobazzi/Lynxtrogression/blob/main/scripts/phasing/gt_masker_pop_chr_vcf.sh) script.


### Phased VCF merging

Now we will merge all the chromosomes files to obtain a final VCF with all the phased variants (a total of 1324598 SNPs).
```bash
module load bcftools
vcf-concat $(ls /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/lynx_genome/lynx_data/mLynPar1.2_ref_vcfs/novogene_lp_sept23/chr_vcfs/phasing/ | grep -v "ChrY") > ./../../c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_originalnames.phased.vcf
```

I change again the names of the VCF file so that they have the correct names and index it:
```bash
bcftools reheader -s <(sort -k2 /mnt/lustre/hsm/nlsas/notape/home/csic/ebd/jgl/lynx_genome/lynx_data/FASTQ_files/novogene_lp_sept2023/fastq_samples_list.txt | cut -f2 | uniq) -o c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.vcf c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_originalnames.phased.vcf

bgzip c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.vcf > c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.vcf.gz
tabix -p vcf c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.vcf
```

We need to retrieve the old header, as most information was stripped away during phasing. otherwise we can get some errors in downstream analysis. To "fix" the header we simply copy the pre-phased header, add the few new fields added during phasing, and finally add the phased part of the table.

```bash
# take pre-phased header
grep "##" c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.vcf > c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.fixed.vcf

# add info and format added in phasing
grep -E "##INFO|##FORMAT" c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.vcf >> c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.fixed.vcf

# add phased vcf table
grep -v "##" c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.vcf >> c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss.phased.fixed.vcf
```

NOTE: these analyses were performed with version 1.2 of reference genome. The only difference with version 1.3 is that chromosome B2 had to be reverse-complemented to be in the same orientation as Felis Catus reference genome. To obtain the reverse complement of all the variants within that chromosome, we simply perform a liftover of the reference panel VCF. To see details on the code used, see section "Merging imputed data with the reference panel samples")

---


## 2. Imputation with GLIMPSE1

### Computation of genotypes likelihoods

Before proceeding with imputation, I need to calculate the genotype likelihoods (GLs) of the reference panel variants in the target samples. For that, I will use [BCFtools](https://samtools.github.io/bcftools/bcftools.html#mpileup) mpileup and call, following [GLIMPSE manual](https://odelaneau.github.io/GLIMPSE/glimpse1/tutorial_b38.html#run_preliminaries) recommendations.

For that, I first need to generate and index a TSV file of the reference panel VCF. 
```bash
module load samtools/1.19

# Generate the TSV file
bcftools query -f'%CHROM\t%POS\t%REF,%ALT\n' c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss.phased.fixed_liftover.vcf.gz | bgzip -c > c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss.phased.fixed_liftover.tsv.gz

# Index the TSV file
tabix -s1 -b2 -e2 c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss.phased.fixed_liftover.tsv.gz
```

Then, I can compute the GLs using BCFtools with the custom script [gl_bcftools.sh]() <input_bam> <reference_vcf> <output_directory>. The output of the script is one VCF per sample that contains the GLs in the PL field of all the targeted variants.


```{bash}
for input_bam in $(ls ${BAMS_DIR}/*_mLynPar1.3_ref_sorted_rg_merged_sorted_rmdup_indelrealigner.bam); do
  sbatch --mem=2GB -t 00:30:00 scripts/gl_bcftools.sh ${input_bam} c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss.phased.fixed_liftover.vcf.gz ./genotypes_likelihoods/
done
```

As GLIMPSE version 1.1 performs a multi-target imputation, the GLs of the different samples must be merged together to generate a single VCF. 

```bash
# Make a new folder for all the libraries
cd /mnt/netapp2/Store_csebdjgl/lynx_genome/lynx_data/mLynPar1.3_ref_vcfs/imputation_GLIMPSE

find . -name "*GL.vcf.gz" | grep -v "Chr*.vcf.gz" > epil_medcov_gp_don_lib3c_lib4_lib5/list_epil_medcov_gp_don_lib3c_lib4_lib5.txt

# To make sure there are no repeated samples:
rev epil_medcov_gp_don_lib3c_lib4_lib5/list_epil_medcov_gp_don_lib3c_lib4_lib5.txt | cut -f1 -d'/' | rev | sort | uniq -c    

# merge, separate by chromosomes and index the vcfs containing the GLs of all batches
module load samtools
for chr in $(cut -f1 /mnt/netapp2/Store_csebdjgl/reference_genomes/lynx_pardinus_mLynPar1.3/mLynPar1.3_chr.bed); do
  echo "Processing chromosome ${chr}"
  bcftools merge -m none -r ${chr} -Oz -o epil_medcov_gp_don_lib3c_lib4_lib5/genotypes_likelihoods/epil_medcov_gp_don_lib3c_lib4_lib5_GL_merged.${chr}.vcf.gz -l epil_medcov_gp_don_lib3c_lib4_lib5/list_epil_medcov_gp_don_lib3c_lib4_lib5.txt --threads 4
  bcftools index -f epil_medcov_gp_don_lib3c_lib4_lib5/genotypes_likelihoods/epil_medcov_gp_don_lib3c_lib4_lib5_GL_merged.${chr}.vcf.gz
done
```

### Chunks definition

This step only needs to be run once for the reference panel. I generated a custom script [chunks_GLIMPSE.sh](https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/imputation/chunks_GLIMPSE.sh). 
```bash
for chr in $(cut -f1 /mnt/netapp2/Store_csebdjgl/reference_genomes/lynx_pardinus_mLynPar1.3/mLynPar1.3_chr.bed); do
  sbatch -t 00:30:00 --mem 3GB chunks_GLIMPSE.sh ${chr} /mnt/netapp2/Store_csebdjgl/lynx_genome/lynx_data/mLynPar1.3_ref_vcfs/c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss.phased.fixed_liftover.vcf.gz
done 
```

### Phasing

I use the custom script [phase_GLIMPSE.sh](https://github.com/luciamayorf/Phasing_and_imputation/tree/main/scripts/imputation). This step imputates the genotypes, generating one bcf file per chunk.

```{bash}
mkdir -p epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_phase

for vcf_gl in $(ls epil_medcov_gp_don_lib3c_lib4_lib5/genotypes_likelihoods/epil_medcov_gp_don_lib3c_lib4_lib5_GL_merged.*.vcf.gz | grep -v "ChrX"); do
  sbatch -t 02:00:00 --mem 2GB /mnt/lustre/scratch/nlsas/home/csic/eye/lps/scripts/imputation/phase_GLIMPSE.sh ${vcf_gl} /mnt/netapp2/Store_csebdjgl/lynx_genome/lynx_data/mLynPar1.3_ref_vcfs/c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss.phased.fixed_liftover.vcf.gz
done   
```

### Ligation

Later, the all the bcf files generated need to be ligated for each chromosome, using the script [ligate_GLIMPSE.sh](https://github.com/luciamayorf/Phasing_and_imputation/tree/main/scripts/imputation)

```bash
for chr_dir in $(ls -d epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_phase/*); do
  sbatch -t 00:30:00 --mem 2GB /mnt/lustre/scratch/nlsas/home/csic/eye/lps/scripts/imputation/ligate_GLIMPSE.sh ${chr_dir} epil_medcov_gp_don_lib3c_lib4_lib5
done
```

### Sampling

This steps phases the genotypes, following the script [sample_GLIMPSE.sh](https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/imputation/sample_GLIMPSE.sh)
```bash
for bcf in $(ls epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_ligate/*.bcf | grep -v "autosomes"); do
  sbatch -t 00:10:00 --mem 1GB /mnt/lustre/scratch/nlsas/home/csic/eye/lps/scripts/imputation/sample_GLIMPSE.sh ${bcf}
done   
```

### Concatenating autosomes files

As a final step, we want to merge all the individual autosomes files into a single file, for both the sampled and ligated BCFs. 

```bash
# concatenating the ligated files
bcftools concat $(find epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_ligate -name "*.bcf" | grep -v "ChrX\|autosomes") -O b -o epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_ligate/epil_medcov_gp_don_lib3c_lib4_lib5_autosomes.bcf
bcftools index -f epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_ligate/epil_medcov_gp_don_lib3c_lib4_lib5_autosomes.bcf   

# concatenating the sampled files
bcftools concat $(find epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_sample -name "*.bcf" | grep -v "ChrX\|autosomes") -O b -o epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_sample/epil_medcov_gp_don_lib3c_lib4_lib5_autosomes_phased.bcf
bcftools index -f epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_sample/epil_medcov_gp_don_lib3c_lib4_lib5_autosomes_phased.bcf
```

## Merging imputed data with the reference panel samples

We need to do the liftover from mLynPar1.2 to mLynPar1.3 again for the unphased reference panel in order to have the data corrected for merging the reference panel with the imputed data.

```bash
### change chromosome names in the vcf file
bcftools annotate --rename-chrs rename_chr.txt -Oz -o c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes_renamed.vcf.gz c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes.vcf.gz
tabix -p vcf c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes_renamed.vcf.gz

###Run liftover
java -jar $EBROOTPICARD/picard.jar LiftoverVcf \
  -I c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes_renamed.vcf.gz \
  -O c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes_renamed_liftover.vcf.gz \
  -CHAIN mLynPar1.2_to_mLynPar1.3.chain \
  -REJECT c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes_renamed_rejected_variants.vcf.gz \
  -R /mnt/netapp2/Store_csebdjgl/reference_genomes/lynx_pardinus_mLynPar1.3/liftover_lynx_pardinus_v1.2__1.3/reference_genomes/mLynPar1.3_chrrenamed.fa 

# Normalize the file with the original chr names:
bcftools annotate --rename-chrs ./rename_chr_mLynPar1.3.txt -Oz -o c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes_liftover.vcf.gz c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes_renamed_liftover.vcf.gz
mv c_lp_all_novogene_sept23_mLynPar1.2_ref.filter5_QUAL20_rd.miss_autosomes_liftover.vcf.gz c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss_autosomes_liftover.vcf.gz
bcftools index -f c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss_autosomes_liftover.vcf.gz

#generate and index tsv file
bcftools query -f'%CHROM\t%POS\t%REF,%ALT\n' c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss_autosomes_liftover.vcf.gz | bgzip -c > c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss_autosomes_liftover.tsv.gz
tabix -s1 -b2 -e2 c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss_autosomes_liftover.tsv.gz
```

To get a final VCF of all samples, we merge the obtained ones with the reference panel (and recalculate allele frequencies after merging)

```bash
# FOR THE PHASED DATA   
bcftools merge -m none -Oz -o epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.vcf.gz c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss.phased.fixed_liftover_autosomes.vcf.gz
epil_medcov_gp_don_lib3c_lib4_lib5/GLIMPSE_sample/epil_medcov_gp_don_lib3c_lib4_lib5_autosomes_phased.bcf

bcftools +fill-tags epil_medcov_gp_don_lib3c_lib4_lib5/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.vcf.gz -- -t AF > epil_medcov_gp_don_lib3c_lib4_lib5/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.vcf
bgzip -f epil_medcov_gp_don_lib3c_lib4_lib5/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.vcf

# For the UNPHASED DATA
bcftools merge -m none -Oz -o epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.vcf.gz c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss_autosomes_liftover.vcf.gz epil_medcov_gp_don_lib3c_lib4_lib5_autosomes.bcf

bcftools +fill-tags epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.vcf.gz -- -t AF > epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs.vcf
bgzip -f epil_medcov_gp_don_lib3c_lib4_lib5/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs.vcf
```

---

## 3. Imputation QC

Before testing for mendelian errors, I want to see how many genotypes/SNPs would be lost applying different imputation accuracy filters.

## INFO distribution (PER SNP QC)

```bash
# Original VCF file has: 1259112 SNPs
echo -e "INFO_filter\tN_snps_kept\tpercentage_kept" > imp_metrics/INFO_SNPs_filters.txt
for info_filter in 0.3 0.5 0.7 0.8 0.9 0.95 0.99; do
  echo "Processing info filter $info_filter"
  N_SNPS=$(bcftools view -i "INFO>${info_filter}" epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs.vcf.gz | grep -v "#" | wc -l)
  PERCENTAGE=$(echo "scale=4; ${N_SNPS}/1259112*100" | bc)
  echo -e "${info_filter}\t${N_SNPS}\t${PERCENTAGE}%" >> imp_metrics/INFO_SNPs_filters.txt

done
```
| INFO_filter | N_snps_kept | percentage_kept |
|:-----------:|:-----------:|:---------------:|
| 0.3         | 1253320     | 99.53%          |
| 0.5         | 1250547     | 99.31%          |
| 0.7         | 1246143     | 98.96%          |
| 0.8         | 1242011     | 98.64%          |
| 0.9         | 1230410     | 97.72%          |
| 0.95        | 1200052     | 95.30%          |
| 0.99        | 622029      | 49.40%          |


## MaxGP filtering (PER SAMPLE QC)

IMPORTANT: for this filter, we don't take into account the samples from the reference panel, as they don't have maxGP values and therefore they cannot be set as missing. 
First, we filter out variants for each of the maxGP filters from the individual VCFs with (filter_maxGP.sh)[https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/imputation/filter_maxGP.sh]. Then, we merge oall the individual VCFs so that we obtain missing genotypes with (merging_filter_maxGP.sh)[https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/imputation/merging_filter_maxGP.sh].

```bash
# First, separate the VCF in individual files to remove genotypes with different maxGP filters.
vcf=epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs.vcf.gz

# Run the filtering script for each sample
for sample in $(ls genotypes_likelihoods/*_GL.vcf.gz | rev | cut -f1 -d'/' | rev | cut -f1-4 -d'_' ); do
  sbatch --mem=100MB -t 00:10:00 ./filter_maxGP.sh ${sample} ${vcf}
done 

# Now we merge the individual datasets, and then with the reference panel
for maxgp_filter in 0.70 0.80 0.90 0.95 0.99; do
  sbatch --mem=10GB -t 03:00:00 ./merging_filter_maxGP.sh ${maxgp_filter} epil_medcov_gp_don_lib3c_lib4_lib5 /mnt/netapp2/Store_csebdjgl/lynx_genome/lynx_data/mLynPar1.3_ref_vcfs/c_lp_all_novogene_sept23_mLynPar1.3_ref.filter5_QUAL20_rd.miss_autosomes_liftover.vcf.gz
done

rm filters/temp_*.vcf.gz filters/temp_*.vcf.gz.csi     
```

To obtain a individual metric of the maxGP per sample, like the proportion of genotypes with a maxGP>0.9, we use the custom script (metrics_filter_maxGP.sh)[[https://github.com/luciamayorf/Phasing_and_imputation/tree/main/scripts/imputation/](https://github.com/luciamayorf/Phasing_and_imputation/blob/main/scripts/imputation/metrics_filter_maxGP.sh)]. 

```bash
# Get the values of the maxGP per sample
vcf=epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs.vcf.gz
bcftools query -f '[%SAMPLE=%GP\n]' ${vcf} | awk -F'=' '{split($2,a,","); print $1, (a[1]>a[2])?(a[1]>a[3]?a[1]:a[3]):(a[2]>a[3]?a[2]:a[3])}' > imp_metrics/maxGP_per_sample.txt
bgzip -f imp_metrics/maxGP_per_sample.txt

# Get the proportion of genotypes with a maxGP above 0.9 to obtain individual metrics.
for maxgp_filter in 0.70 0.80 0.90 0.95 0.99; do
  sbatch --mem=100MB -t 14:00:00 ./metrics_filter_maxGP.sh ${maxgp_filter} ${vcf}
done
```

## Mendelian inconsistencies

We need to recode the information in the VCF file to the PLINK format. 

```bash
# Recoding the genotypes to the PLINK format
plink --vcf epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.vcf.gz --recode --allow-extra-chr --vcf-half-call m --double-id --out mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs

#remove hidden characters in the pedigree file (introduced by Excel)
sed -i 's/\r//g' mendel_errors/pedigree_epil_medcov_gp_don_lib3c_lib4_lib5_KING_complete.txt

# Add the pedigree information to the PED file
rm -f mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree.ped
while read line ; do
  SAMPLE=$(echo $line | cut -d " " -f2)
  if cut -f2 mendel_errors/pedigree_epil_medcov_gp_don_lib3c_lib4_lib5_KING_complete.txt | grep -q "$SAMPLE"; then
    echo "Sample $SAMPLE found in pedigree file"
    NEW_FID=$(echo "0")
    NEW_PID=$(awk -v sample="$SAMPLE" '$2 == sample {print $3}' mendel_errors/pedigree_epil_medcov_gp_don_lib3c_lib4_lib5_KING_complete.txt)
    NEW_MID=$(awk -v sample="$SAMPLE" '$2 == sample {print $4}' mendel_errors/pedigree_epil_medcov_gp_don_lib3c_lib4_lib5_KING_complete.txt)
    NEW_SEX=$(awk -v sample="$SAMPLE" '$2 == sample {print $5}' mendel_errors/pedigree_epil_medcov_gp_don_lib3c_lib4_lib5_KING_complete.txt)
    NEW_AFF=$(awk -v sample="$SAMPLE" '$2 == sample {print $6}' mendel_errors/pedigree_epil_medcov_gp_don_lib3c_lib4_lib5_KING_complete.txt)
    GENOTYPES=$(echo $line | cut -f7- -d' ')
    echo -e "${NEW_FID}\t${SAMPLE}\t${NEW_PID}\t${NEW_MID}\t${NEW_SEX}\t${NEW_AFF}\t${GENOTYPES}" >> mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree.ped
    else 
    echo "Sample $SAMPLE not found in pedigree file"
    echo "$line" >> mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree.ped
  fi
done < mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.ped 

# change the map file name to match the new ped file name
mv mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.map mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree.map

# change chromosome names to numbers
while read line; do
  OLD_CHR=$(echo "$line" | cut -f 1)
  echo "Old chromosome: $OLD_CHR"
  NEW_CHR=$(echo "$line" | cut -f 2)
  echo "New chromosome: $NEW_CHR"
  sed -i "s/^${OLD_CHR}\b/${NEW_CHR}/" mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree.map
done < /mnt/netapp2/Store_csebdjgl/reference_genomes/lynx_pardinus_mLynPar1.3/mLynPar1.3.autosomes_numbers.txt

# Transform ped/map to bed/bim/fam and exclude samples with very low coverage (<0.1x)
awk '$8 < 0.1' <(sed 's/,/./' mendel_errors/pedigree_epil_medcov_gp_don_lib3c_lib4_lib5_KING_complete.txt) | awk '{print "0\t"$2}' > mendel_errors/samples_exclude_01x_pedigree.txt 
plink --file mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree --make-bed --out mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree --allow-extra-chr --remove mendel_errors/samples_exclude_01x_pedigree.txt 

```

Calculate mendelian inconsistencies with KING, across 476 parent-offspring pairs and 177 trios, and 249 full-sibling pairs:
```bash
# PER SAMPLE:
/mnt/netapp1/Store_CSIC/home/csic/eye/lmf/king -b mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree.bed --bysample --bySNP --prefix

# per SNP 
echo -e "NErr_filter\tTrio_N_snps_kept\tTrio_percentage_kept\tPO_N_snps_kept\tPO_percentage_kept" > mendel_errors/mendel_errors_SNPs_filters_nerrors.txt
for n_errors in 0 1 2 3 4 5 7 10; do
  echo "Processing filter $n_errors"

  N_SNPS_TRIO=$(cut -f19 -d' ' mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree.bySNP.txt | tail -n+2 | awk -v error="$n_errors" '$1 <= error' | wc -l)
  PERCENTAGE_TRIO=$(echo "scale=4; ${N_SNPS_TRIO}/1259112*100" | bc)
  N_SNPS_PO=$(cut -f14 -d' ' mendel_errors/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes_phased.freqs.pedigree.bySNP.txt | tail -n+2 | awk -v error="$n_errors" '$1 <= error' | wc -l)
  PERCENTAGE_PO=$(echo "scale=4; ${N_SNPS_PO}/1259112*100" | bc)
  echo -e "${n_errors}\t${N_SNPS_TRIO}\t${PERCENTAGE_TRIO}\t${N_SNPS_PO}\t${PERCENTAGE_PO}%" >> mendel_errors/mendel_errors_SNPs_filters_nerrors.txt

done
```

| NErr_filter | Trio_N_snps_kept | Trio_percentage_kept | PO_N_snps_kept | PO_percentage_kept |
|:-----------:|:----------------:|:--------------------:|:--------------:|:------------------:|
| 0           | 1194324          | 94.85%               | 1203895        | 95.61%             |
| 1           | 1238462          | 98.35%               | 1231678        | 97.82%             |
| 2           | 1247137          | 99.04%               | 1241029        | 98.56%             |
| 3           | 1251093          | 99.36%               | 1245872        | 98.94%             |
| 4           | 1253895          | 99.58%               | 1248867        | 99.18%             |
| 5           | 1255471          | 99.71%               | 1250875        | 99.34%             |
| 7           | 1257109          | 99.84%               | 1253503        | 99.55%             |
| 10          | 1258249          | 99.93%               | 1255991        | 99.75%             |

## Running ADMIXTURE to determine genomic ancestry

```bash
# LD thinning
plink --file admixture/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs --allow-extra-chr --set-missing-var-ids @:#  --indep-pairwise 50 10 0.2 --out admixture/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs   
plink --file admixture/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs --allow-extra-chr --make-bed --exclude admixture/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs.prune.out --out admixture/epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs_pruned

admixture epil_medcov_gp_don_lib3c_lib4_lib5_refpanel_autosomes.freqs_pruned.bed 2
```

