#!/bin/bash
#SBATCH --job-name=VCF_SNP_compression
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=4
#SBATCH --mem=10G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

##############################################################################
# Loading modules
##############################################################################

module load bcftools/1.17

##############################################################################

output_dir="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/03_VCF_with_only_SNPs"
mkdir -p $output_dir

# Set working directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/Merged_VCFs

files=(ADARonly_joint_output.vcf PCBP2_FLAG_ADARmut_joint_output.vcf PCBP2_FLAG_ADARwt_joint_output.vcf)

for file in "${files[@]}"; do
    # Check if the file exists
    if [ -f "$file" ]; then
        echo "Processing $file..."
         # Filter the VCF file to retain only SNPs
         bcftools norm -m -both -Oz "$file" -o "${output_dir}/${file%.vcf}_decomposed.vcf"
         bcftools norm --atomize -Oz "${output_dir}/${file%.vcf}_decomposed.vcf" -o "${output_dir}/${file%.vcf}_atomized.vcf"
         # Retain only SNPs and compress the output
         bcftools view -i 'TYPE="snp"' "${output_dir}/${file%.vcf}_atomized.vcf" -o "${output_dir}/${file%.vcf}_snps.vcf"
         rm -rf "${output_dir}/${file%.vcf}_decomposed.vcf"
         rm -rf "${output_dir}/${file%.vcf}_atomized.vcf"
    else
        echo "File $file does not exist. Skipping."
        continue
    fi
done

# This decomposes multiallelic sites, atomises MNPs and retains only SNPs in the VCF files.