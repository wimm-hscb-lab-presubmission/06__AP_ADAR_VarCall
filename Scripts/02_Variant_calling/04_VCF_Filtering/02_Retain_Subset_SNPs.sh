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

# Set working directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/03_VCF_with_only_SNPs

files=(
  ADARonly_joint_output_snps.vcf
  PCBP2_FLAG_ADARmut_joint_output_snps.vcf
  PCBP2_FLAG_ADARwt_joint_output_snps.vcf
)

for file in "${files[@]}"; do
  [[ -f $file ]] || { echo "Skip: $file not found" >&2; continue; }
  echo "Filtering $file …"

  out="${file%.vcf}_AG_TC_only.vcf"   # bgzipped output

  bcftools view \
    -v snps \
    -i '(REF="A" && ALT="G") || (REF="T" && ALT="C")' \
    -Oz -o "$out" "$file"

  bcftools index -t "$out"               # tabix index (optional)
done