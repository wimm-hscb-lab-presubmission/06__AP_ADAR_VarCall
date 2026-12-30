#!/bin/bash
#SBATCH --job-name=VCF_Convert2Annovar
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=24:00:00
#SBATCH --ntasks=4
#SBATCH --mem=10G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

##############################################################################
# Loading modules
##############################################################################

module load annovar/20230914

##############################################################################

output_dir="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/04_Annotated_VCFs"
mkdir -p $output_dir

files=$(find "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/03_VCF_with_only_SNPs" -type f -name '*joint_output_snps_AG_TC_only.vcf')

for file in $files; do
    echo "Processing $file ..."
    # Convert VCF to ANNOVAR input format
    convert2annovar.pl -includeinfo -format vcf4 "$file" -outfile "${output_dir}/${file%.vcf*}.avinput"
done