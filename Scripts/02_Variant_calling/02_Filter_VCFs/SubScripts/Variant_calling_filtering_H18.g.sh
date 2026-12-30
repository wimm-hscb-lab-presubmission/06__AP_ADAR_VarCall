#!/bin/bash
#SBATCH --job-name=Var_call_H18.g
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=24:00:00
#SBATCH --ntasks=12
#SBATCH --mem=40G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk
set -euo pipefail

module load gatk/4.4.0.0

# NOTE: VariantFiltration expects a VCF from GenotypeGVCFs, not a gVCF.
# If you truly want to filter a single-sample VCF, make sure the input is H18.g.vcf.gz.

INPUT_VCF="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H18.g.vcf.gz"
OUTPUT_VCF="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H18.g.filtered.vcf.gz"
REF="/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa"

gatk VariantFiltration \
  -R "$REF" \
  -V "$INPUT_VCF" \
  --cluster-window-size 35 --cluster-size 3 \
  --filter-name FS --filter-expression "FS > 30.0" \
  --filter-name QD --filter-expression "QD < 2.0" \
  -O "$OUTPUT_VCF"
