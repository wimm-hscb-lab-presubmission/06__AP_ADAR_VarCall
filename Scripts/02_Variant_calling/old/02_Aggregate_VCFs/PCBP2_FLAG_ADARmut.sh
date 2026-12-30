#!/bin/bash
#SBATCH --job-name=VCF_merging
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

module load gatk/4.4.0.0

############################################################################## 

# Set working directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling
mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/Merged_VCFs

# Create variant database
gatk CombineGVCFs \
   -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa \
   --variant H10.g.vcf.gz \
   --variant H11.g.vcf.gz \
   --variant H12.g.vcf.gz \
   -O Merged_VCFs/PCBP2_FLAG_ADARmut.g.vcf.gz \
   -G StandardAnnotation \
   -G AS_StandardAnnotation \
   -G StandardHCAnnotation
                      
                


