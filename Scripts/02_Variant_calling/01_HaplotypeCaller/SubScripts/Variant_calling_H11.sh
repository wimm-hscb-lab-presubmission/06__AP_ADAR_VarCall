#!/bin/bash
#SBATCH --job-name=Var_call_H11
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=24:00:00
#SBATCH --ntasks=12
#SBATCH --mem=40G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 
# Loading modules
############################################################################## 

module load gatk/4.4.0.0

############################################################################## 

# Haplotypecaller
gatk HaplotypeCaller -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa              -I "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H11.Aligned.sortedByCoord.RGAssigned.DupMarked.BaseScoreRecab.HardClipped.bam"              -O "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H11.g.vcf.gz"              -ERC GVCF              --max-reads-per-alignment-start 0              --disable-read-filter NotDuplicateReadFilter              -G StandardAnnotation              -G AS_StandardAnnotation              -G StandardHCAnnotation
             
