#!/bin/bash
#SBATCH --job-name=Var_call_pre_processing_H17
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=12
#SBATCH --mem=35G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 
# Loading modules
############################################################################## 

module load samtools/1.17
module load picard-tools/2.27.2
module load gatk/4.4.0.0

############################################################################## 

# Set sample directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment

(samtools view -H H17.Aligned.sortedByCoord.out.bam; samtools view H17.Aligned.sortedByCoord.out.bam| grep -w 'NH:i:1')   |samtools view -Sb - > H17.Aligned.sortedByCoord.uniq.bam

samtools index H17.Aligned.sortedByCoord.uniq.bam

# Assign read groups
AddOrReplaceReadGroups CREATE_INDEX=True                        RGPL=illumina                        RGSM="GM12878"                        RGPU="machine"                        RGLB="library"                        RGID="H17"                        I="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H17.Aligned.sortedByCoord.uniq.bam"                        O="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.bam"

cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results

# Hard-clip splicing intervals
gatk SplitNCigarReads -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa                       --refactor-cigar-string                       -I "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.bam"                       -O "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.HardClipped.bam"

# Recalibrate base scores
gatk BaseRecalibrator -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa                       -I 01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.HardClipped.bam                       --known-sites /project/meadlab/shared/01__Resources/03__VarCalling/resources-broad-hg38-v0-1000G_phase1.snps.high_confidence.hg38.vcf                       -O 01_Variant_calling_pre_processing/H17.recal_data.table

              
gatk ApplyBQSR               -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa               -I "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.HardClipped.bam"               --bqsr-recal-file "01_Variant_calling_pre_processing/H17.recal_data.table"               -O "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam"

samtools index "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam"

# Remove intermediate files
rm -rf "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.bam"
rm -rf "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.bam.bai"
rm -rf "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.bam"
rm -rf "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.bai"
rm -rf "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.HardClipped.bam"
rm -rf "01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.HardClipped.bam.bai"
rm -rf "01_Variant_calling_pre_processing/H17.recal_data.table"

