#!/bin/bash
#SBATCH --job-name=Var_call_pre_processing_H12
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
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results

# Assign read groups
AddOrReplaceReadGroups CREATE_INDEX=True                        SORT_ORDER=queryname                        RGPL=illumina                        RGSM="H12"                        RGPU="H12"                        RGLB="H12"                        RGID="H12"                        I="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H12.Aligned.sortedByCoord.out.bam"                        O="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H12.Aligned.sortedByName.RGAssigned.bam"

# Mark and remove duplicates
MarkDuplicates CREATE_INDEX=True                I="01_Variant_calling_pre_processing/H12.Aligned.sortedByName.RGAssigned.bam"                O="01_Variant_calling_pre_processing/H12.Aligned.sortedByName.RGAssigned.DupMarked.bam"                M="01_Variant_calling_pre_processing/H12.Aligned.sortedByName.RGAssigned.DupMarked.metrics.txt"                REMOVE_DUPLICATES=False

# Sort by coordiates
samtools sort    "01_Variant_calling_pre_processing/H12.Aligned.sortedByName.RGAssigned.DupMarked.bam"               -o "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.bam"               -@ 12

# Index BAM
samtools index "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.bam"

# Hard-clip splicing intervals
gatk SplitNCigarReads -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa                       -I "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.bam"                       -O "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bam"

# Recalibrate base scores
gatk BaseRecalibrator               -I "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bam"               -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa               --known-sites /project/meadlab/shared/01__Resources/03__VarCalling/resources-broad-hg38-v0-1000G_phase1.snps.high_confidence.hg38.vcf               --known-sites /project/meadlab/shared/01__Resources/03__VarCalling/resources-broad-hg38-v0-Mills_and_1000G_gold_standard.indels.hg38.vcf               -O "01_Variant_calling_pre_processing/H12.recal_data.table"
              
gatk ApplyBQSR               -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa               -I "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bam"               --bqsr-recal-file "01_Variant_calling_pre_processing/H12.recal_data.table"               -O "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.BaseScoreRecab.HardClipped.bam"
                      
# Remove intermediate files
rm -rf "01_Variant_calling_pre_processing/H12.Aligned.sortedByName.RGAssigned.bam"
rm -rf "01_Variant_calling_pre_processing/H12.Aligned.sortedByName.RGAssigned.DupMarked.bam"
#rm -rf "01_Variant_calling_pre_processing/H12.Aligned.sortedByName.RGAssigned.DupMarked.metrics.txt"
rm -rf "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.bam"
rm -rf "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.bam.bai"
rm -rf "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bam"
rm -rf "01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bai"
rm -rf "01_Variant_calling_pre_processing/H12.recal_data.table"

