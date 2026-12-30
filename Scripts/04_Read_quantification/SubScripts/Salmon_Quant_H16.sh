#!/bin/bash
#SBATCH --job-name=Salmon_Quant_H16
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=24
#SBATCH --mem=32G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 
# Loading modules
############################################################################## 

module load salmon/1.8.0

############################################################################## 

# Run Salmon quantification
salmon quant --threads 24              --geneMap /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.annotation.gtf              --targets /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa              --gencode              --libType A              --gcBias              --seqBias              --alignments "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H16.Aligned.toTranscriptome.out.bam"              --output "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Quantified_Reads/H16_quant"

