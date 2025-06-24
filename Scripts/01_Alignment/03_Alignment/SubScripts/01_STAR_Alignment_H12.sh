#!/bin/bash
#SBATCH --job-name=STAR_Alignment_H12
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

module load STAR/2.7.3a
module load samtools/1.17
module load python-base/3.11.3
module load python-cbrg/202501

############################################################################## 

# Set sample directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed

# Align reads (Need to specify full FASTQ paths for STAR)
STAR --runThreadN 12      --genomeDir /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/02__STAR_Genome_Index/149bp/Gencode_v47      --readFilesIn "H12_R1_001_val_1.fq.gz" "H12_R2_001_val_2.fq.gz"      --readFilesCommand zcat      --outFileNamePrefix "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H12."      --outSAMtype BAM SortedByCoordinate
                              
# Index BAM
samtools index "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H12.Aligned.sortedByCoord.out.bam"

# Mapping QC
samtools stats -@ 12 "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H12.Aligned.sortedByCoord.out.bam" > "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/QC/H12.Aligned.sortedByCoord.out.bam.samtools_stats.txt"

# Remove intermediate files
rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H12.SJ.out.tab"
rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H12.Log.progress.out"
rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H12.Log.out"
rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H12._STARtmp"

