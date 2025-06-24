#!/bin/bash
#SBATCH --job-name=FASTQC
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=4
#SBATCH --mem=2G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 

# Load module
module load fastqc/0.11.9

##############################################################################

# Define folders
FASTQ_folder="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ"

folders=($FASTQ_folder)

# Run FastQC in a loop
fastqc --threads 4 \
        -o /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ/QC \
        "${folders}/"*


