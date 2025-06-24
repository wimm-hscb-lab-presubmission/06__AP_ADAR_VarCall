#!/bin/bash
#SBATCH --job-name=Trimming_H18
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

module load python-base/3.11.3
module load python-cbrg/202501
module load trim_galore/0.6.10
module load fastqc/0.11.9

############################################################################## 

# Set working directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ

# Run TrimGalore
trim_galore "H18_R1_001.fastq.gz" "H18_R2_001.fastq.gz"             -j 2             -q 20             --paired             -o /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed 
# Run QC
fastqc --threads 4            -o /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed/QC            /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed/H18*

