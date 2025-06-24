#!/bin/bash
#SBATCH --job-name=MULTIQC
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 

# Load module
module load python-base/3.11.3
module load python-cbrg/202501

##############################################################################

multiqc /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ/QC/. -o /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ/QC/
