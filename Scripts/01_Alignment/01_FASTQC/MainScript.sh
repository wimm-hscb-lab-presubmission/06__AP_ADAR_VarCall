#!/bin/bash
#SBATCH --job-name=FQ_QC
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

##############################################################################

# Create necessary directories
mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ/QC

# Remove old QC files
rm -rf /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ/QC/*

# Run FASTQC
echo "Running FASTQC..."
fastqc_job_id=$(sbatch --parsable /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/01_FASTQC/SubScripts/01_FASTQC.sh)

# Check if FASTQC job submission was successful
if [ -z "$fastqc_job_id" ]; then
  echo "Failed to submit FASTQC job."
  exit 1
fi

echo "FASTQC job submitted with Job ID: $fastqc_job_id"

# Submit MULTIQC job with dependency on FASTQC job
echo "Running MULTIQC..."
multiqc_job_id=$(sbatch --parsable --dependency=afterany:${fastqc_job_id} /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/01_FASTQC/SubScripts/02_MULTIQC.sh)

# Check if MULTIQC job submission was successful
if [ -z "$multiqc_job_id" ]; then
  echo "Failed to submit MULTIQC job."
  exit 1
fi

echo "MULTIQC job submitted with Job ID: $multiqc_job_id"

# Clean up old reports and tar.gz files
rm -rf /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/01_FASTQC/Reports/*
find /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/01_FASTQC -name "*.tar.gz" -exec rm -rf {} \;

echo "Cleanup complete."