#!/bin/bash
#SBATCH --job-name=fpkm
#SBATCH --output=Report-%x.%j.out
#SBATCH --error=Report-%x.%j.err
#SBATCH --time=48:00:00
#SBATCH --ntasks=18
#SBATCH --mem=600G
#SBATCH --partition=long
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

# Change to the directory containing the Singularity container
cd /project/meadlab/shared/01__Resources/01__Singularity_Containers/RStudio

# Run the Singularity container with the specified options
apptainer exec \
    -B $TMPDIR:/tmp \
    -B /project/meadlab \
    -B /project/Wellcome_Discovery \
    /project/meadlab/shared/01__Resources/01__Singularity_Containers/RStudio/RStudio_v4.4.1/RStudio_v4.4.1.sif \
    Rscript /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/02_Variant_calling/03_VCF_analysis/01_FPKM_calculation.R
