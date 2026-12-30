#!/bin/bash
#SBATCH --job-name=fpkm
#SBATCH --output=Report-%x.%j.out
#SBATCH --error=Report-%x.%j.err
#SBATCH --time=48:00:00
#SBATCH --ntasks=1
#SBATCH --mem=200G
#SBATCH --partition=long
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

set -euo pipefail
export ROOT=${ROOT:-/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall}
script="$ROOT/Scripts/02_Variant_calling/03_VCF_analysis/01_FPKM_calculation.R"
img=/project/meadlab/shared/01__Resources/01__Singularity_Containers/RStudio/RStudio_v4.4.1/RStudio_v4.4.1.sif
exec apptainer exec -B /project/meadlab "${SIF:-$img}" Rscript --vanilla "$script"
