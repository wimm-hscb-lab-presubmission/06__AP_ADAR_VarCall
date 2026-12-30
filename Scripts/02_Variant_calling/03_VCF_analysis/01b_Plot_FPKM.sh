#!/usr/bin/env bash
#SBATCH --job-name=Plot_FPKM
#SBATCH --output=Report-%x.%j.out
#SBATCH --error=Report-%x.%j.err
#SBATCH --time=00:20:00
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --partition=short
set -euo pipefail

export ROOT=${ROOT:-/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall}
dir=${SLURM_SUBMIT_DIR:-$PWD}
if [[ ! -f "$dir/01b_Plot_FPKM.R" ]]; then
  dir="$ROOT/Scripts/02_Variant_calling/03_VCF_analysis"
fi

img=/project/meadlab/shared/01__Resources/01__Singularity_Containers/RStudio/RStudio_v4.4.1/RStudio_v4.4.1.sif
exec apptainer exec -B /project/meadlab "${SIF:-$img}" Rscript --vanilla "$dir/01b_Plot_FPKM.R" "$@"
