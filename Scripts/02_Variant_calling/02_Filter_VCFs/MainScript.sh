#!/bin/bash
#SBATCH --job-name=Var_call
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=24:00:00
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

set -euo pipefail

##############################################################################
# Paths
##############################################################################
VCF_FOLDER="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling"
SUBSCRIPTS_DIR="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/02_Variant_calling/02_Filter_VCFs/SubScripts"

mkdir -p "$VCF_FOLDER"
mkdir -p "$SUBSCRIPTS_DIR/Reports"

# clear old subscripts (DON'T quote the glob)
rm -f $SUBSCRIPTS_DIR/* 2>/dev/null || true

##############################################################################
# Script generator
##############################################################################
generate_var_call_script() {
    local sample="$1"
    local script_path="$2"

    cat > "$script_path" <<'EOS'
#!/bin/bash
#SBATCH --job-name=Var_call_${sample}
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=24:00:00
#SBATCH --ntasks=12
#SBATCH --mem=40G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk
set -euo pipefail

module load gatk/4.4.0.0

# NOTE: VariantFiltration expects a VCF from GenotypeGVCFs, not a gVCF.
# If you truly want to filter a single-sample VCF, make sure the input is ${sample}.vcf.gz.

INPUT_VCF="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/${sample}.vcf.gz"
OUTPUT_VCF="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/${sample}.filtered.vcf.gz"
REF="/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa"

gatk VariantFiltration \
  -R "$REF" \
  -V "$INPUT_VCF" \
  --cluster-window-size 35 --cluster-size 3 \
  --filter-name FS --filter-expression "FS > 30.0" \
  --filter-name QD --filter-expression "QD < 2.0" \
  -O "$OUTPUT_VCF"
EOS

    # Replace the heredoc placeholders for ${sample} after writing
    sed -i "s/\${sample}/$sample/g" "$script_path"
}

##############################################################################
# Generate per-sample scripts
##############################################################################
# Prefer iterating actual VCFs; change pattern if your files are indeed *.g.vcf.gz
shopt -s nullglob
for vcf in "$VCF_FOLDER"/*.vcf.gz; do
    sample_name=$(basename "$vcf" .vcf.gz)
    generate_var_call_script "$sample_name" "$SUBSCRIPTS_DIR/Variant_calling_filtering_${sample_name}.sh"
done

##############################################################################
# Submit jobs
##############################################################################
cd "$SUBSCRIPTS_DIR"
for script in Variant_calling_filtering_*.sh; do
    [ -e "$script" ] || { echo "No scripts to submit."; exit 0; }
    sbatch "$script"
done
