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

##############################################################################
# Creating libraries file
##############################################################################

# Define folders
Run_post_alignment_folder="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing"

mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling"

##############################################################################
# Code to create CellRanger scripts iterations
############################################################################## 

# Create a script for running TrimGalore
generate_var_call_script() {
    local sample="$1"
    local script_title="$2"

    cat <<EOF > "$script_title"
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

############################################################################## 
# Loading modules
############################################################################## 

module load gatk/4.4.0.0

############################################################################## 

# Haplotypecaller
gatk HaplotypeCaller -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa \
             -I "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.BaseScoreRecab.HardClipped.bam" \
             -O "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/${sample}.g.vcf.gz" \
             -ERC GVCF \
             --max-reads-per-alignment-start 0 \
             --disable-read-filter NotDuplicateReadFilter \
             -G StandardAnnotation \
             -G AS_StandardAnnotation \
             -G StandardHCAnnotation
             
EOF
}

##############################################################################
# Running CellRanger scripts iterations
############################################################################## 

mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/02_Variant_calling/01_HaplotypeCaller/SubScripts"
rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/02_Variant_calling/01_HaplotypeCaller/SubScripts/*"
mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/02_Variant_calling/01_HaplotypeCaller/SubScripts/Reports"

mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling"

# Loop over folders
# Iterate over fastq files in the folder
for post_alignment_file in "$Run_post_alignment_folder"/*.Aligned.sortedByCoord.RGAssigned.DupMarked.BaseScoreRecab.HardClipped.bam; do
    # Extract sample name from the fastq file
    sample_name=$(basename "$post_alignment_file" .Aligned.sortedByCoord.RGAssigned.DupMarked.BaseScoreRecab.HardClipped.bam)
        
    # Generate and run TrimGalore script
    generate_var_call_script "$sample_name" "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/02_Variant_calling/01_HaplotypeCaller/SubScripts/Variant_calling_${sample_name}.sh"
done

# Iterate over fastq files in the folder
for post_alignment_file in "$Run_post_alignment_folder"/*.Aligned.sortedByCoord.RGAssigned.DupMarked.BaseScoreRecab.HardClipped.bam; do
    # Extract sample name from the fastq file
    sample_name=$(basename "$post_alignment_file" .Aligned.sortedByCoord.RGAssigned.DupMarked.BaseScoreRecab.HardClipped.bam)

    cd "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/02_Variant_calling/01_HaplotypeCaller/SubScripts"

    # Submit the generated script to SLURM
    sbatch "Variant_calling_${sample_name}.sh"
done
