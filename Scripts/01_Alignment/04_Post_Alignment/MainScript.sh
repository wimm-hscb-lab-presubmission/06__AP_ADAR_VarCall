#!/bin/bash
#SBATCH --job-name=Var_call_pre_processing
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

##############################################################################
# Creating libraries file
##############################################################################

# Define folders
Run_aligned_folder="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment"

mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing"

##############################################################################
# Code to create CellRanger scripts iterations
############################################################################## 

# Create a script for running TrimGalore
generate_var_call_pre_processing_script() {
    local sample="$1"
    local script_title="$2"

    cat <<EOF > "$script_title"
#!/bin/bash
#SBATCH --job-name=Var_call_pre_processing_${sample}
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

module load samtools/1.17
module load picard-tools/2.27.2
module load gatk/4.4.0.0

############################################################################## 

# Set sample directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results

# Assign read groups
AddOrReplaceReadGroups CREATE_INDEX=True \
                       SORT_ORDER=queryname \
                       RGPL=illumina \
                       RGSM="$sample" \
                       RGPU="$sample" \
                       RGLB="$sample" \
                       RGID="$sample" \
                       I="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/${sample}.Aligned.sortedByCoord.out.bam" \
                       O="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/${sample}.Aligned.sortedByName.RGAssigned.bam"

# Mark and remove duplicates
MarkDuplicates CREATE_INDEX=True \
               I="01_Variant_calling_pre_processing/${sample}.Aligned.sortedByName.RGAssigned.bam" \
               O="01_Variant_calling_pre_processing/${sample}.Aligned.sortedByName.RGAssigned.DupMarked.bam" \
               M="01_Variant_calling_pre_processing/${sample}.Aligned.sortedByName.RGAssigned.DupMarked.metrics.txt" \
               REMOVE_DUPLICATES=False

# Sort by coordiates
samtools sort    "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByName.RGAssigned.DupMarked.bam" \
              -o "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.bam" \
              -@ 12

# Index BAM
samtools index "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.bam"

# Hard-clip splicing intervals
gatk SplitNCigarReads -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa \
                      -I "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.bam" \
                      -O "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bam"

# Recalibrate base scores
gatk BaseRecalibrator \
              -I "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bam" \
              -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa \
              --known-sites /project/meadlab/shared/01__Resources/03__VarCalling/resources-broad-hg38-v0-1000G_phase1.snps.high_confidence.hg38.vcf \
              --known-sites /project/meadlab/shared/01__Resources/03__VarCalling/resources-broad-hg38-v0-Mills_and_1000G_gold_standard.indels.hg38.vcf \
              -O "01_Variant_calling_pre_processing/${sample}.recal_data.table"
              
gatk ApplyBQSR \
              -R /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa \
              -I "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bam" \
              --bqsr-recal-file "01_Variant_calling_pre_processing/${sample}.recal_data.table" \
              -O "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.BaseScoreRecab.HardClipped.bam"
                      
# Remove intermediate files
rm -rf "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByName.RGAssigned.bam"
rm -rf "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByName.RGAssigned.DupMarked.bam"
#rm -rf "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByName.RGAssigned.DupMarked.metrics.txt"
rm -rf "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.bam"
rm -rf "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.bam.bai"
rm -rf "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bam"
rm -rf "01_Variant_calling_pre_processing/${sample}.Aligned.sortedByCoord.RGAssigned.DupMarked.HardClipped.bai"
rm -rf "01_Variant_calling_pre_processing/${sample}.recal_data.table"

EOF
}

##############################################################################
# Running CellRanger scripts iterations
############################################################################## 

mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment/Reports
rm -r /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment/Reports/*

find /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment -name "*.tar.gz" -exec rm -r {} \;

mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment/SubScripts"
rm -r /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment/SubScripts/*
mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment/SubScripts/Reports"

mkdir -p "/project/meadlab/shared/02__Projects/03__JMML_cDC/Data/BulkRNASeq/Bulk_Run_20210618/01_Variant_calling_pre_processing"

# Array to store job IDs
declare -a job_ids

# Loop over folders
# Iterate over fastq files in the folder
for alignment_file in "$Run_aligned_folder"/*.Aligned.sortedByCoord.out.bam; do

    # Extract sample name from the fastq file
    sample_name=$(basename "$alignment_file" .Aligned.sortedByCoord.out.bam)
        
    # Generate and run TrimGalore script
    generate_var_call_pre_processing_script "$sample_name" "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment/SubScripts/01_Variant_calling_pre_processing_${sample_name}.sh"

done


# Loop over folders
# Iterate over fastq files in the folder
for alignment_file in "$Run_aligned_folder"/*.Aligned.sortedByCoord.out.bam; do

    # Extract sample name from the fastq file
    sample_name=$(basename "$alignment_file" .Aligned.sortedByCoord.out.bam)

    cd "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment/SubScripts"

    # Submit the generated script to SLURM
    job_id=$(sbatch "01_Variant_calling_pre_processing_${sample_name}.sh" | awk '{print $4}')
    job_ids+=($job_id)

done

# Wait for all jobs to finish before proceeding
dependency_expression=$(IFS=, ; echo "${job_ids[*]}")

final_job_command="echo finished!"

# Submit the job and get its job ID
last_job_id=$(sbatch --dependency=afterany:"$dependency_expression" --wrap "$final_job_command" | awk '/Submitted batch job/{print $NF}')

# Write the job ID to a file
echo "$last_job_id" > /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/04_Post_Alignment/job_id.txt


