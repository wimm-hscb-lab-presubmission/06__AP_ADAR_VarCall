#!/bin/bash
#SBATCH --job-name=STAR_Alignment
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 
# Loading modules
############################################################################## 

module load python-base/3.11.3
module load python-cbrg/202501

##############################################################################
# Creating libraries file
##############################################################################

# Define folders
Run_trimmed_folder="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed"

##############################################################################
# Code to create CellRanger scripts iterations
############################################################################## 

# Create a script for running TrimGalore
generate_alignment_script() {
    local fq1="$1"
    local fq2="$2"
    local sample="$3"
    local script_title="$4"

    cat <<EOF > "$script_title"
#!/bin/bash
#SBATCH --job-name=STAR_Alignment_${sample}
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=12
#SBATCH --mem=80G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 
# Loading modules
############################################################################## 

module load STAR/2.7.11a
module load samtools/1.17
module load python-base/3.11.3
module load python-cbrg/202501

############################################################################## 

# Set sample directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed

# Align reads (Need to specify full FASTQ paths for STAR)
STAR --runThreadN 12 \
     --twopassMode Basic \
     --genomeDir /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/02__STAR_Genome_Index/150bp/Gencode_v47 \
     --readFilesIn "$fq1" "$fq2" \
     --readFilesCommand zcat \
     --outFilterMismatchNmax 999 \
     --alignSJoverhangMin 8 \
     --alignSJDBoverhangMin 1 \
     --outFilterMismatchNoverLmax 0.04 \
     --outSAMtype BAM SortedByCoordinate \
     --limitBAMsortRAM 30000000000 \
     --outFileNamePrefix "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/${sample}." \
     --quantTranscriptomeBan IndelSoftclipSingleend \
     --quantMode TranscriptomeSAM GeneCounts
                              
# Index BAM
samtools index "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/${sample}.Aligned.sortedByCoord.out.bam"

# Mapping QC
samtools stats -@ 12 "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/${sample}.Aligned.sortedByCoord.out.bam" > "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/QC/${sample}.Aligned.sortedByCoord.out.bam.samtools_stats.txt"

# Remove intermediate files
rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/${sample}.Log.progress.out"
rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/${sample}.Log.out"
rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/${sample}._STARtmp"


rm -rf "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/${sample}.SJ.out.tab"

EOF
}

##############################################################################
# Running CellRanger scripts iterations
##############################################################################

mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment/Reports
rm -r /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment/Reports/*

find /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment -name "*.tar.gz" -exec rm -r {} \;

mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment/SubScripts
rm -r /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment/SubScripts/*
mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment/SubScripts/Reports

mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment"
mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/QC"

# Array to store job IDs
declare -a job_ids

# Loop over folders
# Iterate over fastq files in the folder
for fastq_file in "$Run_trimmed_folder"/*_R1_001_val_1.fq.gz; do

    # Extract sample name from the fastq file
    sample_name=$(basename "$fastq_file" | sed -E 's/_R[0-9]+_001_val_1\.fq\.gz//')
    fq1=${sample_name}_R1_001_val_1.fq.gz
    fq2=${sample_name}_R2_001_val_2.fq.gz
        
    # Generate and run TrimGalore script
    generate_alignment_script "$fq1" "$fq2" "$sample_name" "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment/SubScripts/01_STAR_Alignment_${sample_name}.sh"

done

# Iterate over fastq files in the folder
for fastq_file in "$Run_trimmed_folder"/*_R1_001_val_1.fq.gz; do
    # Extract sample name from the fastq file
    sample_name=$(basename "$fastq_file" | sed -E 's/_R[0-9]+_001_val_1\.fq\.gz//')
       
    cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment/SubScripts

    # Submit the generated script to SLURM and store the job ID
    job_id=$(sbatch "01_STAR_Alignment_${sample_name}.sh" | awk '{print $4}')
    job_ids+=($job_id)

done

# Wait for all jobs to finish before proceeding
dependency_expression=$(IFS=, ; echo "${job_ids[*]}")

final_job_command="multiqc -f -o /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/QC /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/."

# Submit the job and get its job ID
last_job_id=$(sbatch --dependency=afterany:"$dependency_expression" --wrap "$final_job_command" | awk '/Submitted batch job/{print $NF}')

# Write the job ID to a file
echo "$last_job_id" > /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/03_Alignment/job_id.txt

