#!/bin/bash
#SBATCH --job-name=Trimming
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
Run_folder="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ"

folders=($Run_folder)

##############################################################################
# Code to create CellRanger scripts iterations
############################################################################## 

# Create a script for running TrimGalore
generate_trim_galore_script() {
    local R1="$1"
    local R2="$2"
    local sample="$3"
    local script_title="$4"

    cat <<EOF > "$script_title"
#!/bin/bash
#SBATCH --job-name=Trimming_${sample}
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
trim_galore "$R1" "$R2" \
            -j 2 \
            -q 20 \
            --paired \
            -o /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed \

# Run QC
fastqc --threads 4 \
           -o /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed/QC \
           /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed/$sample*

EOF
}

##############################################################################
# Running CellRanger scripts iterations
############################################################################## 

mkdir -p rm -r /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming/Reports
rm -r /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming/Reports/*

find /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming -name "*.tar.gz" -exec rm -r {} \;

mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed
mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed/QC

mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming/SubScripts"
rm -r /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming/SubScripts/*
mkdir -p "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming/SubScripts/Reports"

# Array to store job IDs
declare -a job_ids

for fastq_file in "$Run_folder"/*_R1_001.fastq.gz; do
    # Extract sample name from the fastq file
    sample_name=$(basename "$fastq_file" | sed -E 's/_R[0-9]+_001\.fastq\.gz//')
    fq1=${sample_name}_R1_001.fastq.gz
    fq2=${sample_name}_R2_001.fastq.gz

    # Generate and run TrimGalore script
    generate_trim_galore_script "$fq1" "$fq2" "$sample_name" "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming/SubScripts/01_TrimGalore_${sample_name}.sh"
done

for fastq_file in "$Run_folder"/*_R1_001.fastq.gz; do
    # Extract sample name from the fastq file
    sample_name=$(basename "$fastq_file" | sed -E 's/_R[0-9]+_001\.fastq\.gz//')

    cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming/SubScripts

    # Submit the generated script to SLURM and store the job ID
    job_id=$(sbatch "01_TrimGalore_${sample_name}.sh" | awk '{print $4}')
    job_ids+=($job_id)
done

# Wait for all jobs to finish before proceeding
dependency_expression=$(IFS=, ; echo "${job_ids[*]}")

final_job_command="multiqc -f -o /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed/QC /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/FASTQ_Trimmed/QC/."

# Submit the job and get its job ID
last_job_id=$(sbatch --dependency=afterany:"$dependency_expression" --wrap "$final_job_command" | awk '/Submitted batch job/{print $NF}')

# Write the job ID to a file
echo "$last_job_id" > /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/01_Alignment/02_Trimming/job_id.txt