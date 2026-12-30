#!/bin/bash
#SBATCH --job-name=Salmon_Quant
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

module load salmon/1.8.0

##############################################################################
# Define directories and files
##############################################################################

# Define the directory containing STAR output BAM files
STAR_output_dir="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment"

# Define the directory for Salmon output
Salmon_output_dir="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Quantified_Reads"

##############################################################################
# Function to create Salmon quantification scripts
############################################################################## 

generate_salmon_script() {
    local bam_file="$1"
    local sample="$2"
    local script_title="$3"

    # Determine gene map and transcriptome based on sample name
    if [[ "$sample" == *mORG* ]]; then
        gene_map="/project/meadlab/shared/01__Resources/02__Genomes/02__Mouse/01__mm39/01__GENCODE/v36/01__Reference_Genome/Gencode.v36.mm39.annotation.gtf"
        transcriptome="/project/meadlab/shared/01__Resources/02__Genomes/02__Mouse/01__mm39/01__GENCODE/v36/01__Reference_Genome/Gencode.v36.mm39.transcripts.fa"
    else
        gene_map="/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.annotation.gtf"
        transcriptome="/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.primary_assembly.U2AF1_masking.genome.fa"
    fi

    cat <<EOF > "$script_title"
#!/bin/bash
#SBATCH --job-name=Salmon_Quant_${sample}
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=24
#SBATCH --mem=32G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 
# Loading modules
############################################################################## 

module load salmon/1.8.0

############################################################################## 

# Run Salmon quantification
salmon quant --threads 24 \
             --geneMap $gene_map \
             --targets $transcriptome \
             --gencode \
             --libType A \
             --gcBias \
             --seqBias \
             --alignments "$bam_file" \
             --output "$Salmon_output_dir/${sample}_quant"

EOF
}

##############################################################################
# Running Salmon quantification scripts iterations
##############################################################################

mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/04_Read_quantification/Reports
rm -rf /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/04_Read_quantification/Reports/*

find /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/04_Read_quantification -name "*.tar.gz" -exec rm -r {} \;

mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/04_Read_quantification/SubScripts
rm -rf /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/04_Read_quantification/SubScripts/*
mkdir -p /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/04_Read_quantification/SubScripts/Reports

mkdir -p "$Salmon_output_dir"
mkdir -p "${Salmon_output_dir}/QC"

# Array to store job IDs
declare -a job_ids

# Iterate over BAM files in the STAR output directory
for bam_file in "$STAR_output_dir"/*.Aligned.toTranscriptome.out.bam; do
    # Extract sample name from the BAM file
    sample_name=$(basename "$bam_file" | sed -E 's/\.Aligned\.toTranscriptome\.out\.bam//')
    
    # Generate and run Salmon quantification script
    script_path="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/04_Read_quantification/SubScripts/Salmon_Quant_${sample_name}.sh"
    generate_salmon_script "$bam_file" "$sample_name" "$script_path"
    cd "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Scripts/04_Read_quantification/SubScripts"
    # Submit the generated script to SLURM and store the job ID
    job_id=$(sbatch "$script_path" | awk '{print $4}')
    job_ids+=($job_id)
done

# Wait for all jobs to finish before proceeding
dependency_expression=$(IFS=, ; echo "${job_ids[*]}")

final_job_command="multiqc -f -o $Salmon_output_dir/QC $Salmon_output_dir"

# Submit the job and get its job ID
last_job_id=$(sbatch --dependency=afterany:"$dependency_expression" --wrap "$final_job_command" | awk '/Submitted batch job/{print $NF}')

# Write the job ID to a file
echo "$last_job_id" > Reports/job_id.txt