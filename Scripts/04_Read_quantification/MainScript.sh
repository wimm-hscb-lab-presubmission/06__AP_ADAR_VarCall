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

set -euo pipefail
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

    local gencode_flag=""
    # Determine gene map and transcriptome based on sample name
    if [[ "$sample" == *mORG* ]]; then
        gencode_flag="--gencode"
        gene_map="/project/meadlab/shared/01__Resources/02__Genomes/02__Mouse/01__mm39/01__GENCODE/v36/01__Reference_Genome/Gencode.v36.mm39.annotation.gtf"
        transcriptome="/project/meadlab/shared/01__Resources/02__Genomes/02__Mouse/01__mm39/01__GENCODE/v36/01__Reference_Genome/Gencode.v36.mm39.transcripts.fa"
    else
        gene_map="$GTF"
        transcriptome="$TX_FASTA"
    fi

    [[ -s "$gene_map" && -s "$transcriptome" ]] || { echo "Missing reference for $sample" >&2; return 1; }
    cat <<EOF > "$script_title"
#!/bin/bash
#SBATCH --job-name=Salmon_Quant_${sample}
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=32G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

############################################################################## 
# Loading modules
############################################################################## 

set -euo pipefail
module load salmon/1.8.0

############################################################################## 

bam="$bam_file"
TX_FASTA="$transcriptome"
EOF
    if [[ "$sample" != *mORG* ]]; then
        cat >> "$script_title" <<'VALIDATE'
  command -v samtools >/dev/null || module load samtools
  tmp=$(mktemp -d)
  trap 'rm -f "$tmp/bam" "$tmp/fa"; rmdir "$tmp"' EXIT
  export LC_ALL=C
  samtools view -H "$bam" | awk -F '\t' '
    $1=="@HD" && /SO:coordinate/ {exit 2}
    $1=="@SQ" {sn=ln="";for(i=2;i<=NF;i++){
      if($i~/^SN:/)sn=substr($i,4);if($i~/^LN:/)ln=substr($i,4)}
      print sn,ln}' | sort > "$tmp/bam"
  awk '/^>/ {if(id!="")print id,n;id=substr($1,2);sub(/\|.*/,"",id);n=0;next}
       {gsub(/[[:space:]]/,"");n+=length($0)} END{if(id!="")print id,n}' "$TX_FASTA" | sort > "$tmp/fa"
  [[ -s "$tmp/bam" ]] && cmp -s "$tmp/bam" "$tmp/fa" || {
    echo "Transcript IDs or lengths differ. Use the exact STAR transcript set." >&2
    diff "$tmp/bam" "$tmp/fa" | head -20 >&2 || true; exit 1; }
VALIDATE
    fi
    cat >> "$script_title" <<EOF
# Run Salmon quantification
salmon quant --threads 24 \
             --geneMap "$gene_map" \
             --targets "$transcriptome" \
             $gencode_flag \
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


ROOT=/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall
export REF=${REF:-/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome}
OUT=${OUT:-$ROOT/Resources/STAR_v47}
built="$OUT/Gencode.v47.GRCh38.STAR.transcripts.clean.fa"
if [[ -z ${TX_FASTA:-} && -s "$built" && -s "$OUT/inputs.txt" ]]; then
    TX_FASTA="$built"
fi
if [[ ${TX_FASTA:-} == "$built" && -z ${GTF:-} && -s "$OUT/inputs.txt" ]]; then
    GTF=$(sed -n 's/^GTF: //p' "$OUT/inputs.txt")
fi
export GTF=${GTF:-$REF/Gencode.v47.GRCh38.annotation.gtf}
export TX_FASTA=${TX_FASTA:-$REF/Gencode.v47.GRCh38.transcripts.clean.fa}
printf 'Transcriptome: %s\nAnnotation: %s\n' "$TX_FASTA" "$GTF"
work="$ROOT/Scripts/04_Read_quantification/SubScripts"
mkdir -p "$work/Reports" "$Salmon_output_dir"
cd "$work"
shopt -s nullglob
bams=("$STAR_output_dir"/*.Aligned.toTranscriptome.out.bam)
(( ${#bams[@]} > 0 )) || { echo 'No BAMs found' >&2; exit 1; }
scripts=()
for bam in "${bams[@]}"; do
    sample=$(basename "$bam" .Aligned.toTranscriptome.out.bam)
    [[ "$sample" =~ ^[a-zA-Z0-9_.-]+$ && ! -e "$Salmon_output_dir/${sample}_quant" ]] || {
        echo "Invalid sample or existing output: $sample" >&2; exit 1; }
    script_path="$work/Salmon_Quant_${sample}.sh"
    generate_salmon_script "$bam" "$sample" "$script_path"
    scripts+=("$script_path")
done
deps=afterok
for script in "${scripts[@]}"; do
    job=$(sbatch --parsable "$script")
    deps="$deps:${job%%;*}"
    echo "$job $script"
done
if command -v multiqc >/dev/null; then
    sbatch --dependency="$deps" --wrap="multiqc -o '$Salmon_output_dir/QC' '$Salmon_output_dir'"
fi
