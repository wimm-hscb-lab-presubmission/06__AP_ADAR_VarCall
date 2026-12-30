#!/bin/bash
#SBATCH --job-name=Salmon_Quant_H17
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

bam="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H17.Aligned.toTranscriptome.out.bam"
TX_FASTA="/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.transcripts.clean.fa"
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
# Run Salmon quantification
salmon quant --threads 24              --geneMap "/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.annotation.gtf"              --targets "/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.transcripts.clean.fa"                            --libType A              --gcBias              --seqBias              --alignments "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Alignment/H17.Aligned.toTranscriptome.out.bam"              --output "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Data/Quantified_Reads_STAR_v47/H17_quant"

