#!/bin/bash
#SBATCH --job-name=VCF_SNP_compression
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

module load bcftools/1.17

##############################################################################

# Set working directory
cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/03_VCF_with_only_SNPs

files=(
  ADARonly_joint_output_snps.vcf
  PCBP2_FLAG_ADARmut_joint_output_snps.vcf
  PCBP2_FLAG_ADARwt_joint_output_snps.vcf
)

out="nucleotide_counts.tsv"
printf "file\tALT\tcount\tpercent\n" > "$out"

for f in "${files[@]}"; do
  awk -v fname="$f" '
  BEGIN {a2g=0; t2c=0; rest=0; total=0}
  !/^#/ {
      ref=toupper($4); alt=toupper($5);
      total++;
      if(ref=="A" && alt=="G") a2g++;
      else if(ref=="T" && alt=="C") t2c++;
      else rest++;
  }
  END {
      if (total > 0) {
        printf "%s\tA>G\t%d\t%.4f\n", fname, a2g, a2g/total;
        printf "%s\tT>C\t%d\t%.4f\n", fname, t2c, t2c/total;
        printf "%s\tOther\t%d\t%.4f\n", fname, rest, rest/total;
        printf "%s\tTotal\t%d\t1.0000\n", fname, total;
      } else {
        printf "%s\tA>G\t0\t0.0000\n", fname;
        printf "%s\tT>C\t0\t0.0000\n", fname;
        printf "%s\tOther\t0\t0.0000\n", fname;
        printf "%s\tTotal\t0\t0.0000\n", fname;
      }
  }
  ' "$f" >> "$out"
done

echo "✓ Counts plus percentages written to $out"