#!/bin/bash
#SBATCH --job-name=VCF_SNP_count_by_replicate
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

cd /project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/03_VCF_with_only_SNPs

files=(
  ADARonly_joint_output_snps_AG_TC_only.vcf
  PCBP2_FLAG_ADARmut_joint_output_snps_AG_TC_only.vcf
  PCBP2_FLAG_ADARwt_joint_output_snps_AG_TC_only.vcf
)

for f in "${files[@]}"; do
  case "$f" in
    ADARonly_joint_output_snps_AG_TC_only.vcf)
      cols=(10 11 12)
      header="H16\tH17\tH18"
      ;;
    PCBP2_FLAG_ADARmut_joint_output_snps_AG_TC_only.vcf)
      cols=(10 11 12)
      header="H10\tH11\tH12"
      ;;
    PCBP2_FLAG_ADARwt_joint_output_snps_AG_TC_only.vcf)
      cols=(10 11 12)
      header="H4\tH5\tH6"
      ;;
    *)
      echo "Unknown file: $f"
      continue
      ;;
  esac

  out="${f%.vcf}_scored.tsv"
  awk -v c1="${cols[0]}" -v c2="${cols[1]}" -v c3="${cols[2]}" -v header="$header" '
    BEGIN {
    OFS = "\t";
    print "#CHROM", "POS", "ID", "REF", "ALT", header, "genotyped", "N_mut"
    }
    !/^#/ {
    N_mut = 0; genotyped = 0;
    for (i = 1; i <= 3; i++) {
        col = (i == 1) ? c1 : (i == 2) ? c2 : c3;
        split($col, arr, ":");
        gt = arr[1];
        if (gt == "0/0" || gt == "0|0") score = 0;
        else if (gt == "1/1" || gt == "1|1") score = 1;
        else if (gt == "0/1" || gt == "1/0" || gt == "0|1" || gt == "1|0") score = 0.5;
        else score = "NA";
        scores[i] = score;
        if (score != "NA") genotyped++;
        if (score != "NA" && score >= 0.5) N_mut++;
    }
    print $1, $2, $3, $4, $5, scores[1], scores[2], scores[3], genotyped, N_mut
    }
' "$f" > "$out"
  echo "✓ Scored variants written to $out"
done