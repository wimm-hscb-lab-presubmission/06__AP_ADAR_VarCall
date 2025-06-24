#!/bin/bash
#SBATCH --job-name=VCF_Annotate_avinputs
#SBATCH --output=Reports/Report-%x.%j.out
#SBATCH --error=Reports/Report-%x.%j.err
#SBATCH --time=24:00:00
#SBATCH --ntasks=4
#SBATCH --mem=10G
#SBATCH --partition=short
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=kristian.gurashi@ndcls.ox.ac.uk

##############################################################################
# Loading modules
##############################################################################

module load annovar/20230914

##############################################################################

output_dir="/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/04_Annotated_VCFs"
mkdir -p $output_dir

cd $output_dir

files=$(find "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/04_Annotated_VCFs" -type f -name '*.avinput')

for file in $files; do
    file_name=$(basename "$file")
    echo "Processing $file ..."
    # Annotate the avinput file
    table_annovar.pl $file /project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/humandb/gencode_v47_hg38/ \
        -buildver gencode_v47_hg38 \
        -out ${output_dir}/${file_name} \
        -protocol refGene,cytoBand,gnomad41_exome,avsnp151,dbnsfp47a \
        -operation gx,r,f,f,f \
        -nastring . \
        -xreffile /package/annovar/20230914/example/gene_fullxref.txt
done

