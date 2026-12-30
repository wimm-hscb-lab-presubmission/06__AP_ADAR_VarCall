## ensure custom package lib is visible
.libPaths("/project/meadlab/shared/01__Resources/01__Singularity_Containers/RStudio/RStudio_v4.4.1/RStudio_v4.4.1.packages")

suppressMessages(library(biomaRt))
suppressMessages(library(BiocParallel))
suppressMessages(library(DESeq2))
suppressMessages(library(dplyr))
suppressMessages(library(GenomicAlignments))
suppressMessages(library(GenomicFeatures))
suppressMessages(library(parallel))
suppressMessages(library(reshape2))
suppressMessages(library(Rsamtools))
suppressMessages(library(stringr))
suppressMessages(library(VariantAnnotation))
suppressMessages(library(argparse))

# Load data ---------------------------
# Data directories

work_dir <- '/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/03_VCF_analysis'
setwd(work_dir)

genome_dir <- paste0("/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome")
gtf_path <- paste0(genome_dir,'/Gencode.v47.GRCh38.annotation.gtf')

editor="ADAR"
genome="hg38"
genome_build="hg38"

sample_list <- "H4,H5,H6,H10,H11,H12,H16,H17,H18"
sample_list <- strsplit(sample_list, ",")[[1]]

vcf_path_list <- c("/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H4.g.filtered.vcf.gz",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H5.g.filtered.vcf.gz",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H6.g.filtered.vcf.gz",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H10.g.filtered.vcf.gz",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H11.g.filtered.vcf.gz",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H12.g.filtered.vcf.gz",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H16.g.filtered.vcf.gz",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H17.g.filtered.vcf.gz",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/02_Variant_calling/H18.g.filtered.vcf.gz")

bam_path_list <- c("/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H4.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H5.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H6.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H10.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H11.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H12.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H16.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H17.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam",
                   "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall/Results/01_Variant_calling_pre_processing/H18.Aligned.sortedByCoord.uniq.RGAssigned.BaseScoreRecab.HardClipped.bam")


names(bam_path_list) <- sample_list
names(vcf_path_list) <- sample_list

# Read transcripts from GTF file
gtf_rds <- file.path(work_dir, "genes_gtf.rds")

if (file.exists(gtf_rds)) {
  message("[INFO] Loading existing TxDb gene list from RDS")
  txbygene_grl <- qs::qread(gtf_rds)
} else {
  message("[INFO] Building TxDb gene list from GTF, then saving")
  TxDb <- makeTxDbFromGFF(gtf_path, format = "gtf")
  txbygene_grl <- transcriptsBy(TxDb, "gene")
  qs::qsave(txbygene_grl, gtf_rds)
}

assay_se <- summarizeOverlaps(
  features = txbygene_grl,
  reads    = BamFileList(bam_path_list, yieldSize = 1e6),
  mode = "Union",
  singleEnd = FALSE,
  ignore.strand = TRUE,
  fragments = TRUE
)

qs::qsave(assay_se, paste0(work_dir, '/read_counts_gr.rds'))

read_counts_gr <- qs::qread(paste0(work_dir, "/read_counts_gr.rds"))