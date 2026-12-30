#!/usr/bin/env Rscript
# Gene-level FPKM using the union of annotated exons per gene.

## ensure custom package lib is visible
lib <- Sys.getenv(
  "ADAR_LIB",
  "/project/meadlab/shared/01__Resources/01__Singularity_Containers/RStudio/RStudio_v4.4.1/RStudio_v4.4.1.packages"
)
if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))

suppressPackageStartupMessages({
  library(GenomicAlignments)
  library(GenomicRanges)
  library(Rsamtools)
  library(SummarizedExperiment)
})

counts_only <- identical(Sys.getenv("COUNTS_ONLY"), "1")
pkgs <- c("qs", "rtracklayer", if (!counts_only) "DESeq2")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Missing package: ", p)
}

# Load data ---------------------------
# Data directories
root     <- Sys.getenv("ROOT", "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall")
work_dir <- Sys.getenv("WORK_DIR", file.path(root, "Results/03_VCF_analysis"))
gtf_path <- Sys.getenv(
  "GTF",
  "/project/meadlab/shared/01__Resources/02__Genomes/01__Human/01__hg38/01__GENCODE/v47/01__Reference_Genome/Gencode.v47.GRCh38.annotation.gtf"
)

samples   <- c("H4", "H5", "H6", "H10", "H11", "H12", "H16", "H17", "H18")
condition <- factor(rep(c("PCBP2-FLAG-ADARwt", "PCBP2-FLAG-ADARmut", "ADAR-only"), each = 3))

# Count the original STAR genomic alignments before GATK splits spliced reads
bam <- file.path(root, "Data/Alignment", paste0(samples, ".Aligned.sortedByCoord.uniq.bam"))
names(bam) <- samples

inputs  <- c(gtf_path, bam)
missing <- inputs[!file.exists(inputs) | file.size(inputs) == 0]
if (length(missing)) {
  stop("Missing/empty inputs:\n", paste(missing, collapse = "\n"))
}

dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
setwd(work_dir)

# Read exons from GTF file and collapse to union per gene
message("[INFO] Loading GTF exons")
ex <- rtracklayer::import(gtf_path, format = "gtf", feature.type = "exon")
stopifnot(length(ex) > 0, !anyNA(ex$gene_id), all(nzchar(ex$gene_id)))

features <- reduce(split(granges(ex), as.character(ex$gene_id)))
rm(ex)

bp <- as.numeric(sum(width(features)))
stopifnot(all(bp > 0), length(bp) == length(features))

# Check chromosome name compatibility between GTF and BAMs
gtf_chrs <- as.character(seqnames(unlist(head(features, 1000))))
for (path in bam) {
  targets <- scanBamHeader(path)[[1]]$targets
  if (!any(names(targets) %in% gtf_chrs)) {
    stop("Check GTF and BAM chromosome names: ", path)
  }
}

# Summarize overlaps across paired-end STAR alignments
# Unstranded; complete pairs only; excludes secondary/supplementary alignments
flags <- scanBamFlag(
  isUnmappedQuery       = FALSE,
  hasUnmappedMate       = FALSE,
  isSecondaryAlignment  = FALSE,
  isSupplementaryAlignment = FALSE
)

reads <- BamFileList(bam, yieldSize = 250000L, asMates = TRUE)
names(reads) <- samples

se <- summarizeOverlaps(
  features      = features,
  reads         = reads,
  mode          = "Union",
  singleEnd     = FALSE,
  ignore.strand = TRUE,
  fragments     = FALSE,
  inter.feature = TRUE,
  param         = ScanBamParam(flag = flags),
  BPPARAM       = BiocParallel::SerialParam()
)

stopifnot(
  identical(colnames(se), samples),
  identical(rownames(se), names(features))
)

assigned <- colSums(assay(se))
if (any(assigned == 0)) {
  stop("Zero assigned fragments in ", paste(samples[assigned == 0], collapse = ", "))
}

colData(se)$condition <- condition
rowData(se)$basepairs <- bp

# Optional FPKM calculation using DESeq2::fpkm() defaults (no DE model fitted)
write_tsv <- function(x, name) {
  write.table(x, file.path(work_dir, name), sep = "\t", row.names = FALSE, quote = FALSE)
}

if (!counts_only) {
  dds  <- DESeq2::DESeqDataSet(se, design = ~ 1)
  fpkm <- DESeq2::fpkm(dds, robust = TRUE)
  stopifnot(all(is.finite(fpkm)))
  colnames(fpkm) <- paste0(samples, "_fpkm")
}

# Save counts with backup of any existing file (loaded via qs::qread downstream)
target <- file.path(work_dir, "read_counts_gr.rds")
tmp    <- tempfile(tmpdir = work_dir)
qs::qsave(se, tmp)

if (file.exists(target)) {
  backup <- tempfile("read_counts_gr.previous_", tmpdir = work_dir, fileext = ".rds")
  if (!file.copy(target, backup)) stop("Cannot back up existing counts")
  message("[INFO] Previous counts saved as ", backup)
}
if (!file.rename(tmp, target)) stop("Cannot install ", target)

write_tsv(data.frame(sample = samples, condition = condition, assigned_fragments = assigned), "FPKM_QC.tsv")
write_tsv(data.frame(ensg_id = rownames(se), exonic_bp = bp, assay(se), check.names = FALSE), "Gene_fragment_counts.tsv")
if (!counts_only) {
  write_tsv(data.frame(ensg_id = rownames(se), fpkm, check.names = FALSE), "Gene_FPKM.tsv")
}

capture.output(sessionInfo(), file = file.path(work_dir, "FPKM_session.txt"))
message("[INFO] Finished: ", work_dir)
