# Load libraries ---------------------------
# Import libraries

# if (!require("BiocManager", quietly = TRUE)) {
#     install.packages("BiocManager")}

# if (!requireNamespace("biomaRt", quietly = TRUE)) {
#   BiocManager::install("biomaRt")
# }

# if (!requireNamespace("BiocParallel", quietly = TRUE)) {
#   BiocManager::install("BiocParallel")
# }
# if (!requireNamespace("DESeq2", quietly = TRUE)) {
#   BiocManager::install("DESeq2")
# }
# if (!requireNamespace("dplyr", quietly = TRUE)) {
#   install.packages("dplyr")
# }
# if (!requireNamespace("GenomicAlignments", quietly = TRUE)) {
#   BiocManager::install("GenomicAlignments")
# }
# if (!requireNamespace("GenomicFeatures", quietly = TRUE)) {
#   BiocManager::install("GenomicFeatures")
# }
# if (!requireNamespace("parallel", quietly = TRUE)) {
#   install.packages("parallel")
# }
# if (!requireNamespace("reshape2", quietly = TRUE)) {
#   install.packages("reshape2")
# }
# if (!requireNamespace("Rsamtools", quietly = TRUE)) {
#   BiocManager::install("Rsamtools")
# }
# if (!requireNamespace("stringr", quietly = TRUE)) {
#   install.packages("stringr")
# }
# if (!requireNamespace("VariantAnnotation", quietly = TRUE)) {
#   BiocManager::install("VariantAnnotation")
# }
# if (!requireNamespace("argparse", quietly = TRUE)) {
#   install.packages("argparse")
# }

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
TxDb <- makeTxDbFromGFF(gtf_path, format = "gtf")
txbygene_grl <- transcriptsBy(TxDb, "gene")

read_counts_gr <- qs::qread(paste0(work_dir, "/read_counts_gr.rds"))

# Filter VCF files ---------------------------
#' Read a VCF file and filter entries
#'
#' This function reads a VCF file, and determines the strand that the edit is
#' on. It also filters out edits that are potential SNPs and those that are
#' not present within annotated transcripts.
#'
#' @param vcf_path The path to the VCF file.
#' @param genome The genome symbol.
#' @param editor The editor (ADAR/APOBEC).
#'
#' @return The filtered VCF table as a GenomicRanges object.
filter_vcf <- function(vcf_path, genome, editor) {
  
  cat ("Reading VCF file: ", vcf_path, "\n")
  # Read VCF file
  vcf <- readVcf(vcf_path, genome)
  
  cat("Number of edits in VCF file:", length(vcf), "\n")
  
  # cat (info(vcf)$DB, "\n")
  # Filter out edits that are potential SNPs
  filtered_vcf <- vcf
  # [!info(vcf)$DB]
  
  # Determine reference and alternative allele
  if (editor == "ADAR") {
    ref_pos <- "A"
    alt_pos <- "G"
    ref_neg <- "T"
    alt_neg <- "C"
  }
  if (editor == "APOBEC") {
    ref_pos <- "C"
    alt_pos <- "T"
    ref_neg <- "G"
    alt_neg <- "A"
  }
  
  # Determine the strand that the edit is on
  pos_mask <- rowRanges(filtered_vcf)$REF == ref_pos &
    sapply(rowRanges(filtered_vcf)$ALT, function(seq) {
      return(alt_pos %in% seq)
    })
  pos_gr <- rowRanges(filtered_vcf)[pos_mask]
  strand(pos_gr) <- "+"
  neg_mask <- rowRanges(filtered_vcf)$REF == ref_neg &
    sapply(rowRanges(filtered_vcf)$ALT, function(seq) {
      return(alt_neg %in% seq)
    })
  neg_gr <- rowRanges(filtered_vcf)[neg_mask]
  strand(neg_gr) <- "-"
  filtered_vcf_gr <- c(pos_gr, neg_gr)
  
  
  # Only keep edits found in transcripts
  filtered_vcf_gr <- filtered_vcf_gr[countOverlaps(
    filtered_vcf_gr,
    txbygene_grl
  ) > 0]
  
  cat("Number of edits after filtering for transcripts:", length(filtered_vcf_gr), "\n")
  
  return(filtered_vcf_gr)  # Add this line to return the filtered_vcf_gr object
}

names(vcf_path_list) <- sample_list
# Read and filter VCF files
filtered_vcf_gr_list <- lapply(vcf_path_list, function(vcf_path) {
  tryCatch(
    filter_vcf(vcf_path, genome_build, editor),
    error = function(e) {
      message(paste("Error filtering VCF:", vcf_path, e$message))
      NULL
    }
  )
})

filtered_vcf_gr_list <- filtered_vcf_gr_list[!sapply(filtered_vcf_gr_list, is.null)]
names(filtered_vcf_gr_list) <- sample_list
filtered_vcf_grl <- GRangesList(filtered_vcf_gr_list)

# Save VCF dataframe
qs::qsave(filtered_vcf_grl, paste0(work_dir, '/Filtered_vcf_grl.rds'))

filtered_vcf_grl <- qs::qread(paste0(work_dir, "/Filtered_vcf_grl.rds"))

# Get all edit sites that only match to one transcript
unique_vcf_gr <- sort(unique(unlist(filtered_vcf_grl, use.names = FALSE)))
subset_vcf_gr <- unique_vcf_gr[which(countOverlaps(unique_vcf_gr, txbygene_grl) == 1)]

# Generate pileup dataframes ---------------------------
#' Generate pileup dataframe for all edit sites for a sample
#'
#' This function reads the BAM file for a sample and generate a pileup
#' dataframe for the union of edit sites of all samples.
#'
#' @param bam_path The path to the BAM file.
#' @param unique_vcf_gr The GenomicRanges object describing the location
#'   of the union of edit sites of all samples.
#'
#' @return The pileup dataframe.
generate_pileup_df <- function(bam_path, unique_vcf_gr) {
  
  # Read BAM file
  bai_path <- paste0(bam_path, ".bai")
  bam <- BamFile(bam_path, bai_path)
  
  # Generate pileup dataframe
  bam_param <- ScanBamParam(
    flag = scanBamFlag(
      hasUnmappedMate = FALSE,
      isProperPair = TRUE,
      isDuplicate = FALSE
    ),
    which = unique_vcf_gr
  )
  pileup_param <- PileupParam(
    distinguish_strands = FALSE,
    min_base_quality = 10,
    max_depth = 1e4
  )
  pileup_df <- pileup(bam, unique_vcf_gr,
                      scanBamParam = bam_param, pileupParam = pileup_param
  )
}
cat ("Generating pileup dataframes for all samples\n")
# Generate pileup dataframes for all samples
pileup_df_list <- mclapply(bam_path_list, generate_pileup_df, unique_vcf_gr,
                           mc.cores = length(bam_path_list))
names(pileup_df_list) <- sample_list

# Save list of pileup dataframes
qs::qsave(pileup_df_list, paste0(work_dir, "/Pileup_df_list.rds"))

pileup_df_list <- qs::qread(paste0(work_dir, "/Pileup_df_list.rds"))

cat ("Pileup dataframes saved\n")

# Process pileup dataframes ---------------------------
#' Process pileup dataframe for a sample
#'
#' This function adds strand information to and sort a pileup dataframe
#'
#' @param pileup_df The pileup dataframe.
#' @param unique_vcf_gr The GenomicRanges object describing the location
#'   of the union of edit sites of all samples.
#' @param editor The editor (ADAR/APOBEC).
#'
#' @return The processed pileup dataframe.
process_pileup_df <- function(pileup_df, unique_vcf_gr, editor) {
  
  # Melt table by nucleotide coordinates
  pileup_df <- dcast(pileup_df, which_label ~ nucleotide,
                     value.var = "count",
                     fill = 0, drop = FALSE
  )
  
  # Add strand information
  pileup_df$strand <- as.character(strand(unique_vcf_gr))
  
  # Check if there are missing rows
  snp_id_list <- sprintf(
    "%s:%d-%d",
    seqnames(unique_vcf_gr),
    start(unique_vcf_gr),
    start(unique_vcf_gr)
  )
  stopifnot(all(snp_id_list == pileup_df$which_label))
  row.names(pileup_df) <- pileup_df$which_label
  
  # Determine reference and alternative allele
  if (editor == "ADAR") {
    ref_pos <- "A"
    alt_pos <- "G"
    ref_neg <- "T"
    alt_neg <- "C"
  }
  if (editor == "APOBEC") {
    ref_pos <- "C"
    alt_pos <- "T"
    ref_neg <- "G"
    alt_neg <- "A"
  }
  
  # Split and reorganize dataframe based on strand
  pileup_df <- split(pileup_df, pileup_df$strand)
  pileup_df$`+` <- data.frame(
    ref_count = pileup_df$`+`[ref_pos],
    alt_count = pileup_df$`+`[alt_pos],
    row.names = row.names(pileup_df$`+`)
  )
  names(pileup_df$`+`) <- c("ref", "alt")
  pileup_df$`-` <- data.frame(
    ref_count = pileup_df$`-`[ref_neg],
    alt_count = pileup_df$`-`[alt_neg],
    row.names = row.names(pileup_df$`-`)
  )
  names(pileup_df$`-`) <- c("ref", "alt")
  
  # Combine and sort data frames
  rbind(pileup_df$`+`, pileup_df$`-`)[snp_id_list, ]
}

cat ("Processing pileup dataframes for all samples\n")

# Process pileup dataframe for all samples
processed_pileup_df_list <- lapply(
  pileup_df_list, process_pileup_df,
  unique_vcf_gr,
  editor
)

# # Save list of processed pileup dataframes
qs::qsave(processed_pileup_df_list, paste0(work_dir, "/Processed_pileup_df_list.rds"))

processed_pileup_df_list <- qs::qread(paste0(work_dir, "/Processed_pileup_df_list.rds"))

cat ("Processed pileup dataframes saved\n")

# Get genomic data ---------------------------
#' Obtain genomic information for all edit sites
#'
#' This function queries the Ensembl database and returns the gene symbol,
#' for the genes of all edit sites. It also queries for the genomic feature
#' where the edit site is at.
#'
#' @param subset_vcf_gr All edit sites that are present in only one transcript.
#' @param txbygene_grl The list of all genes and their transcripts.
#' @param gtf_path The path to the GTF file.
#'
#' @return A dataframe consisting of all genomic information of the edits.
get_anno_df <- function(subset_vcf_gr, txbygene_grl, gtf_path) {
  
  # Get matches between edits and transcripts
  hits <- findOverlaps(subset_vcf_gr, txbygene_grl)
  
  # Get names of transcripts
  ensg_id_list <- names(txbygene_grl)[subjectHits(hits)]
  
  # Get gene symbols for all ENSG IDs
  genomic_df <- data.frame()
    
  get_gtf_attr <- function(x, key) {
      m <- regexec(paste0('(?:^|;\\s*)', key, '\\s+"?([^";]+)"?'), x, perl = TRUE)
      sapply(regmatches(x, m), function(mm) if (length(mm) >= 2) mm[2] else NA_character_)
  }
  
  # Determine whether edit is in intro, exon, 5'UTR or 3'UTR
  gtf <- read.table(gtf_path, header = FALSE, sep = "\t")
  
  #####
    
  # Ensure genomic_df has the right number of rows
  n <- length(gtf$V9)
  if (!exists("genomic_df") || !is.data.frame(genomic_df) || nrow(genomic_df) == 0) {
    genomic_df <- data.frame(row = seq_len(n))
  } else if (nrow(genomic_df) != n) {
    stop(sprintf("Row mismatch: genomic_df has %d rows, gtf$V9 has %d rows.", nrow(genomic_df), n))
  }
  
  # Extractor that supports quoted: key "value"
  # and unquoted: key value
  extract_attr <- function(x, key) {
    # Try quoted first
    pat_q <- sprintf('(?:^|;\\s*)%s\\s+"([^"]+)"', key)
    m_q   <- regexec(pat_q, x, perl = TRUE)
    r_q   <- regmatches(x, m_q)
    v     <- vapply(r_q, function(y) if (length(y) >= 2) y[2] else NA_character_, character(1))
    
    # Fill remaining NAs with unquoted matches
    miss  <- is.na(v)
    if (any(miss)) {
      pat_u <- sprintf('(?:^|;\\s*)%s\\s+([^;]+)', key)  # grab until next ';'
      m_u   <- regexec(pat_u, x[miss], perl = TRUE)
      r_u   <- regmatches(x[miss], m_u)
      v[miss] <- vapply(r_u, function(y) {
        if (length(y) >= 2) trimws(y[2]) else NA_character_
      }, character(1))
    }
    v
  }
  
  # Apply to your GTF attributes column
  gene_id_vec   <- extract_attr(gtf$V9, "gene_id")
  gene_name_vec <- extract_attr(gtf$V9, "gene_name")
  
  # Assign back (now rows match)
  genomic_df$gene_id   <- gene_id_vec
  genomic_df$gene_name <- gene_name_vec
  
  # Optional cleanup
  genomic_df$row <- NULL
  
  ######  
  
  # Remove entries with duplicated ENSG IDs
  genomic_df <- genomic_df %>%
    distinct(gene_id, .keep_all = TRUE)
  
  # Generate annotation dataframe
  anno_df <- DataFrame(ensg_id = ensg_id_list)
  anno_df <- merge(anno_df, genomic_df,
                   by.x = "ensg_id", by.y = "gene_id",
                   all.x = TRUE, sort = FALSE
  )
  anno_df <- anno_df[match(ensg_id_list, anno_df$ensg_id), ]
  names(anno_df) <- c("ensg_id", "gene_symbol")
  
  exon_gtf <- gtf[gtf$V3 == "exon", c(1, 4, 5, 7)]
  names(exon_gtf) <- c("seqname", "start", "end", "strand")
  exon_gr <- makeGRangesFromDataFrame(exon_gtf)
  
  utr5_gtf <- gtf[gtf$V3 == "5UTR", c(1, 4, 5, 7)]
  names(utr5_gtf) <- c("seqname", "start", "end", "strand")
  utr5_gr <- makeGRangesFromDataFrame(utr5_gtf)
  
  utr3_gtf <- gtf[gtf$V3 == "3UTR", c(1, 4, 5, 7)]
  names(utr3_gtf) <- c("seqname", "start", "end", "strand")
  utr3_gr <- makeGRangesFromDataFrame(utr3_gtf)
  
  anno_df$feature <- "intron"
  anno_df$feature[countOverlaps(subset_vcf_gr, exon_gr) > 0] <- "exon"
  anno_df$feature[countOverlaps(subset_vcf_gr, utr5_gr) > 0] <- "utr5"
  anno_df$feature[countOverlaps(subset_vcf_gr, utr3_gr) > 0] <- "utr3"
  anno_df
}

anno_df <- get_anno_df(subset_vcf_gr, txbygene_grl, gtf_path)
cat ("Genomic information obtained\n")

# Combine data ---------------------------
#' Adds counts to all edit sites
#'
#' This function adds counts to the locations of all edit sites.
#'
#' @param pileup_df The pileup dataframe.
#' @param subset_vcf_gr All edit sites that are present in only one transcript.
#'
#' @return A dataframe consisting of both the counts and location of edit sites.
add_counts <- function(pileup_df, subset_vcf_gr) {
  snp_id_list <- sprintf(
    "%s:%d-%d",
    seqnames(subset_vcf_gr),
    start(subset_vcf_gr),
    start(subset_vcf_gr)
  )
  pileup_df <- pileup_df[snp_id_list, ]
  formatted_df <- cbind(as.data.frame(subset_vcf_gr), pileup_df)
  formatted_df
}

# Add genomic information
mcols(subset_vcf_gr) <- anno_df

# Add counts to all pileup dataframes
formatted_df <- lapply(processed_pileup_df_list, add_counts, subset_vcf_gr)

# Get genomic information
formatted_anno_df <- formatted_df[[1]][(1:(ncol(formatted_df[[1]]) - 2))]

# Get counts
formatted_counts_df <- do.call(
  "cbind",
  lapply(
    formatted_df,
    function(df) {
      df[-(1:(ncol(formatted_df[[1]]) - 2))]
    }
  )
)


# Combine annotations and count dataframes
formatted_df <- cbind(formatted_anno_df, formatted_counts_df)

# Format data ---------------------------
# Add number of edits per gene
event_id_list <- row.names(formatted_df)
gene_num_edits_df <- as.data.frame(table(formatted_df$ensg_id))
names(gene_num_edits_df) <- c("ensg_id", "gene_num_events")
formatted_df <- merge(formatted_df, gene_num_edits_df,
                      by = "ensg_id",
                      keep.x = TRUE, keep.y = FALSE, sort = FALSE
)
formatted_df$event_id <- event_id_list


# Add FPKM
colData(read_counts_gr)$condition <- factor(sample_list)
fpkm_df <- fpkm(DESeqDataSet(read_counts_gr, ~condition))
prefix_list <- unique(sub("\\_[0-9]", "", colnames(fpkm_df)))
fpkm_df <- as.data.frame(sapply(prefix_list, function(x) rowMeans(fpkm_df[, startsWith(colnames(fpkm_df), x), drop = FALSE])))
colnames(fpkm_df) <- paste0(colnames(fpkm_df), "_fpkm")
fpkm_df$ensg_id <- row.names(fpkm_df)
formatted_df <- merge(formatted_df, fpkm_df, by = "ensg_id")

# Rename columns
renamed_col_list <- names(formatted_df)
renamed_col_list <- sub("seqnames", "chr", renamed_col_list)
renamed_col_list <- sub("width", "length", renamed_col_list)
renamed_col_list <- sub(".ref", "_ref_counts", renamed_col_list)
renamed_col_list <- sub(".alt", "_alt_counts", renamed_col_list)
names(formatted_df) <- renamed_col_list

# Order columns and rows
ordered_col_list <- c(
  "ensg_id", "gene_symbol", "chr", "strand", "start",
  "end", "length", "feature", "event_id", "gene_num_events",
  renamed_col_list[endsWith(renamed_col_list, "_counts")],
  renamed_col_list[endsWith(renamed_col_list, "_fpkm")])
formatted_df_reformatted <- formatted_df %>%
  dplyr::select(all_of(ordered_col_list)) %>%
  arrange(ensg_id)

# Save dataframe
write.csv(formatted_df_reformatted,
          paste0(work_dir, "/Formatted_output.csv"),
          row.names = FALSE
)

cat ("Formatted output saved\n")