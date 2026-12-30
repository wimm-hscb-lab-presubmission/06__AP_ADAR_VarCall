#!/usr/bin/env Rscript
# Rscript 02b_Plot_FPKM.R [Gene_FPKM.tsv] [output_directory]
# Generates a two-panel FPKM distribution figure (PDF + PNG) and summary TSV.

# 1. Arguments & Paths --------------------------------------------------------
args     <- commandArgs(trailingOnly = TRUE)
root_dir <- Sys.getenv("ROOT", "/project/meadlab/shared/02__Projects/06__AP_ADAR_VarCall")
work_dir <- Sys.getenv("WORK_DIR", file.path(root_dir, "Results/03_VCF_analysis"))

input_path <- if (length(args) >= 1L) args[1L] else file.path(work_dir, "Gene_FPKM.tsv")
out_dir    <- if (length(args) >= 2L) args[2L] else file.path(dirname(input_path), "FPKM_plots")

if (!file.exists(input_path)) {
  stop("Missing gene-level FPKM matrix: ", input_path)
}

# 2. Configuration ------------------------------------------------------------
ids        <- c("H4", "H5", "H6", "H10", "H11", "H12", "H16", "H17", "H18")
fpkm_cols  <- paste0(ids, "_fpkm")
groups     <- c("PCBP2-FLAG-ADARwt", "PCBP2-FLAG-ADARmut", "ADAR-only")
line_types <- c(1, 5, 3)

pal <- c(
  "#074D78", "#167FB0", "#49A8D0",  # PCBP2-FLAG-ADARwt
  "#A1390C", "#DC6121", "#F59D45",  # PCBP2-FLAG-ADARmut
  "#4F337D", "#8052AB", "#AD83D1"   # ADAR-only
)
col_ink   <- "#182C40"
col_muted <- "#43596A"
col_grid  <- "#E0E7EC"
col_sep   <- "#BDC9D2"

# 3. Load & Validate Data -----------------------------------------------------
df <- read.delim(
  input_path,
  check.names      = FALSE,
  quote            = "",
  comment.char     = "",
  stringsAsFactors = FALSE
)

if (!all(c("ensg_id", fpkm_cols) %in% names(df)) || anyDuplicated(names(df))) {
  stop("Expected 'ensg_id' and nine distinct columns: ", paste(fpkm_cols, collapse = ", "))
}
if (anyDuplicated(df$ensg_id) || anyNA(df$ensg_id) || any(!nzchar(df$ensg_id))) {
  stop("Use one unique non-empty row per gene in Gene_FPKM.tsv, not one row per editing site.")
}

expr_mat <- df[fpkm_cols]
names(expr_mat) <- ids

if (!all(vapply(expr_mat, is.numeric, logical(1))) ||
    any(!is.finite(as.matrix(expr_mat))) ||
    any(expr_mat < 0)) {
  stop("FPKM values must be numeric, finite, and nonnegative.")
}

# Restrict both panels to strictly positive genes per sample
pos <- lapply(expr_mat, function(v) v[v > 0])
too_few <- lengths(pos) < 2L
if (any(too_few)) {
  stop("Insufficient positive FPKM values (< 2) in: ", paste(ids[too_few], collapse = ", "))
}

# 4. Summary Statistics -------------------------------------------------------
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_genes <- nrow(expr_mat)
n_pos   <- lengths(pos)

qc <- data.frame(
  sample          = ids,
  condition       = rep(groups, each = 3L),
  genes           = n_genes,
  positive        = n_pos,
  zero            = n_genes - n_pos,
  percent_zero    = round(100 * (1 - n_pos / n_genes), 2),
  median_all      = vapply(expr_mat, median, numeric(1)),
  median_positive = vapply(pos, median, numeric(1)),
  Q1_positive     = vapply(pos, quantile, numeric(1), probs = 0.25, names = FALSE),
  Q3_positive     = vapply(pos, quantile, numeric(1), probs = 0.75, names = FALSE),
  row.names       = NULL
)

write.table(
  qc,
  file.path(out_dir, "FPKM_summary.tsv"),
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)

# 5. Precompute Boxplot & Density Curves --------------------------------------
# Use a single bandwidth and evaluation grid across all samples
logs   <- lapply(pos, log2)
bw     <- median(vapply(logs, bw.nrd0, numeric(1)))
xr     <- range(unlist(logs)) + c(-3, 3) * bw
curves <- lapply(logs, density, bw = bw, from = xr[1L], to = xr[2L], n = 1024L)
yr     <- c(0, max(vapply(curves, function(d) max(d$y), numeric(1))) * 1.08)

bp <- boxplot(pos, plot = FALSE, outline = FALSE)

# 6. Plotting Function --------------------------------------------------------
draw_panel_chrome <- function(title, ylabel) {
  abline(h = axTicks(2), col = col_grid, lwd = 0.8)
  axis(2, col = NA, col.ticks = col_muted)
  mtext(ylabel, side = 2, line = 2.75, las = 0, col = col_ink)
  mtext(title, side = 3, line = 1.05, adj = 0, font = 2, cex = 1.08, col = col_ink)
}

draw_fpkm_figure <- function() {
  par(
    family   = "sans",
    oma      = c(3.4, 0.6, 4.4, 0.6),
    fg       = col_ink,
    col.axis = col_muted,
    col.lab  = col_ink,
    las      = 1,
    xaxs     = "i",
    yaxs     = "i",
    mgp      = c(2.65, 0.65, 0),
    tcl      = -0.22,
    cex.axis = 0.89
  )
  layout(matrix(1:2, nrow = 1L), widths = c(1, 1.36))

  # Panel A: Boxplot by sample
  par(mar = c(3.8, 4.7, 2.5, 1.0))
  plot.new()
  plot.window(xlim = c(0.4, 9.6), ylim = c(0, max(bp$stats) * 1.08))
  draw_panel_chrome("A    FPKM by sample", "FPKM")
  abline(v = c(3.5, 6.5), col = col_sep, lty = 3)
  bxp(
    bp,
    add       = TRUE,
    axes      = FALSE,
    outline   = FALSE,
    boxwex    = 0.66,
    boxfill   = pal,
    boxcol    = pal,
    medcol    = "white",
    medlwd    = 2.4,
    whiskcol  = pal,
    staplecol = pal,
    whisklty  = 1
  )
  axis(1, at = seq_along(ids), labels = ids, tick = FALSE, font = 2)
  mtext("Sample", side = 1, line = 2.05)

  # Panel B: Log2(FPKM) density
  par(mar = c(3.8, 4.7, 2.5, 1.4))
  plot.new()
  plot.window(xlim = xr, ylim = yr)
  draw_panel_chrome("B    Expression density", "Density")
  axis(1, col = NA, col.ticks = col_muted)
  mtext(expression(log[2] * "(FPKM)"), side = 1, line = 2.05)
  for (i in seq_along(ids)) {
    lines(curves[[i]], col = pal[i], lwd = 2, lty = line_types[(i - 1L) %% 3L + 1L])
  }

  # Top legend & bottom caption overlay
  par(oma = rep(0, 4), fig = c(0, 1, 0, 1), mar = rep(0, 4), new = TRUE)
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))

  for (j in seq_along(groups)) {
    x_group <- 0.038 + (j - 1L) * 0.324
    text(x_group, 0.955, groups[j], adj = 0, font = 2, col = col_ink, cex = 0.97)
    for (k in seq_len(3L)) {
      i      <- 3L * (j - 1L) + k
      x_item <- x_group + (k - 1L) * 0.09
      segments(x_item, 0.91, x_item + 0.031, 0.91, col = pal[i], lwd = 2.6, lty = line_types[k])
      text(x_item + 0.037, 0.91, ids[i], adj = 0, col = col_ink, cex = 0.9)
    }
  }

  caption <- paste(
    "Each sample includes genes with FPKM > 0.",
    "Whiskers show the most extreme values within 1.5 x IQR of the quartiles.",
    "Outlier points are hidden."
  )
  text(0.038, 0.047, caption, adj = 0, cex = 0.86, col = col_muted)
}

# 7. Export Figures -----------------------------------------------------------
pdf_path <- file.path(out_dir, "FPKM_distribution.pdf")
png_path <- file.path(out_dir, "FPKM_distribution.png")

pdf(pdf_path, width = 12, height = 6.2, useDingbats = FALSE)
tryCatch(draw_fpkm_figure(), finally = dev.off())

png(
  png_path,
  width  = 12,
  height = 6.2,
  units  = "in",
  res    = 300,
  type   = if (capabilities("cairo")) "cairo" else getOption("bitmapType")
)
tryCatch(draw_fpkm_figure(), finally = dev.off())

message("[INFO] Saved plots and summary in ", out_dir)
