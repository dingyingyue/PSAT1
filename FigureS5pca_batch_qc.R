#!/usr/bin/env Rscript

# Paired PCA for the two RNA-seq sequencing batches, before and after ComBat-seq.
# Core purpose: display how the sample-level expression structure changes after
# batch adjustment while retaining the biological timepoint groups in the model.
# The batch/timepoint design is partially confounded; interpret the corrected
# PCA as a QC visualization, not as proof that batch and biology are separable.

suppressPackageStartupMessages({
  library(sva)
  library(edgeR)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop(paste(
    "Usage: Rscript pca_batch_qc.R <batch1_counts.tsv> <batch2_counts.tsv> [output_dir] [comma_separated_samples_to_exclude]",
    "Batch 1 should contain control, LPS3, LPS6, and LPS12 samples.",
    "Batch 2 should contain con24h, con48h, LPS24h, and LPS48h samples.",
    sep = "\n"
  ))
}

file_batch1 <- normalizePath(args[[1]], mustWork = TRUE)
file_batch2 <- normalizePath(args[[2]], mustWork = TRUE)
out_dir <- if (length(args) >= 3L) args[[3]] else "pca_batch_qc_output"
excluded_samples <- if (length(args) >= 4L && nzchar(args[[4]])) {
  strsplit(args[[4]], ",", fixed = TRUE)[[1]]
} else {
  character()
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

read_counts <- function(path) {
  dat <- read.delim(
    path,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
  )
  if (!"gene_id" %in% names(dat)) stop("Missing required column: gene_id")
  dat
}

dat1 <- read_counts(file_batch1)
dat2 <- read_counts(file_batch2)

sample_cols1 <- grep("^(LPS12|LPS3|LPS6|control)_", names(dat1), value = TRUE)
sample_cols2 <- grep("^(con24h|con48h|LPS24h|LPS48h)_", names(dat2), value = TRUE)
if (length(sample_cols1) == 0L || length(sample_cols2) == 0L) {
  stop("Could not identify sample columns from the expected sample-name patterns.")
}
if (anyDuplicated(sample_cols1) || anyDuplicated(sample_cols2) ||
    length(intersect(sample_cols1, sample_cols2)) > 0L) {
  stop("Sample names must be unique across both batches.")
}
all_sample_names <- c(sample_cols1, sample_cols2)
if (length(setdiff(excluded_samples, all_sample_names)) > 0L) {
  stop("Requested excluded sample(s) not found: ", paste(setdiff(excluded_samples, all_sample_names), collapse = ", "))
}
sample_cols1 <- setdiff(sample_cols1, excluded_samples)
sample_cols2 <- setdiff(sample_cols2, excluded_samples)
if (length(sample_cols1) == 0L || length(sample_cols2) == 0L) {
  stop("Each sequencing batch must retain at least one sample.")
}

collapse_count_table <- function(dat, sample_cols) {
  x <- dat[, c("gene_id", sample_cols), drop = FALSE]
  x <- x[!is.na(x$gene_id) & nzchar(x$gene_id), , drop = FALSE]
  for (nm in sample_cols) x[[nm]] <- as.numeric(x[[nm]])
  if (any(!is.finite(as.matrix(x[, sample_cols, drop = FALSE]))) ||
      any(as.matrix(x[, sample_cols, drop = FALSE]) < 0)) {
    stop("Count matrix contains non-finite or negative values.")
  }
  aggregate(. ~ gene_id, data = x, FUN = sum, na.rm = TRUE)
}

count1 <- collapse_count_table(dat1, sample_cols1)
count2 <- collapse_count_table(dat2, sample_cols2)
merged <- merge(count1, count2, by = "gene_id", all = FALSE, sort = FALSE)
if (nrow(merged) == 0L) stop("The two batches have no shared gene_id values.")

sample_names <- c(sample_cols1, sample_cols2)
count_mat <- as.matrix(merged[, sample_names, drop = FALSE])
storage.mode(count_mat) <- "numeric"
rownames(count_mat) <- merged$gene_id

# ComBat-seq models raw count data and returns integer-valued adjusted counts.
# The supplied tables contain fractional values, so this reproduces the rounding
# step present in the existing analysis workflow and records its extent below.
fractional_values <- sum(abs(count_mat - round(count_mat)) > 1e-8)
count_mat <- round(count_mat)
storage.mode(count_mat) <- "integer"

batch <- ifelse(sample_names %in% sample_cols1, "Batch 1", "Batch 2")
group <- rep(NA_character_, length(sample_names))
group[grepl("^control_", sample_names)] <- "Control"
group[grepl("^con24h_", sample_names)] <- "Control"
group[grepl("^con48h_", sample_names)] <- "Control"
group[grepl("^LPS3_", sample_names)] <- "LPS 3 h"
group[grepl("^LPS6_", sample_names)] <- "LPS 6 h"
group[grepl("^LPS12_", sample_names)] <- "LPS 12 h"
group[grepl("^LPS24h_", sample_names)] <- "LPS 24 h"
group[grepl("^LPS48h_", sample_names)] <- "LPS 48 h"
if (anyNA(group)) stop("Unrecognized sample names: ", paste(sample_names[is.na(group)], collapse = ", "))

metadata <- data.frame(
  sample = sample_names,
  batch = factor(batch, levels = c("Batch 1", "Batch 2")),
  group = factor(group, levels = c("Control", "LPS 3 h", "LPS 6 h", "LPS 12 h", "LPS 24 h", "LPS 48 h")),
  stringsAsFactors = FALSE
)
rownames(metadata) <- metadata$sample
write.table(metadata, file.path(out_dir, "sample_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(as.data.frame.matrix(table(metadata$batch, metadata$group)),
            file.path(out_dir, "batch_by_group_sample_counts.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(
  data.frame(sample = sample_names, batch = metadata$batch, group = metadata$group,
             estimated_count_sum = colSums(count_mat), stringsAsFactors = FALSE),
  file.path(out_dir, "sample_library_size_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE
)

# Remove low-expression genes before correction and PCA.
keep <- rowSums(count_mat >= 10L) >= 3L
count_filt <- count_mat[keep, , drop = FALSE]
if (nrow(count_filt) < 2L) stop("Too few genes remain after low-count filtering.")

combat_warnings <- character()
combat_counts <- withCallingHandlers(
  sva::ComBat_seq(
    counts = count_filt,
    batch = metadata$batch,
    group = metadata$group
  ),
  warning = function(w) {
    combat_warnings <<- c(combat_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
combat_counts <- round(combat_counts)
writeLines(if (length(combat_warnings)) unique(combat_warnings) else "No warnings from ComBat_seq.",
           file.path(out_dir, "ComBat_seq_warnings.txt"))

log_cpm_before <- edgeR::cpm(count_filt, log = TRUE, prior.count = 1)
log_cpm_after <- edgeR::cpm(combat_counts, log = TRUE, prior.count = 1)

# Use one shared set of the 2,000 most variable genes for both panels so the
# before/after comparison is based on the same features.
gene_var <- apply(log_cpm_before, 1, var)
gene_var <- gene_var[is.finite(gene_var) & gene_var > 0]
top_n <- min(2000L, length(gene_var))
if (top_n < 2L) stop("Too few variable genes are available for PCA.")
top_genes <- names(sort(gene_var, decreasing = TRUE))[seq_len(top_n)]

run_pca <- function(expr, panel_title, label_samples = FALSE) {
  pca <- prcomp(t(expr[top_genes, , drop = FALSE]), center = TRUE, scale. = FALSE)
  variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  coords <- data.frame(
    sample = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    stringsAsFactors = FALSE
  )
  coords <- merge(coords, metadata, by = "sample", sort = FALSE)
  coords$sample <- factor(coords$sample, levels = sample_names)

  p <- ggplot(coords, aes(PC1, PC2)) +
    geom_point(aes(colour = group, shape = batch), size = 3.0, stroke = 0.3) +
    scale_colour_manual(values = c(
      "Control" = "#8A8A8A",
      "LPS 3 h" = "#0072B2",
      "LPS 6 h" = "#009E73",
      "LPS 12 h" = "#CC79A7",
      "LPS 24 h" = "#E69F00",
      "LPS 48 h" = "#D55E00"
    ), drop = FALSE) +
    scale_shape_manual(values = c("Batch 1" = 16, "Batch 2" = 17), drop = FALSE) +
    labs(
      title = panel_title,
      x = sprintf("PC1 (%.1f%%)", variance[1]),
      y = sprintf("PC2 (%.1f%%)", variance[2]),
      colour = "Group",
      shape = "Sequencing batch"
    ) +
    theme_classic(base_size = 9, base_family = "sans") +
    theme(
      plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 8, colour = "#222222"),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7.5),
      legend.position = "bottom"
    )
  if (label_samples) {
    p <- p + ggrepel::geom_text_repel(
      aes(label = sample), size = 2.2, colour = "#222222", max.overlaps = Inf,
      box.padding = 0.22, point.padding = 0.12, min.segment.length = 0,
      seed = 20261104, show.legend = FALSE
    )
  }
  list(plot = p, coordinates = coords, variance = variance)
}

p_before <- run_pca(log_cpm_before, "Before ComBat-seq")
p_after <- run_pca(log_cpm_after, "After ComBat-seq")
p_before_labeled <- run_pca(log_cpm_before, "Before ComBat-seq", label_samples = TRUE)
p_after_labeled <- run_pca(log_cpm_after, "After ComBat-seq", label_samples = TRUE)
figure <- (p_before$plot | p_after$plot) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 10))

ggsave(file.path(out_dir, "PCA_before_after_ComBat-seq.pdf"), figure,
       width = 12, height = 6.5, units = "in", device = "pdf")
ggsave(file.path(out_dir, "PCA_before_after_ComBat-seq.png"), figure,
       width = 12, height = 6.5, units = "in", dpi = 600, bg = "white")
labelled_figure <- (p_before_labeled$plot | p_after_labeled$plot) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 10))
ggsave(file.path(out_dir, "PCA_with_sample_labels.png"), labelled_figure,
       width = 14, height = 7.5, units = "in", dpi = 350, bg = "white")
ggsave(file.path(out_dir, "PCA_with_sample_labels.pdf"), labelled_figure,
       width = 14, height = 7.5, units = "in", device = "pdf")

coords_before <- p_before$coordinates
coords_before$processing <- "Before ComBat-seq"
coords_after <- p_after$coordinates
coords_after$processing <- "After ComBat-seq"
coordinates <- rbind(coords_before, coords_after)
write.table(coordinates, file.path(out_dir, "PCA_coordinates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
variance_summary <- data.frame(
  processing = c("Before ComBat-seq", "After ComBat-seq"),
  PC1_percent = c(p_before$variance[1], p_after$variance[1]),
  PC2_percent = c(p_before$variance[2], p_after$variance[2])
)
write.table(variance_summary, file.path(out_dir, "PCA_variance_explained.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_id = rownames(combat_counts), combat_counts, check.names = FALSE),
            file.path(out_dir, "ComBat_seq_adjusted_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

notes <- c(
  paste0("Samples: ", nrow(metadata)),
  paste0("Batch 1 samples: ", sum(metadata$batch == "Batch 1")),
  paste0("Batch 2 samples: ", sum(metadata$batch == "Batch 2")),
  paste0("Genes retained after count filter: ", nrow(count_filt)),
  paste0("Variable genes used for both PCA panels: ", top_n),
  paste0("Fractional values rounded to integers before ComBat-seq: ", fractional_values),
  paste0("Samples excluded for this run: ", if (length(excluded_samples)) paste(excluded_samples, collapse = ", ") else "none"),
  paste0("ComBat-seq warnings captured: ", length(combat_warnings)),
  "PCA input: log2 CPM with prior.count=1; genes with counts >=10 in at least 3 samples retained.",
  paste0("PCA features: the top ", top_n, " genes by pre-correction logCPM variance, reused for both panels."),
  paste0("R version: ", getRversion(), "; sva: ", packageVersion("sva"), "; edgeR: ", packageVersion("edgeR")),
  "PCA is a QC visualization. LPS 3/6/12 h occur only in Batch 1 and LPS 24/48 h only in Batch 2; controls are represented in both batches.",
  "Batch and timepoint are partially confounded. Do not interpret PCA after correction as proof that batch and biological time effects are fully separable."
)
writeLines(notes, file.path(out_dir, "analysis_notes.txt"))

message("PCA outputs written to: ", normalizePath(out_dir))
