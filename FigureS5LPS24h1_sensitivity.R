#!/usr/bin/env Rscript

# Reproduce the 24-h transcriptomic comparisons in the existing Figure 4
# analysis twice: first with LPS24h_1 excluded, then with it included.
# The method follows Figure4-丝氨酸补充生信.R (log2(expression + 1),
# gene-wise Welch t-tests, Benjamini-Hochberg adjustment).

args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args) >= 1L) args[[1]] else stop("Provide gene_count.xls")
outdir <- if (length(args) >= 2L) args[[2]] else "LPS24h1_sensitivity_output"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dat <- read.delim(input, header = TRUE, sep = "\t", check.names = FALSE,
                  quote = "", comment.char = "", stringsAsFactors = FALSE)
if (!"gene_name" %in% names(dat)) stop("gene_count.xls needs a gene_name column")

control_cols <- c(paste0("con24h_", 1:4), paste0("con48h_", 1:4))
aki_all_cols <- paste0("LPS24h_", 1:4)
ser_cols <- paste0("LPS24h_ser_", 1:4)
required <- c(control_cols, aki_all_cols, ser_cols)
missing <- setdiff(required, names(dat))
if (length(missing)) stop("Missing sample columns: ", paste(missing, collapse = ", "))

selected <- dat[, c("gene_name", required), drop = FALSE]
selected$gene_name <- trimws(as.character(selected$gene_name))
selected <- selected[!is.na(selected$gene_name) & selected$gene_name != "" & selected$gene_name != "-", , drop = FALSE]
for (nm in required) {
  selected[[nm]] <- suppressWarnings(as.numeric(gsub(",", "", as.character(selected[[nm]]))))
}

# Match the existing analysis: duplicate gene symbols are collapsed by mean.
gene_names <- unique(selected$gene_name)
expr <- vapply(required, function(nm) {
  vapply(gene_names, function(g) mean(selected[[nm]][selected$gene_name == g], na.rm = TRUE), numeric(1))
}, numeric(length(gene_names)))
rownames(expr) <- gene_names
colnames(expr) <- required
expr[!is.finite(expr)] <- NA_real_
log_expr <- log2(expr + 1)

row_t_test <- function(case_mat, control_mat) {
  vapply(seq_len(nrow(case_mat)), function(i) {
    x <- as.numeric(case_mat[i, ])
    y <- as.numeric(control_mat[i, ])
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    if (length(x) < 2L || length(y) < 2L || (sd(x) == 0 && sd(y) == 0)) return(NA_real_)
    suppressWarnings(tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_))
  }, numeric(1))
}

make_de <- function(case_cols, control_cols, contrast) {
  case_mat <- log_expr[, case_cols, drop = FALSE]
  ctrl_mat <- log_expr[, control_cols, drop = FALSE]
  mean_case <- rowMeans(case_mat, na.rm = TRUE)
  mean_ctrl <- rowMeans(ctrl_mat, na.rm = TRUE)
  log2fc <- mean_case - mean_ctrl
  pvalue <- row_t_test(case_mat, ctrl_mat)
  var_case <- apply(case_mat, 1, var, na.rm = TRUE)
  var_ctrl <- apply(ctrl_mat, 1, var, na.rm = TRUE)
  t_stat <- log2fc / sqrt(var_case / ncol(case_mat) + var_ctrl / ncol(ctrl_mat))
  data.frame(Gene = rownames(log_expr), contrast = contrast,
             n_case = ncol(case_mat), n_control = ncol(ctrl_mat),
             mean_case = mean_case, mean_control = mean_ctrl, log2FC = log2fc,
             t_stat = t_stat, pvalue = pvalue,
             padj = p.adjust(pvalue, method = "BH"),
             stringsAsFactors = FALSE)
}

run_set <- function(include_outlier) {
  aki_cols <- if (include_outlier) aki_all_cols else setdiff(aki_all_cols, "LPS24h_1")
  label <- if (include_outlier) "including_LPS24h_1" else "excluding_LPS24h_1"
  list(
    label = label,
    AKI24_vs_Control = make_de(aki_cols, control_cols, "AKI24_vs_Control"),
    Ser24_vs_AKI24 = make_de(ser_cols, aki_cols, "Ser24_vs_AKI24")
  )
}

excluded <- run_set(FALSE)
included <- run_set(TRUE)

compare_de <- function(a, b, contrast) {
  x <- a[[contrast]]
  y <- b[[contrast]]
  m <- merge(x, y, by = "Gene", suffixes = c("_excluded", "_included"), sort = FALSE)
  sig_x <- m$padj_excluded < 0.05
  sig_y <- m$padj_included < 0.05
  sig_x[is.na(sig_x)] <- FALSE
  sig_y[is.na(sig_y)] <- FALSE
  top_x <- head(m$Gene[order(m$pvalue_excluded, na.last = NA)], 100)
  top_y <- head(m$Gene[order(m$pvalue_included, na.last = NA)], 100)
  data.frame(
    contrast = contrast,
    genes_compared = nrow(m),
    n_case_excluded = unique(x$n_case),
    n_case_included = unique(y$n_case),
    n_control = unique(x$n_control),
    spearman_log2FC = suppressWarnings(cor(m$log2FC_excluded, m$log2FC_included, method = "spearman", use = "complete.obs")),
    spearman_t_stat = suppressWarnings(cor(m$t_stat_excluded, m$t_stat_included, method = "spearman", use = "complete.obs")),
    FDR05_excluded = sum(sig_x),
    FDR05_included = sum(sig_y),
    FDR05_overlap = sum(sig_x & sig_y),
    Jaccard_FDR05 = if (sum(sig_x | sig_y) == 0L) NA_real_ else sum(sig_x & sig_y) / sum(sig_x | sig_y),
    top100_p_overlap = length(intersect(top_x, top_y)),
    stringsAsFactors = FALSE
  )
}

make_reversal <- function(set) {
  aki <- set$AKI24_vs_Control[, c("Gene", "log2FC")]
  names(aki)[2] <- "AKI24_vs_Control_log2FC"
  ser <- set$Ser24_vs_AKI24[, c("Gene", "log2FC")]
  names(ser)[2] <- "Ser24_vs_AKI24_log2FC"
  rev <- merge(aki, ser, by = "Gene", sort = FALSE)
  rev$Category <- ifelse(
    rev$AKI24_vs_Control_log2FC > 0.25 & rev$Ser24_vs_AKI24_log2FC < -0.25,
    "AKI-up reversed by serine",
    ifelse(
      rev$AKI24_vs_Control_log2FC < -0.25 & rev$Ser24_vs_AKI24_log2FC > 0.25,
      "AKI-down restored by serine",
      "Other"
    )
  )
  rev$analysis <- set$label
  rev
}

summary <- rbind(
  compare_de(excluded, included, "AKI24_vs_Control"),
  compare_de(excluded, included, "Ser24_vs_AKI24")
)

for (set in list(excluded, included)) {
  for (contrast in c("AKI24_vs_Control", "Ser24_vs_AKI24")) {
    write.csv(set[[contrast]], file.path(outdir, paste0(set$label, "_", contrast, ".csv")), row.names = FALSE)
  }
}
write.csv(summary, file.path(outdir, "sensitivity_summary.csv"), row.names = FALSE)

rev_all <- rbind(make_reversal(excluded), make_reversal(included))
write.csv(rev_all, file.path(outdir, "disease_reversal_gene_level_sensitivity.csv"), row.names = FALSE)
rev_summary <- as.data.frame(table(analysis = rev_all$analysis, Category = rev_all$Category), stringsAsFactors = FALSE)
names(rev_summary)[3] <- "n_genes"
write.csv(rev_summary, file.path(outdir, "disease_reversal_summary_sensitivity.csv"), row.names = FALSE)

# Export the key manuscript-relevant genes when present in the expression table.
key_genes <- c("Psat1", "Psph", "Phgdh", "Kdr", "Vegfr2", "Plcg1", "Mapk3", "Mki67", "Lrp2", "Cubn", "Havcr1", "Lcn2", "Kim1", "Ngal")
key_tables <- list()
for (contrast in c("AKI24_vs_Control", "Ser24_vs_AKI24")) {
  for (set in list(excluded, included)) {
    tab <- set[[contrast]]
    hit <- toupper(tab$Gene) %in% toupper(key_genes)
    if (any(hit)) {
      z <- tab[hit, ]
      z$analysis <- set$label
      key_tables[[length(key_tables) + 1L]] <- z
    }
  }
}
if (length(key_tables)) write.csv(do.call(rbind, key_tables), file.path(outdir, "key_gene_sensitivity.csv"), row.names = FALSE)

notes <- c(
  "Sensitivity analysis of the 24-h transcriptomic comparisons.",
  paste0("Input: ", normalizePath(input, mustWork = TRUE)),
  "Method copied from Figure4-丝氨酸补充生信.R: duplicate gene symbols averaged; log2(expression+1); gene-wise Welch t-test; BH correction.",
  "Excluded version: LPS24h_2-4 versus pooled controls; serine group versus LPS24h_2-4.",
  "Included version: LPS24h_1-4 versus pooled controls; serine group versus LPS24h_1-4.",
  "This evaluates sensitivity of the 24-h group comparisons to this sample; it does not establish that the sample failed technical QC."
)
writeLines(notes, file.path(outdir, "analysis_notes.txt"))
print(summary)
message("Sensitivity outputs written to: ", normalizePath(outdir))
