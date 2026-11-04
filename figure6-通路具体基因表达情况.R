# ============================================================
# Forced core-gene heatmap
# LPS24h + Serine vs LPS24h
# LPS24h_1 was excluded
#
# Input DEG table columns:
# gene_id,
# LPS24h_ser_1, LPS24h_ser_2, LPS24h_ser_3, LPS24h_ser_4,
# LPS24h_1, LPS24h_2, LPS24h_3, LPS24h_4,
# LPS24h_ser, LPS24h,
# log2FoldChange, pvalue, padj,
# gene_name, gene_chr, gene_start, gene_end, gene_strand,
# gene_length, gene_biotype, gene_description, Family
#
# Output:
# Forced_core_gene_heatmap_BluePink_remove_LPS24h_1.pdf
# Forced_core_gene_heatmap_BluePink_remove_LPS24h_1.png
# Forced_core_genes_used_remove_LPS24h_1.csv
# Forced_core_genes_missing_remove_LPS24h_1.csv
# ============================================================

rm(list = ls())

# -------------------------------
# 1. Load packages
# -------------------------------

packages_cran <- c(
  "tidyverse",
  "data.table",
  "readxl",
  "pheatmap"
)

for (pkg in packages_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(tidyverse)
library(data.table)
library(readxl)
library(pheatmap)

# -------------------------------
# 2. Input and output
# -------------------------------

# 修改成你的文件路径
# 如果路径报错，可以用：input_file <- file.choose()
input_file <- "serine.csv"

out_dir <- "Forced_core_gene_heatmap_LPS24h_Ser_vs_LPS24h_remove_LPS24h_1"
dir.create(out_dir, showWarnings = FALSE)

# 如果样本列是 raw counts / normalized counts，设为 FALSE
# 如果样本列已经是 log2 表达值，设为 TRUE
expression_is_log2 <- FALSE

# -------------------------------
# 3. Blue × Pink scientific palette
# -------------------------------

col_blush_pink    <- "#FCE7EC"
col_dusty_pink    <- "#E8B3C6"
col_rose_mauve    <- "#D79AB7"
col_lavender_mist <- "#D8D4EA"
col_mist_blue     <- "#D4E6F2"
col_sky_blue      <- "#9CC6E6"
col_slate_blue    <- "#5B7FAF"
col_deep_navy     <- "#0F2B55"

heatmap_cols <- colorRampPalette(
  c(
    col_deep_navy,
    col_slate_blue,
    col_sky_blue,
    col_mist_blue,
    "white",
    col_blush_pink,
    col_dusty_pink,
    col_rose_mauve
  )
)(100)

group_colors <- c(
  "LPS24h" = col_slate_blue,
  "LPS24h_Ser" = col_dusty_pink
)

program_colors <- c(
  "Injury / Inflammation" = col_dusty_pink,
  "VEGF signaling" = col_sky_blue,
  "Proliferation / Cell cycle" = col_slate_blue
)

super_module_colors <- c(
  "Injury / Inflammation" = col_dusty_pink,
  "Repair / Proliferation / VEGF" = col_slate_blue
)

# -------------------------------
# 4. Helper functions
# -------------------------------

read_any_table <- function(file) {
  
  if (!file.exists(file)) {
    stop(paste0(
      "Cannot find input file:\n",
      file,
      "\nPlease check the path or use input_file <- file.choose()."
    ))
  }
  
  ext <- tolower(tools::file_ext(file))
  df <- NULL
  
  if (ext %in% c("xls", "xlsx")) {
    df <- tryCatch(
      {
        as.data.frame(readxl::read_excel(file))
      },
      error = function(e) {
        message("readxl failed: ", e$message)
        message("Trying data.table::fread instead...")
        NULL
      }
    )
  }
  
  if (is.null(df)) {
    df <- tryCatch(
      {
        data.table::fread(
          file,
          data.table = FALSE,
          check.names = FALSE
        )
      },
      error = function(e) {
        message("fread failed: ", e$message)
        NULL
      }
    )
  }
  
  if (is.null(df) || ncol(df) <= 1) {
    stop("Failed to read input file. Please save it as CSV and rerun.")
  }
  
  colnames(df) <- trimws(colnames(df))
  return(df)
}

clean_gene_name <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\.\\d+$", "", x)
  toupper(x)
}

format_mouse_symbol <- function(x) {
  x <- toupper(x)
  paste0(substr(x, 1, 1), tolower(substr(x, 2, nchar(x))))
}

row_zscore <- function(mat) {
  z <- t(scale(t(mat)))
  z[!is.finite(z)] <- 0
  return(z)
}

cap_matrix <- function(mat, lower = -2, upper = 2) {
  mat[mat < lower] <- lower
  mat[mat > upper] <- upper
  return(mat)
}

# -------------------------------
# 5. Forced core genes
# -------------------------------

forced_gene_table <- tibble::tribble(
  ~Program, ~Super_module, ~Gene_symbol,
  
  "Injury / Inflammation", "Injury / Inflammation", "Havcr1",
  "Injury / Inflammation", "Injury / Inflammation", "Lcn2",
  "Injury / Inflammation", "Injury / Inflammation", "Il6",
  "Injury / Inflammation", "Injury / Inflammation", "Ccl2",
  "Injury / Inflammation", "Injury / Inflammation", "Tnf",
  "Injury / Inflammation", "Injury / Inflammation", "Vcam1",
  "Injury / Inflammation", "Injury / Inflammation", "Timp1",
  "Injury / Inflammation", "Injury / Inflammation", "Spp1",
  
  "VEGF signaling", "Repair / Proliferation / VEGF", "Vegfa",
  "VEGF signaling", "Repair / Proliferation / VEGF", "Kdr",
  "VEGF signaling", "Repair / Proliferation / VEGF", "Flt1",
  "VEGF signaling", "Repair / Proliferation / VEGF", "Plcg1",
  "VEGF signaling", "Repair / Proliferation / VEGF", "Mapk1",
  "VEGF signaling", "Repair / Proliferation / VEGF", "Mapk3",
  
  "Proliferation / Cell cycle", "Repair / Proliferation / VEGF", "Ccnb1",
  "Proliferation / Cell cycle", "Repair / Proliferation / VEGF", "Cdk1",
  "Proliferation / Cell cycle", "Repair / Proliferation / VEGF", "Mki67",
  "Proliferation / Cell cycle", "Repair / Proliferation / VEGF", "Top2a",
  "Proliferation / Cell cycle", "Repair / Proliferation / VEGF", "Cdc20",
  "Proliferation / Cell cycle", "Repair / Proliferation / VEGF", "Plk1"
) %>%
  dplyr::mutate(
    Gene_upper = clean_gene_name(Gene_symbol),
    Program = factor(
      Program,
      levels = c(
        "Injury / Inflammation",
        "VEGF signaling",
        "Proliferation / Cell cycle"
      )
    ),
    Super_module = factor(
      Super_module,
      levels = c(
        "Injury / Inflammation",
        "Repair / Proliferation / VEGF"
      )
    ),
    Display_order = dplyr::row_number()
  )

write.csv(
  forced_gene_table,
  file.path(out_dir, "Forced_core_gene_list_requested.csv"),
  row.names = FALSE
)

# -------------------------------
# 6. Read DEG table
# -------------------------------

df <- read_any_table(input_file)

required_cols <- c(
  "gene_id",
  "LPS24h_ser_1",
  "LPS24h_ser_2",
  "LPS24h_ser_3",
  "LPS24h_ser_4",
  "LPS24h_1",
  "LPS24h_2",
  "LPS24h_3",
  "LPS24h_4",
  "LPS24h_ser",
  "LPS24h",
  "log2FoldChange",
  "pvalue",
  "padj",
  "gene_name"
)

missing_cols <- setdiff(required_cols, colnames(df))

if (length(missing_cols) > 0) {
  stop(
    paste0(
      "Missing required columns:\n",
      paste(missing_cols, collapse = ", ")
    )
  )
}

# 关键：去除 LPS24h_1，只保留 LPS24h_2-4
lps_cols <- c(
  "LPS24h_2",
  "LPS24h_3",
  "LPS24h_4"
)

ser_cols <- c(
  "LPS24h_ser_1",
  "LPS24h_ser_2",
  "LPS24h_ser_3",
  "LPS24h_ser_4"
)

sample_cols <- c(lps_cols, ser_cols)

message("Samples used for heatmap:")
print(sample_cols)

# -------------------------------
# 7. Prepare expression matrix
# -------------------------------

expr_df <- df %>%
  dplyr::select(
    gene_name,
    dplyr::all_of(sample_cols)
  ) %>%
  dplyr::mutate(
    gene_name = as.character(gene_name),
    Gene_upper = clean_gene_name(gene_name)
  ) %>%
  dplyr::filter(
    !is.na(Gene_upper),
    Gene_upper != "",
    Gene_upper != "-"
  )

for (s in sample_cols) {
  expr_df[[s]] <- as.numeric(gsub(",", "", as.character(expr_df[[s]])))
}

expr_df <- expr_df %>%
  dplyr::group_by(Gene_upper) %>%
  dplyr::summarise(
    Gene_display = dplyr::first(gene_name),
    dplyr::across(
      dplyr::all_of(sample_cols),
      ~ mean(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

expr_mat <- expr_df %>%
  dplyr::select(dplyr::all_of(sample_cols)) %>%
  as.matrix()

rownames(expr_mat) <- expr_df$Gene_upper

if (!expression_is_log2) {
  expr_mat <- log2(expr_mat + 1)
}

# -------------------------------
# 8. Keep only requested genes
# -------------------------------

available_genes <- rownames(expr_mat)

forced_present <- forced_gene_table %>%
  dplyr::filter(Gene_upper %in% available_genes) %>%
  dplyr::arrange(Display_order)

forced_missing <- forced_gene_table %>%
  dplyr::filter(!Gene_upper %in% available_genes) %>%
  dplyr::arrange(Display_order)

write.csv(
  forced_present,
  file.path(out_dir, "Forced_core_genes_used_remove_LPS24h_1.csv"),
  row.names = FALSE
)

write.csv(
  forced_missing,
  file.path(out_dir, "Forced_core_genes_missing_remove_LPS24h_1.csv"),
  row.names = FALSE
)

if (nrow(forced_missing) > 0) {
  message("The following requested genes were not found in the expression table:")
  print(forced_missing$Gene_symbol)
}

if (nrow(forced_present) == 0) {
  stop("None of the requested forced genes were found in the expression table.")
}

# Add DEG statistics for record
deg_stat <- df %>%
  dplyr::mutate(
    Gene_upper = clean_gene_name(gene_name),
    log2FoldChange = as.numeric(log2FoldChange),
    pvalue = as.numeric(pvalue),
    padj = as.numeric(padj)
  ) %>%
  dplyr::select(
    Gene_upper,
    log2FoldChange,
    pvalue,
    padj,
    gene_name,
    gene_description,
    Family
  ) %>%
  dplyr::group_by(Gene_upper) %>%
  dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange))) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

forced_present <- forced_present %>%
  dplyr::left_join(deg_stat, by = "Gene_upper")

write.csv(
  forced_present,
  file.path(out_dir, "Forced_core_genes_used_with_DEG_stats_remove_LPS24h_1.csv"),
  row.names = FALSE
)

# -------------------------------
# 9. Prepare heatmap matrix
# -------------------------------

selected_genes <- forced_present$Gene_upper

heatmap_mat <- expr_mat[selected_genes, , drop = FALSE]

zmat <- row_zscore(heatmap_mat)
zmat <- cap_matrix(zmat, lower = -2, upper = 2)

rownames(zmat) <- forced_present$Gene_symbol

annotation_col <- tibble(
  Sample = colnames(zmat),
  Group = dplyr::case_when(
    Sample %in% lps_cols ~ "LPS24h",
    Sample %in% ser_cols ~ "LPS24h_Ser",
    TRUE ~ "Other"
  )
) %>%
  dplyr::mutate(
    Group = factor(
      Group,
      levels = c("LPS24h", "LPS24h_Ser")
    )
  ) %>%
  as.data.frame()

rownames(annotation_col) <- annotation_col$Sample
annotation_col$Sample <- NULL

annotation_row <- forced_present %>%
  dplyr::select(
    Gene_symbol,
    Program,
    Super_module
  ) %>%
  as.data.frame()

rownames(annotation_row) <- annotation_row$Gene_symbol
annotation_row$Gene_symbol <- NULL

annotation_colors <- list(
  Group = group_colors,
  Program = program_colors,
  Super_module = super_module_colors
)

program_order_vec <- as.character(forced_present$Program)
gaps_row <- which(program_order_vec[-1] != program_order_vec[-length(program_order_vec)])

col_group <- as.character(annotation_col[colnames(zmat), "Group"])
gaps_col <- which(col_group[-1] != col_group[-length(col_group)])

breaks_use <- seq(-2, 2, length.out = 101)

# -------------------------------
# 10. Draw heatmap
# -------------------------------

heatmap_height <- max(4.8, 0.32 * nrow(zmat) + 1.8)
heatmap_width <- max(6.8, 0.48 * ncol(zmat) + 3.8)

pheatmap::pheatmap(
  zmat,
  color = heatmap_cols,
  breaks = breaks_use,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_row = gaps_row,
  gaps_col = gaps_col,
  annotation_row = annotation_row,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 9,
  fontsize_row = 9,
  fontsize_col = 9,
  angle_col = 45,
  border_color = "white",
  main = "Forced core genes of serine-reversed injury and repair programs",
  filename = file.path(out_dir, "Forced_core_gene_heatmap_BluePink_remove_LPS24h_1.pdf"),
  width = heatmap_width,
  height = heatmap_height
)

png(
  filename = file.path(out_dir, "Forced_core_gene_heatmap_BluePink_remove_LPS24h_1.png"),
  width = heatmap_width,
  height = heatmap_height,
  units = "in",
  res = 600
)

pheatmap::pheatmap(
  zmat,
  color = heatmap_cols,
  breaks = breaks_use,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_row = gaps_row,
  gaps_col = gaps_col,
  annotation_row = annotation_row,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize = 9,
  fontsize_row = 9,
  fontsize_col = 9,
  angle_col = 45,
  border_color = "white",
  main = "Forced core genes of serine-reversed injury and repair programs"
)

dev.off()

# -------------------------------
# 11. Save matrices
# -------------------------------

write.csv(
  heatmap_mat,
  file.path(out_dir, "Forced_core_gene_heatmap_log_expression_matrix_remove_LPS24h_1.csv")
)

write.csv(
  zmat,
  file.path(out_dir, "Forced_core_gene_heatmap_row_zscore_matrix_remove_LPS24h_1.csv")
)

cat("\nForced core-gene heatmap finished.\n")
cat("LPS24h_1 was excluded.\n")
cat("Samples used:\n")
print(sample_cols)
cat("Results saved in:\n", normalizePath(out_dir), "\n")
