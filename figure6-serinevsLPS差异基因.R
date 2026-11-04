# ============================================================
# Volcano plot for DEG results
# Blue × Pink Gradient Scientific Palette
#
# Required columns:
# gene_id, log2FoldChange, pvalue, padj, gene_name, ...
# ============================================================

rm(list = ls())

# -------------------------------
# 1. Load packages
# -------------------------------

packages <- c(
  "tidyverse",
  "ggrepel",
  "readxl",
  "data.table",
  "scales"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(tidyverse)
library(ggrepel)
library(readxl)
library(data.table)
library(scales)

# -------------------------------
# 2. Input and output
# -------------------------------

# 改成你的差异基因列表路径
# 支持 .csv, .tsv, .txt, .xls, .xlsx
setwd("C:/Users/86156/Desktop")
input_file <- "serine.csv"

out_dir <- "Volcano_plot_results"
dir.create(out_dir, showWarnings = FALSE)

comparison_title <- "LPS 24 h + Serine vs LPS 24 h"

# 差异阈值
log2fc_cut <- 1
padj_cut <- 0.05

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

col_up    <- "#D79AB7"   # pink / upregulated
col_down  <- "#5B7FAF"   # blue / downregulated
col_other <- "grey78"
col_text  <- "#333333"
col_grid  <- "#E8E8E8"

theme_volcano_bp <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = base_size + 2,
        color = col_text
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = base_size,
        color = col_text
      ),
      axis.text = element_text(color = col_text),
      axis.title = element_text(color = col_text, face = "bold"),
      axis.line = element_line(color = col_text, linewidth = 0.5),
      axis.ticks = element_line(color = col_text, linewidth = 0.4),
      legend.position = "none",
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

# -------------------------------
# 4. Read DEG table
# -------------------------------

read_deg_table <- function(file) {
  
  if (!file.exists(file)) {
    stop(paste0("Cannot find input file: ", file))
  }
  
  ext <- tools::file_ext(file) %>% tolower()
  
  if (ext %in% c("xls", "xlsx")) {
    df <- as.data.frame(readxl::read_excel(file))
  } else if (ext %in% c("tsv", "txt")) {
    df <- data.table::fread(file, data.table = FALSE, sep = "\t")
  } else if (ext %in% c("csv")) {
    df <- data.table::fread(file, data.table = FALSE)
  } else {
    df <- data.table::fread(file, data.table = FALSE)
  }
  
  colnames(df) <- trimws(colnames(df))
  return(df)
}

deg <- read_deg_table(input_file)

# -------------------------------
# 5. Check required columns
# -------------------------------

required_cols <- c("log2FoldChange", "pvalue", "padj", "gene_name")

missing_cols <- setdiff(required_cols, colnames(deg))

if (length(missing_cols) > 0) {
  stop(
    paste0(
      "Missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  )
}

deg <- deg %>%
  mutate(
    gene_name = as.character(gene_name),
    log2FoldChange = as.numeric(log2FoldChange),
    pvalue = as.numeric(pvalue),
    padj = as.numeric(padj)
  ) %>%
  filter(
    !is.na(gene_name),
    gene_name != "",
    is.finite(log2FoldChange),
    !is.na(padj)
  )

# 防止 padj = 0 导致 -log10(0) = Inf
min_nonzero_padj <- min(deg$padj[deg$padj > 0], na.rm = TRUE)

deg <- deg %>%
  mutate(
    padj_plot = ifelse(padj <= 0, min_nonzero_padj, padj),
    neg_log10_padj = -log10(padj_plot),
    Regulation = case_when(
      padj < padj_cut & log2FoldChange >= log2fc_cut ~ "Up",
      padj < padj_cut & log2FoldChange <= -log2fc_cut ~ "Down",
      TRUE ~ "Not significant"
    ),
    Regulation = factor(
      Regulation,
      levels = c("Down", "Not significant", "Up")
    )
  )

# -------------------------------
# 6. Label selected genes
# -------------------------------

label_genes_down <- c(
  "Lcn2",
  "Havcr1",
  "Il6",
  "Ccl2",
  "Tnf"
)

label_genes_up <- c(
  "Kdr",
  "Flt1",
  "Plcg1",
  "Ccnb1",
  "Cdk1",
  "Mki67"
)

label_genes <- c(label_genes_down, label_genes_up)

label_map <- tibble(
  gene_upper = toupper(label_genes),
  label_show = label_genes
)

deg <- deg %>%
  mutate(
    gene_upper = toupper(gene_name)
  ) %>%
  left_join(label_map, by = "gene_upper") %>%
  mutate(
    Label = ifelse(!is.na(label_show), label_show, NA_character_)
  )

label_df <- deg %>%
  filter(!is.na(Label))

# 如果同一个 gene_name 有多行，只保留 padj 最小的一行用于标注
label_df <- label_df %>%
  group_by(Label) %>%
  arrange(padj, desc(abs(log2FoldChange))) %>%
  slice(1) %>%
  ungroup()

# -------------------------------
# 7. Count DEG numbers
# -------------------------------

n_up <- sum(deg$Regulation == "Up", na.rm = TRUE)
n_down <- sum(deg$Regulation == "Down", na.rm = TRUE)

cat("Down:", n_down, "\n")
cat("Up:", n_up, "\n")

# -------------------------------
# 8. Volcano plot
# -------------------------------

x_lim <- max(abs(deg$log2FoldChange), na.rm = TRUE)
x_lim <- ceiling(x_lim)

y_lim <- max(deg$neg_log10_padj, na.rm = TRUE)
y_lim <- ceiling(y_lim)

p_volcano <- ggplot(
  deg,
  aes(x = log2FoldChange, y = neg_log10_padj)
) +
  geom_point(
    data = deg %>% filter(Regulation == "Not significant"),
    aes(fill = Regulation),
    shape = 21,
    size = 1.4,
    color = "white",
    stroke = 0.05,
    alpha = 0.75
  ) +
  geom_point(
    data = deg %>% filter(Regulation == "Down"),
    aes(fill = Regulation),
    shape = 21,
    size = 1.8,
    color = "white",
    stroke = 0.08,
    alpha = 0.95
  ) +
  geom_point(
    data = deg %>% filter(Regulation == "Up"),
    aes(fill = Regulation),
    shape = 21,
    size = 1.8,
    color = "white",
    stroke = 0.08,
    alpha = 0.95
  ) +
  geom_vline(
    xintercept = c(-log2fc_cut, log2fc_cut),
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.45
  ) +
  geom_hline(
    yintercept = -log10(padj_cut),
    linetype = "dashed",
    color = "grey55",
    linewidth = 0.45
  ) +
  ggrepel::geom_text_repel(
    data = label_df,
    aes(label = Label),
    size = 3.6,
    color = col_text,
    fontface = "italic",
    box.padding = 0.35,
    point.padding = 0.25,
    segment.color = "grey45",
    segment.linewidth = 0.35,
    min.segment.length = 0,
    max.overlaps = Inf
  ) +
  annotate(
    "text",
    x = -x_lim * 0.78,
    y = y_lim * 0.96,
    label = paste0("Down: ", comma(n_down)),
    color = col_slate_blue,
    fontface = "bold",
    size = 4.4
  ) +
  annotate(
    "text",
    x = x_lim * 0.78,
    y = y_lim * 0.96,
    label = paste0("Up: ", comma(n_up)),
    color = col_rose_mauve,
    fontface = "bold",
    size = 4.4
  ) +
  annotate(
    "text",
    x = x_lim * 0.88,
    y = -log10(padj_cut) + 0.25,
    label = "FDR\n= 0.05",
    color = col_text,
    size = 3.5,
    hjust = 0
  ) +
  scale_fill_manual(
    values = c(
      "Down" = col_slate_blue,
      "Not significant" = col_other,
      "Up" = col_rose_mauve
    )
  ) +
  scale_x_continuous(
    limits = c(-x_lim, x_lim),
    expand = expansion(mult = c(0.03, 0.03))
  ) +
  scale_y_continuous(
    limits = c(0, y_lim * 1.05),
    expand = expansion(mult = c(0.02, 0.04))
  ) +
  labs(
    title = comparison_title,
    x = expression(Log[2]~fold~change),
    y = expression(-Log[10]~"(adjusted P value)")
  ) +
  theme_volcano_bp(base_size = 12)

print(p_volcano)

# -------------------------------
# 9. Save plot and table
# -------------------------------

ggsave(
  file.path(out_dir, "Volcano_LPS24h_ser_vs_LPS24h_BluePink.pdf"),
  p_volcano,
  width = 5.2,
  height = 4.8,
  device = cairo_pdf
)

ggsave(
  file.path(out_dir, "Volcano_LPS24h_ser_vs_LPS24h_BluePink.png"),
  p_volcano,
  width = 5.2,
  height = 4.8,
  dpi = 600
)

write.csv(
  deg,
  file.path(out_dir, "Volcano_input_with_regulation_and_labels.csv"),
  row.names = FALSE
)

write.csv(
  label_df,
  file.path(out_dir, "Volcano_labeled_genes.csv"),
  row.names = FALSE
)

cat("\nVolcano plot finished.\n")
cat("Results saved in:", normalizePath(out_dir), "\n")
