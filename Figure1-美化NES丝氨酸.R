# 载入必要包
library(ggplot2)
library(dplyr)
library(readr)
library(RColorBrewer)
setwd("C:/Users/86156/Desktop/补充生信/sva_ComBat_seq_output_remove_LPS24h_1/dynamic_NES_and_leading_genes_after_ComBat_FINAL_v2")
# 读取数据
df <- read.csv("GSEA_serine_results_all_timepoints_after_ComBat.csv", header = TRUE, stringsAsFactors = FALSE)
rm(list = ls())
library(ggplot2)
library(dplyr)
library(readr)
rm(list = ls())
# 读取数据
library(ggplot2)
library(dplyr)
library(readr)
library(scales)

# =========================
# 1. 读取数据
# =========================
df <- read.csv(
  "你的数据文件.csv",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# 如果是 txt/tsv 文件，用这个：
# df <- read.delim(
#   "你的数据文件.txt",
#   header = TRUE,
#   stringsAsFactors = FALSE,
#   check.names = FALSE
# )

# =========================
# 2. 整理数据
# =========================
time_levels <- c("3h", "6h", "12h", "24h", "48h")

df <- df %>%
  mutate(
    time = factor(time, levels = time_levels),
    NES = as.numeric(NES),
    padj = as.numeric(padj),
    sig_label = as.character(sig_label)
  ) %>%
  arrange(time)

# =========================
# 3. 绿-蓝配色
#    NES 数值越大，颜色越深蓝
#    例如 -0.67 比 -3.0 更深蓝
# =========================
cell_green_blue_palette <- c(
  "#DFF2D8",  # very light green
  "#A8DFA0",  # soft green
  "#CFE9E8",  # pale cyan
  "#A6CFF2",  # soft blue
  "#4A90E2",  # bright blue
  "#1F5FAE"   # deep blue
)

y_min <- min(df$NES, na.rm = TRUE)
y_max <- max(df$NES, na.rm = TRUE)
y_range <- y_max - y_min

# =========================
# 4. 绘图
# =========================
p <- ggplot(df, aes(x = time, y = NES, group = pathway)) +
  
  # 折线统一颜色
  geom_line(
    color = "#303030",
    linewidth = 1.15
  ) +
  
  # 点按 NES 上色
  geom_point(
    aes(fill = NES),
    shape = 21,
    size = 5.5,
    color = "#202020",
    stroke = 0.9
  ) +
  
  # 每个点标显著性
  geom_text(
    aes(label = sig_label),
    vjust = -1.15,
    size = 5,
    color = "#202020",
    fontface = "bold"
  )+
  
  scale_fill_gradientn(
    colors = cell_green_blue_palette,
    limits = c(y_min, y_max),
    name = "NES"
  ) +
  
  scale_y_continuous(
    limits = c(y_min - 0.15 * y_range, y_max + 0.28 * y_range),
    breaks = pretty_breaks(n = 5)
  ) +
  
  labs(
    title = "Dynamic GSEA enrichment of serine metabolism during SA-AKI",
    x = "Time after LPS treatment",
    y = "Normalized enrichment score"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    panel.background = element_rect(fill = "#FAF8F2", color = NA),
    plot.background = element_rect(fill = "#FAF8F2", color = NA),
    
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    
    axis.line = element_line(color = "#202020", linewidth = 0.75),
    axis.ticks = element_line(color = "#202020", linewidth = 0.75),
    axis.text = element_text(color = "#202020", size = 12),
    axis.title = element_text(color = "#202020", size = 14),
    
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 15,
      color = "#202020"
    ),
    
    legend.position = "right",
    legend.title = element_text(size = 12, color = "#202020"),
    legend.text = element_text(size = 10, color = "#202020"),
    
    # 关键参数：让图更宽、更扁
    aspect.ratio = 0.45
  )

# 显示图
print(p)

# =========================
# 5. 保存 PDF
# =========================
ggsave(
  filename = "NES_dynamic_lineplot_green_blue_Cell_style_wide.pdf",
  plot = p,
  width = 9,
  height = 4,
  device = cairo_pdf
)
