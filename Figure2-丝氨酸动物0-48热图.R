# Animal kidney 0-48 h amino-acid figures
# Output: editable vector PDFs for Adobe Illustrator
#
# Figures:
# 1. 0-48 h amino-acid heatmap using raw abundance values
# 2. 0-48 h serine change: fold change vs 0 h
# 3. 0-48 h serine fraction: Ser / total amino acids (%)
#
# Default input:
# /home/data/t120501/yangyangyang/DYY/质谱数据.xlsx

input_file <- "/home/data/t120501/yangyangyang/DYY/质谱数据.xlsx"
output_dir <- "/home/data/t120501/yangyangyang/DYY/animal_0_48h_vector_pdf"

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(output_dir, "tables"), showWarnings = FALSE, recursive = TRUE)

required_packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "scales")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them first:\n",
    "install.packages(c(\"",
    paste(missing_packages, collapse = "\", \""),
    "\"))"
  )
}

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

# Keep text editable in PDF where possible.
pdf.options(useDingbats = FALSE)

animal_order <- c("con", "lps3h", "lps6h", "lps12h", "lps24h", "lps48h")

time_labels <- c(
  con = "0 h",
  lps3h = "3 h",
  lps6h = "6 h",
  lps12h = "12 h",
  lps24h = "24 h",
  lps48h = "48 h"
)

# Soft blue-pink palette without pure white.
# Low values = soft blue; high values = muted rose.
heatmap_colors <- c(
  "#8FB6D8",
  "#B7D1E6",
  "#D8E8F2",
  "#F3E3EC",
  "#FBE3EA",
  "#E8B6C8",
  "#D58FAE"
)

line_color <- "#D58FAE"
point_color <- "#8FB6D8"
grid_color <- "#E6E6E6"
text_color <- "#333333"

clean_metabolite_name <- function(x) {
  x <- as.character(x)
  x <- ifelse(grepl("_", x), sub("^.*?_", "", x), x)
  x <- sub("-1$", "", x)
  x
}

raw_df <- readxl::read_excel(input_file, sheet = 1)

metabolite_cols_raw <- setdiff(colnames(raw_df), c("Sample Name", "Sample Type"))
metabolite_cols <- clean_metabolite_name(metabolite_cols_raw)

colnames(raw_df)[match(metabolite_cols_raw, colnames(raw_df))] <- metabolite_cols

raw_df <- raw_df %>%
  mutate(`Sample Name` = trimws(as.character(`Sample Name`)))

raw_df[metabolite_cols] <- lapply(
  raw_df[metabolite_cols],
  function(x) as.numeric(as.character(x))
)

animal_marker <- which(raw_df$`Sample Name` == "动物")

if (length(animal_marker) != 1) {
  stop("Cannot find exactly one row named '动物'. Please check the input file.")
}

animal_df <- raw_df[(animal_marker + 1):nrow(raw_df), ] %>%
  filter(`Sample Name` %in% animal_order) %>%
  mutate(
    sample_id = factor(`Sample Name`, levels = animal_order),
    time = factor(time_labels[`Sample Name`], levels = unname(time_labels[animal_order])),
    Total_AA = rowSums(across(all_of(metabolite_cols)), na.rm = TRUE)
  ) %>%
  arrange(sample_id)

missing_samples <- setdiff(animal_order, animal_df$`Sample Name`)

if (length(missing_samples) > 0) {
  stop("Missing animal samples: ", paste(missing_samples, collapse = ", "))
}

# Heatmap uses raw abundance directly.
# Therefore 0 h is not forced to 0.
heatmap_df <- animal_df %>%
  select(`Sample Name`, all_of(metabolite_cols)) %>%
  pivot_longer(
    cols = all_of(metabolite_cols),
    names_to = "metabolite",
    values_to = "abundance"
  ) %>%
  mutate(
    sample_id = factor(`Sample Name`, levels = animal_order),
    time = factor(time_labels[`Sample Name`], levels = unname(time_labels[animal_order])),
    metabolite = factor(metabolite, levels = metabolite_cols)
  )

serine_df <- animal_df %>%
  transmute(
    sample_id = factor(`Sample Name`, levels = animal_order),
    time = factor(time_labels[`Sample Name`], levels = unname(time_labels[animal_order])),
    Ser = Ser,
    Total_AA = Total_AA,
    Ser_FC = Ser / Ser[`Sample Name` == "con"],
    Ser_percent = Ser / Total_AA * 100
  )

write.csv(
  heatmap_df,
  file.path(output_dir, "tables", "animal_0_48h_raw_abundance_heatmap_long.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  serine_df,
  file.path(output_dir, "tables", "animal_0_48h_serine_summary.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

p_heatmap <- ggplot(heatmap_df, aes(x = metabolite, y = time, fill = abundance)) +
  geom_tile(color = "#F3F3F3", linewidth = 0.35) +
  scale_fill_gradientn(
    colors = heatmap_colors,
    name = "Abundance"
  ) +
  labs(
    title = "Animal Kidney Amino-Acid Heatmap",
    subtitle = "Raw amino-acid abundance",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    text = element_text(color = text_color),
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 10),
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1, size = 8),
    axis.text.y = element_text(size = 10),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    panel.border = element_rect(color = "#666666", fill = NA, linewidth = 0.4)
  )

ggsave(
  filename = file.path(output_dir, "animal_0_48h_amino_acid_heatmap_raw_abundance_vector.pdf"),
  plot = p_heatmap,
  width = 11.5,
  height = 4.2,
  device = cairo_pdf
)

p_ser_fc <- ggplot(serine_df, aes(x = time, y = Ser_FC, group = 1)) +
  geom_hline(yintercept = 1, color = "#777777", linewidth = 0.4) +
  geom_line(color = line_color, linewidth = 0.9) +
  geom_point(color = point_color, fill = point_color, size = 2.8) +
  geom_text(aes(label = sprintf("%.2g", Ser_FC)), vjust = -0.9, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(
    title = "Renal Serine Change 0-48 h",
    subtitle = "Fold change vs 0 h",
    x = NULL,
    y = "Serine fold change"
  ) +
  theme_classic(base_size = 11) +
  theme(
    text = element_text(color = text_color),
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 10),
    axis.text = element_text(size = 10),
    panel.grid.major.y = element_line(color = grid_color, linewidth = 0.3),
    panel.grid.minor = element_blank()
  )

ggsave(
  filename = file.path(output_dir, "animal_0_48h_serine_change_fc_vector.pdf"),
  plot = p_ser_fc,
  width = 6.2,
  height = 4.2,
  device = cairo_pdf
)

p_ser_percent <- ggplot(serine_df, aes(x = time, y = Ser_percent, group = 1)) +
  geom_line(color = line_color, linewidth = 0.9) +
  geom_point(color = point_color, fill = point_color, size = 2.8) +
  geom_text(aes(label = sprintf("%.2f%%", Ser_percent)), vjust = -0.9, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(
    title = "Renal Serine Fraction 0-48 h",
    subtitle = "Serine / total amino acids",
    x = NULL,
    y = "Serine fraction (%)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    text = element_text(color = text_color),
    plot.title = element_text(size = 16, face = "bold"),
    plot.subtitle = element_text(size = 10),
    axis.text = element_text(size = 10),
    panel.grid.major.y = element_line(color = grid_color, linewidth = 0.3),
    panel.grid.minor = element_blank()
  )

ggsave(
  filename = file.path(output_dir, "animal_0_48h_serine_fraction_vector.pdf"),
  plot = p_ser_percent,
  width = 6.2,
  height = 4.2,
  device = cairo_pdf
)

message("Done. Editable vector PDFs saved to: ", normalizePath(output_dir))
