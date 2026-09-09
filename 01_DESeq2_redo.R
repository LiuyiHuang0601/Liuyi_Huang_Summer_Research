rm(list = ls())

library(ggplot2)
library(dplyr)
library(readr)

# Load DESeq2 result table
res_deseq <- read_csv(
  "Desktop/学习/科研/26summer 科研项目/asthma vs control/deseq2/DESeq2_results.csv"
)

dim(res_deseq)
colnames(res_deseq)
head(res_deseq)

# Extract gene symbol from gene_id
res_deseq <- res_deseq %>%
  mutate(
    gene_symbol = sub("^.*-", "", gene_id)
  )

head(res_deseq[, c("gene_id", "gene_symbol", "log2FoldChange", "padj")])

res_deseq <- res_deseq %>%
  mutate(
    Gene_Category = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange >= 1 ~ "Upregulated",
      !is.na(padj) & padj < 0.05 & log2FoldChange <= -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

table(res_deseq$Gene_Category)




# Get significant DEGs
sig_deseq <- res_deseq %>%
  filter(Gene_Category != "Not Significant") %>%
  arrange(padj)

# Check number of significant DEGs
nrow(sig_deseq)

# Top 15 DEGs ranked by adjusted P value
top15_deseq <- sig_deseq %>%
  slice_head(n = 15) %>%
  dplyr::select(
    gene_symbol,
    baseMean,
    log2FoldChange,
    lfcSE,
    stat,
    pvalue,
    padj,
    Gene_Category
  )

top15_deseq

library(ggrepel)

# Select genes to label
label_deseq <- sig_deseq %>%
  arrange(padj) %>%
  slice_head(n = 10)

label_deseq %>%
  dplyr::select(
    gene_symbol,
    log2FoldChange,
    padj,
    Gene_Category
  )

# Avoid Inf values for plotting
res_deseq <- res_deseq %>%
  mutate(
    plot_padj = pmax(padj, .Machine$double.xmin)
  )

# Fix legend order
res_deseq$Gene_Category <- factor(
  res_deseq$Gene_Category,
  levels = c(
    "Downregulated",
    "Not Significant",
    "Upregulated"
  )
)

# Volcano plot with gene labels
volcano_deseq_labeled <- ggplot(
  res_deseq,
  aes(
    x = log2FoldChange,
    y = -log10(plot_padj),
    color = Gene_Category
  )
) +
  geom_point(
    size = 0.8,
    alpha = 0.7,
    na.rm = TRUE
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  geom_text_repel(
    data = label_deseq,
    aes(
      x = log2FoldChange,
      y = -log10(padj),
      label = gene_symbol
    ),
    size = 3.5,
    max.overlaps = Inf,
    box.padding = 0.4,
    point.padding = 0.3,
    show.legend = FALSE
  ) +
  scale_color_manual(
    values = c(
      "Downregulated" = "red",
      "Not Significant" = "forestgreen",
      "Upregulated" = "royalblue"
    )
  ) +
  labs(
    title = "DESeq2: Asthma vs Control",
    x = "log2 Fold Change",
    y = "-log10 adjusted P value",
    color = "Gene Category"
  ) +
  theme_classic(base_size = 14)

volcano_deseq_labeled


# Select top 7 DEGs ranked by adjusted P value for labeling
label_deseq <- sig_deseq %>%
  slice_head(n = 7)

label_deseq %>%
  dplyr::select(gene_symbol, log2FoldChange, padj)

geom_text_repel(
  data = label_deseq,
  aes(label = gene_symbol),
  size = 3.5,
  max.overlaps = Inf,
  box.padding = 0.5,
  point.padding = 0.3,
  show.legend = FALSE
)

# Create Top 15 DEGs table for presentation
top15_deseq_ppt <- top15_deseq %>%
  dplyr::select(
    gene_symbol,
    log2FoldChange,
    lfcSE,
    stat,
    pvalue,
    padj
  ) %>%
  mutate(
    log2FoldChange = round(log2FoldChange, 2),
    lfcSE = round(lfcSE, 3),
    stat = round(stat, 2),
    pvalue = format(pvalue, scientific = TRUE, digits = 2),
    padj = format(padj, scientific = TRUE, digits = 2)
  )

top15_deseq_ppt


# Export Top 15 DEGs table

# CSV
write.csv(
  top15_deseq_ppt,
  "DESeq2_Top15_DEGs.csv",
  row.names = FALSE
)

# Excel
library(writexl)

write_xlsx(
  top15_deseq_ppt,
  "DESeq2_Top15_DEGs.xlsx"
)

getwd()

# CSV 保存到桌面
write.csv(
  top15_deseq_ppt,
  "~/Desktop/DESeq2_Top15_DEGs.csv",
  row.names = FALSE
)

# Excel 保存到桌面
write_xlsx(
  top15_deseq_ppt,
  "~/Desktop/DESeq2_Top15_DEGs.xlsx"
)