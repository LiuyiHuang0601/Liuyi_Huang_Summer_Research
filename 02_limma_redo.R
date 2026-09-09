rm(list = ls())

library(ggplot2)
library(dplyr)
library(readr)

# Load final normalized limma results
res_limma <- read_csv(
  "Desktop/学习/科研/26summer 科研项目/asthma vs control/limma/limma_voom_results.csv"
)

dim(res_limma)
colnames(res_limma)
head(res_limma)

# Define DEG categories
res_limma <- res_limma %>%
  mutate(
    Gene_Category = case_when(
      !is.na(adj.P.Val) & adj.P.Val < 0.05 & logFC >= 1 ~ "Upregulated",
      !is.na(adj.P.Val) & adj.P.Val < 0.05 & logFC <= -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

# Check number of genes in each category
table(res_limma$Gene_Category)


# Keep significant DEGs and rank by adjusted P-value
sig_limma <- res_limma %>%
  filter(Gene_Category != "Not Significant") %>%
  arrange(adj.P.Val)

# Top 15 significant DEGs
top15_limma <- sig_limma %>%
  slice_head(n = 15)

top15_limma


# Extract gene symbol from gene_id
res_limma <- res_limma %>%
  mutate(
    gene_symbol = ifelse(
      grepl("-", gene_id),
      sub(".*-", "", gene_id),
      gene_id
    )
  )

# Re-create significant DEG table
sig_limma <- res_limma %>%
  filter(Gene_Category != "Not Significant") %>%
  arrange(adj.P.Val)

# Top 15
top15_limma <- sig_limma %>%
  slice_head(n = 15)

# Show selected columns
top15_limma %>%
  dplyr::select(
    gene_symbol,
    logFC,
    AveExpr,
    t,
    P.Value,
    adj.P.Val,
    B,
    Gene_Category
  )


# Create PPT-friendly Top 15 table
top15_limma_ppt <- top15_limma %>%
  dplyr::select(
    gene_symbol,
    logFC,
    t,
    P.Value,
    adj.P.Val,
    B
  ) %>%
  mutate(
    logFC = round(logFC, 2),
    t = round(t, 2),
    P.Value = format(P.Value, scientific = TRUE, digits = 3),
    adj.P.Val = format(adj.P.Val, scientific = TRUE, digits = 3),
    B = round(B, 2)
  )

top15_limma_ppt


# Export Top 15 table
write.csv(
  top15_limma_ppt,
  "~/Desktop/limma_Top15_DEGs.csv",
  row.names = FALSE
)

writexl::write_xlsx(
  top15_limma_ppt,
  "~/Desktop/limma_Top15_DEGs.xlsx"
)

library(ggrepel)

# Prevent Inf values
res_limma <- res_limma %>%
  mutate(
    plot_padj = pmax(adj.P.Val, .Machine$double.xmin)
  )

# Label top 7 significant DEGs by adjusted P-value
label_limma <- sig_limma %>%
  slice_head(n = 7)


limma_volcano <- ggplot(
  res_limma,
  aes(
    x = logFC,
    y = -log10(plot_padj),
    color = Gene_Category
  )
) +
  geom_point(
    size = 1.2,
    alpha = 0.7
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.6
  ) +
  scale_color_manual(
    values = c(
      "Downregulated" = "red",
      "Not Significant" = "forestgreen",
      "Upregulated" = "royalblue"
    )
  ) +
  ggrepel::geom_text_repel(
    data = label_limma,
    aes(
      x = logFC,
      y = -log10(adj.P.Val),
      label = gene_symbol
    ),
    inherit.aes = FALSE,
    size = 3.5,
    max.overlaps = Inf,
    box.padding = 0.4,
    point.padding = 0.3,
    segment.color = "grey50"
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "limma-voom: Asthma vs Control",
    x = "log2 Fold Change",
    y = "-log10 adjusted P value",
    color = "Gene Category"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    legend.title = element_text(
      face = "bold"
    )
  )

limma_volcano