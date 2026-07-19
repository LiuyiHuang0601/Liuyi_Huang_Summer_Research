############################################################
# DESeq2 Volcano Plot (Updated Version)
# Input: DESeq2_results.csv (generated from RAW count data)
############################################################

library(ggplot2)

############################################################
# Read DESeq2 results
############################################################

res_deseq <- read.csv(
  "DESeq2_results.csv",
  stringsAsFactors = FALSE
)

############################################################
# Define gene categories
############################################################

res_deseq$Gene_Category <- "Not Significant"

res_deseq$Gene_Category[
  res_deseq$padj < 0.05 &
    res_deseq$log2FoldChange >= 1
] <- "Upregulated"

res_deseq$Gene_Category[
  res_deseq$padj < 0.05 &
    res_deseq$log2FoldChange <= -1
] <- "Downregulated"

############################################################
# Avoid Inf
############################################################

res_deseq$plot_padj <- pmax(
  res_deseq$padj,
  .Machine$double.xmin
)

############################################################
# Plot volcano
############################################################

volcano_plot <- ggplot(
  res_deseq,
  aes(
    x = log2FoldChange,
    y = -log10(plot_padj),
    color = Gene_Category
  )
) +
  
  geom_point(
    size = 0.8,
    alpha = 0.7
  ) +
  
  geom_vline(
    xintercept = c(-1,1),
    linetype = "dashed"
  ) +
  
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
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

############################################################
# Show plot
############################################################

volcano_plot

############################################################
# Save plot
############################################################

ggsave(
  "DESeq2_volcano_plot_updated.png",
  volcano_plot,
  width = 8,
  height = 6,
  dpi = 300
)

ggsave(
  "DESeq2_volcano_plot_updated.pdf",
  volcano_plot,
  width = 8,
  height = 6
)