# ============================================================
# Volcano plot for normalized-data limma results
# ============================================================

library(ggplot2)

volcano_df <- limma_results

# Prevent Inf when adjusted P value is zero
volcano_df$plot_padj <- pmax(
  volcano_df$adj.P.Val,
  .Machine$double.xmin
)

# Define categories
volcano_df$Gene_Category <- "Not Significant"

volcano_df$Gene_Category[
  !is.na(volcano_df$adj.P.Val) &
    volcano_df$adj.P.Val < 0.05 &
    volcano_df$logFC <= -1
] <- "Downregulated"

volcano_df$Gene_Category[
  !is.na(volcano_df$adj.P.Val) &
    volcano_df$adj.P.Val < 0.05 &
    volcano_df$logFC >= 1
] <- "Upregulated"

# Fix legend order
volcano_df$Gene_Category <- factor(
  volcano_df$Gene_Category,
  levels = c(
    "Downregulated",
    "Not Significant",
    "Upregulated"
  )
)

# Check number of genes in each category
table(volcano_df$Gene_Category)

limma_volcano <- ggplot(
  volcano_df,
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
    ),
    drop = FALSE
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "limma: Asthma vs Control",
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

ggsave(
  filename = "limma_normalized_volcano_plot.png",
  plot = limma_volcano,
  width = 8,
  height = 6,
  dpi = 300
)

plotSA(
  fit2,
  main = "limma Mean-Variance Trend"
)

png(
  "limma_normalized_mean_variance_plot.png",
  width = 1800,
  height = 1500,
  res = 300
)

plotSA(
  fit2,
  main = "limma Mean-Variance Trend"
)

dev.off()