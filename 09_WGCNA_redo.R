# ============================================================
# 09_WGCNA_redo.R
# WGCNA redo - asthma project
# ============================================================

rm(list = ls())

library(readxl)
library(WGCNA)
library(dplyr)

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------
# 1. Load normalized expression data
# ------------------------------------------------------------

expr_data <- read_excel(
  "Desktop/学习/科研/26summer 科研项目/GSE240567_标准化矩阵_桌面版.xlsx"
)

# Check original dimensions
dim(expr_data)
head(expr_data[, 1:5])

# ------------------------------------------------------------
# 2. Prepare expression matrix
# ------------------------------------------------------------

# Save gene IDs/names first
gene_names <- expr_data[[1]]

# Expression values only
expr_matrix <- expr_data[, -1]

# Convert to numeric matrix
expr_matrix <- as.matrix(expr_matrix)
mode(expr_matrix) <- "numeric"

# Assign gene names
rownames(expr_matrix) <- gene_names

# WGCNA requires:
# rows = samples
# columns = genes
datExpr <- t(expr_matrix)

# Check
dim(datExpr)
head(rownames(datExpr))
head(colnames(datExpr))

# ------------------------------------------------------------
# 3. Basic WGCNA quality control
# ------------------------------------------------------------

gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)

gsg$allOK

# ------------------------------------------------------------
# 4. Sample clustering to detect outliers
# ------------------------------------------------------------

sampleTree <- hclust(
  dist(datExpr),
  method = "average"
)

plot(
  sampleTree,
  main = "Sample clustering to detect outliers",
  sub = "",
  xlab = "",
  cex.lab = 1.5,
  cex.axis = 1.5,
  cex.main = 2
)

# Replot sample dendrogram without sample labels
plot(
  sampleTree,
  labels = FALSE,
  hang = 0.03,
  main = "Sample clustering to detect outliers",
  sub = "",
  xlab = "",
  ylab = "Height",
  cex.main = 1.5
)

abline(h = 200, col = "red", lty = 2)

# Check cluster sizes at cut height = 200
sampleClusters <- cutreeStatic(
  sampleTree,
  cutHeight = 200,
  minSize = 10
)

table(sampleClusters)

# Look at samples in each cluster
cluster_info <- data.frame(
  Sample = rownames(datExpr),
  Cluster = sampleClusters
)

table(cluster_info$Cluster)

# Show samples in cluster 0
cluster_info[cluster_info$Cluster == 0, ]

# Show first 20 samples in cluster 2
head(cluster_info[cluster_info$Cluster == 2, ], 20)

# ------------------------------------------------------------
# Load phenotype metadata
# ------------------------------------------------------------

meta <- read.csv(
  file.choose(),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Check metadata column names
colnames(meta)

ls()

# Load metadata
meta <- read.csv(
  file.choose(),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

dim(meta)
colnames(meta)

# Check first columns and sample IDs in metadata
colnames(meta)[1:15]

head(meta[, 1:5], 10)

head(rownames(meta), 10)

# Check exact names and values of the first 3 columns
colnames(meta)[1:3]

head(meta[[1]], 10)
head(meta[[2]], 10)
head(meta[[3]], 10)

# Check expression sample IDs vs metadata IDs
head(rownames(datExpr), 20)

head(meta$geo_accession, 20)

# Check how many expression samples match metadata
sum(rownames(datExpr) %in% meta$geo_accession)

dim(datExpr)

head(rownames(datExpr), 20)

head(meta$geo_accession, 20)

sum(rownames(datExpr) %in% meta$geo_accession)

dim(datExpr)

# Extract numeric sample ID from metadata title
meta$sample_num <- sub(" .*", "", meta$title)

# Convert to same format as datExpr row names
meta$expr_id <- paste0("X", meta$sample_num)

# Check
head(meta[, c("title", "sample_num", "expr_id")], 10)

# How many WGCNA samples can be found in metadata?
sum(rownames(datExpr) %in% meta$expr_id)

# Are ALL 536 WGCNA samples matched?
all(rownames(datExpr) %in% meta$expr_id)


# Match metadata to WGCNA sample order
meta_match <- meta[
  match(rownames(datExpr), meta$expr_id),
]

# Double-check order
all(meta_match$expr_id == rownames(datExpr))

# Add sample clustering group
meta_match$Cluster <- sampleClusters

# Check cluster vs site
table(meta_match$Cluster, meta_match$`site:ch1`)

# Check cluster vs asthma status
table(meta_match$Cluster, meta_match$`active asthma:ch1`)

# Check cluster vs sex
table(meta_match$Cluster, meta_match$`Sex:ch1`)

# ------------------------------------------------------------
# 6. Choose soft-thresholding power
# ------------------------------------------------------------

powers <- c(1:10, seq(12, 20, by = 2))

sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  verbose = 5,
  networkType = "unsigned"
)

plot(
  sft$fitIndices[, 1],
  -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
  xlab = "Soft Threshold (power)",
  ylab = "Scale Free Topology Model Fit, signed R^2",
  type = "n",
  main = "Scale independence"
)

text(
  sft$fitIndices[, 1],
  -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
  labels = powers,
  col = "red"
)

abline(h = 0.80, col = "red", lty = 2)


# Check soft-threshold results
sft$fitIndices[, c("Power", "SFT.R.sq", "mean.k.")]


# ------------------------------------------------------------
# 7. Construct WGCNA network and detect modules
# ------------------------------------------------------------

softPower <- 4

net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "unsigned",
  minModuleSize = 30,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  verbose = 3
)

# Create expression sample ID from metadata title
meta$sample_num <- sub(" .*", "", meta$title)
meta$expr_id <- paste0("X", meta$sample_num)

# Match metadata to WGCNA sample order
meta_match <- meta[
  match(rownames(datExpr), meta$expr_id),
]

# Double-check matching
sum(rownames(datExpr) %in% meta$expr_id)
all(meta_match$expr_id == rownames(datExpr))

softPower <- 4

net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "unsigned",
  minModuleSize = 30,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  verbose = 3
)

# Check detected modules
table(net$colors)

# Convert numeric labels to module colors
moduleColors <- labels2colors(net$colors)

table(moduleColors)

# Check how many blocks were used
length(net$dendrograms)

# Check number of genes in each block
table(net$blocks)

# ------------------------------------------------------------
# 8. Plot gene dendrograms and module colors for all blocks
# ------------------------------------------------------------

for (block in 1:length(net$dendrograms)) {
  
  plotDendroAndColors(
    net$dendrograms[[block]],
    moduleColors[net$blockGenes[[block]]],
    "Module colors",
    dendroLabels = FALSE,
    hang = 0.03,
    addGuide = TRUE,
    guideHang = 0.05,
    main = paste("Gene dendrogram and module colors - Block", block)
  )
  
}

# ------------------------------------------------------------
# 9. Prepare Asthma trait and module eigengenes
# ------------------------------------------------------------

# Check asthma labels first
table(meta_match$`active asthma:ch1`)

# Convert asthma status to numeric:
# Active Asthma = 1, Control = 0
asthmaTrait <- ifelse(
  meta_match$`active asthma:ch1` == "Active Asthma",
  1,
  0
)

# Check coding
table(meta_match$`active asthma:ch1`, asthmaTrait)

# Calculate module eigengenes using color module names
MEs <- moduleEigengenes(
  datExpr,
  colors = moduleColors
)$eigengenes

MEs <- orderMEs(MEs)

# Check module eigengenes
dim(MEs)
colnames(MEs)

# ------------------------------------------------------------
# 10. Module-trait relationship: all modules vs Asthma
# ------------------------------------------------------------

# Remove grey module (unassigned genes)
MEs_trait <- MEs[, colnames(MEs) != "MEgrey"]

# Calculate correlations between ALL modules and Asthma
moduleTraitCor <- cor(
  MEs_trait,
  asthmaTrait,
  use = "p"
)

# Calculate P values
moduleTraitPvalue <- corPvalueStudent(
  moduleTraitCor,
  nSamples = nrow(datExpr)
)

# Text displayed in each cell:
# correlation
# (P value)
textMatrix <- paste0(
  signif(moduleTraitCor, 2),
  "\n(",
  signif(moduleTraitPvalue, 2),
  ")"
)

dim(textMatrix) <- dim(moduleTraitCor)

# Plot heatmap
labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = "Asthma",
  yLabels = names(MEs_trait),
  ySymbols = names(MEs_trait),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.7,
  zlim = c(-1, 1),
  main = "Module-trait relationships"
)

# Make module-trait results table
moduleTraitResults <- data.frame(
  Module = gsub("^ME", "", rownames(moduleTraitCor)),
  Correlation = as.numeric(moduleTraitCor[, 1]),
  P_value = as.numeric(moduleTraitPvalue[, 1])
)

# Sort by absolute correlation with Asthma
moduleTraitResults <- moduleTraitResults[
  order(abs(moduleTraitResults$Correlation), decreasing = TRUE),
]

moduleTraitResults

head(moduleTraitResults, 10)

# Genes in the most asthma-associated module
targetModule <- "darkred"

moduleGenes <- moduleColors == targetModule

sum(moduleGenes)

# ------------------------------------------------------------
# 11. MM vs GS for the darkred module
# ------------------------------------------------------------

# Module eigengene for darkred
ME_darkred <- MEs$MEdarkred

# Module Membership:
# correlation between each gene and the darkred module eigengene
MM_darkred <- cor(
  datExpr[, moduleGenes],
  ME_darkred,
  use = "p"
)

# Gene Significance:
# correlation between each gene and Asthma
GS_asthma <- cor(
  datExpr[, moduleGenes],
  asthmaTrait,
  use = "p"
)

# Make a results table
MM_GS_darkred <- data.frame(
  Gene = colnames(datExpr)[moduleGenes],
  MM = as.numeric(MM_darkred),
  GS = as.numeric(GS_asthma)
)

# Check results
head(MM_GS_darkred)

# Correlation between MM and GS
cor(MM_GS_darkred$MM, MM_GS_darkred$GS)


# ------------------------------------------------------------
# 12. Plot MM vs GS for darkred module
# ------------------------------------------------------------

plot(
  MM_GS_darkred$MM,
  MM_GS_darkred$GS,
  xlab = "Module Membership in darkred module",
  ylab = "Gene Significance for Asthma",
  main = "Module Membership vs. Gene Significance",
  pch = 19,
  cex = 0.8
)

abline(
  lm(GS ~ MM, data = MM_GS_darkred),
  lty = 2
)

plot(
  MM_GS_darkred$MM,
  MM_GS_darkred$GS,
  xlab = "Module Membership in darkred module",
  ylab = "Gene Significance for Asthma",
  main = "Module Membership vs. Gene Significance",
  pch = 19,
  cex = 0.8
)

abline(
  lm(GS ~ MM, data = MM_GS_darkred),
  lty = 2
)

# ------------------------------------------------------------
# 13. Identify candidate hub genes in darkred module
# ------------------------------------------------------------

hubCandidates <- MM_GS_darkred[
  order(
    abs(MM_GS_darkred$MM) * abs(MM_GS_darkred$GS),
    decreasing = TRUE
  ),
]

head(hubCandidates, 15)

# ------------------------------------------------------------
# 14. Label Top 15 candidate hub genes
# ------------------------------------------------------------

library(ggplot2)

# Add clean gene symbols
MM_GS_darkred$Symbol <- sub(".*-", "", MM_GS_darkred$Gene)

# Calculate hub score
MM_GS_darkred$HubScore <-
  abs(MM_GS_darkred$MM) * abs(MM_GS_darkred$GS)

# Rank all 143 genes
MM_GS_darkred <- MM_GS_darkred[
  order(MM_GS_darkred$HubScore, decreasing = TRUE),
]

# Select Top 15 candidate hub genes
top15_hubs <- head(MM_GS_darkred, 15)

# Arrange labels according to their actual GS positions
top15_hubs <- top15_hubs[
  order(top15_hubs$GS, decreasing = TRUE),
]

# Keep labels in the same vertical order as the original points
top15_hubs$label_y <- top15_hubs$GS

# Add small spacing so labels do not overlap
min_gap <- 0.022

for (i in 2:nrow(top15_hubs)) {
  if (top15_hubs$label_y[i - 1] - top15_hubs$label_y[i] < min_gap) {
    top15_hubs$label_y[i] <-
      top15_hubs$label_y[i - 1] - min_gap
  }
}

# Plot
p_hub <- ggplot(
  MM_GS_darkred,
  aes(x = MM, y = GS)
) +
  
  # All 143 darkred genes
  geom_point(
    size = 2,
    alpha = 0.6
  ) +
  
  # Regression line
  geom_smooth(
    method = "lm",
    se = FALSE,
    linetype = "dashed"
  ) +
  
  # Highlight Top 15 hub candidates
  geom_point(
    data = top15_hubs,
    size = 2.8
  ) +
  
  # Connect each point to its gene label
  geom_segment(
    data = top15_hubs,
    aes(
      x = MM,
      y = GS,
      xend = 1.08,
      yend = label_y
    ),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  
  # Put gene names neatly on the right
  geom_text(
    data = top15_hubs,
    aes(
      x = 1.10,
      y = label_y,
      label = Symbol
    ),
    inherit.aes = FALSE,
    hjust = 0,
    size = 3.4
  ) +
  
  labs(
    title = "Module Membership vs. Gene Significance",
    subtitle = "darkred module",
    x = "Module Membership (MM)",
    y = "Gene Significance for Asthma (GS)"
  ) +
  
  coord_cartesian(
    xlim = c(-0.8, 1.45),
    ylim = c(-0.35, 0.42),
    clip = "off"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    plot.margin = margin(10, 90, 10, 10)
  )

p_hub

# ------------------------------------------------------------
# 10B. Export a clear all-module vs Asthma heatmap
# ------------------------------------------------------------

# Order modules by absolute correlation with Asthma
# Order modules from positive to negative correlation:
# red -> white -> blue
module_order <- order(
  moduleTraitCor[, 1],
  decreasing = TRUE
)

moduleTraitCor_sorted <- moduleTraitCor[module_order, , drop = FALSE]
moduleTraitPvalue_sorted <- moduleTraitPvalue[module_order, , drop = FALSE]

# Create text matrix:
# correlation
# (P value)
textMatrix_sorted <- paste0(
  signif(moduleTraitCor_sorted, 2),
  "\n(",
  signif(moduleTraitPvalue_sorted, 2),
  ")"
)

dim(textMatrix_sorted) <- dim(moduleTraitCor_sorted)

# Export as PDF
pdf(
  "~/Desktop/WGCNA_Module_Trait_Heatmap.pdf",
  width = 7,
  height = 11
)

labeledHeatmap(
  Matrix = moduleTraitCor_sorted,
  xLabels = "Asthma",
  yLabels = rownames(moduleTraitCor_sorted),
  ySymbols = rownames(moduleTraitCor_sorted),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix_sorted,
  setStdMargins = FALSE,
  cex.text = 0.75,
  zlim = c(-0.4, 0.4),
  main = "Module-trait relationships"
)

dev.off()
pdf(
  "~/Desktop/WGCNA_Module_Trait_Heatmap.pdf",
  width = 8,
  height = 11
)

par(mar = c(5, 10, 4, 2))

# Close ALL open graphics devices
graphics.off()

# Remove the old PDF first
old_file <- path.expand("~/Desktop/WGCNA_Module_Trait_Heatmap.pdf")

if (file.exists(old_file)) {
  file.remove(old_file)
}

# ------------------------------------------------------------
# Re-order modules:
# positive -> near zero -> negative
# red -> white -> blue
# ------------------------------------------------------------

module_order <- order(
  moduleTraitCor[, 1],
  decreasing = TRUE
)

moduleTraitCor_sorted <-
  moduleTraitCor[module_order, , drop = FALSE]

moduleTraitPvalue_sorted <-
  moduleTraitPvalue[module_order, , drop = FALSE]

# Text in each cell
textMatrix_sorted <- paste0(
  signif(moduleTraitCor_sorted, 2),
  "\n(",
  signif(moduleTraitPvalue_sorted, 2),
  ")"
)

dim(textMatrix_sorted) <- dim(moduleTraitCor_sorted)

# ------------------------------------------------------------
# Export FINAL heatmap
# ------------------------------------------------------------

pdf(
  old_file,
  width = 8,
  height = 11
)

par(mar = c(5, 10, 4, 2))

labeledHeatmap(
  Matrix = moduleTraitCor_sorted,
  xLabels = "Asthma",
  yLabels = rownames(moduleTraitCor_sorted),
  ySymbols = rownames(moduleTraitCor_sorted),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix_sorted,
  setStdMargins = FALSE,
  cex.text = 0.75,
  zlim = c(-0.4, 0.4),
  main = "Module-trait relationships"
)

dev.off()

# Check
file.exists(old_file)

# Open the new PDF
system(paste("open", shQuote(old_file)))

# ------------------------------------------------------------
# 10C. Publication-style module-trait heatmap
# ------------------------------------------------------------

library(ggplot2)

# Create plotting data
heatmap_df <- data.frame(
  Module = gsub("^ME", "", rownames(moduleTraitCor_sorted)),
  Correlation = as.numeric(moduleTraitCor_sorted[, 1]),
  P_value = as.numeric(moduleTraitPvalue_sorted[, 1])
)

# Keep current order:
# positive -> near zero -> negative
heatmap_df$Module <- factor(
  heatmap_df$Module,
  levels = heatmap_df$Module
)

# Text shown inside each cell
heatmap_df$Label <- paste0(
  sprintf("%.2f", heatmap_df$Correlation),
  "\n(",
  format(heatmap_df$P_value, digits = 2, scientific = TRUE),
  ")"
)

# Main heatmap
p_trait <- ggplot(
  heatmap_df,
  aes(
    x = "Asthma",
    y = Module,
    fill = Correlation
  )
) +
  
  geom_tile(
    color = "white",
    linewidth = 0.4
  ) +
  
  geom_text(
    aes(label = Label),
    size = 3.1,
    lineheight = 0.9
  ) +
  
  scale_fill_gradient2(
    low = "#3B8EDB",
    mid = "white",
    high = "#E64B35",
    midpoint = 0,
    limits = c(-0.4, 0.4),
    name = "Correlation"
  ) +
  
  scale_y_discrete(
    limits = rev(levels(heatmap_df$Module))
  ) +
  
  labs(
    title = "Module–trait relationships",
    x = NULL,
    y = NULL
  ) +
  
  theme_classic(base_size = 12) +
  
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    legend.position = "right"
  )

p_trait

# ------------------------------------------------------------
# 10D. Add module color annotation bar
# ------------------------------------------------------------

library(patchwork)

# Make annotation data
annotation_df <- heatmap_df

annotation_df$ModuleColor <- as.character(annotation_df$Module)

# Build a named color vector using the WGCNA module names themselves
module_color_map <- setNames(
  annotation_df$ModuleColor,
  annotation_df$ModuleColor
)

# Left-side annotation bar
p_module_bar <- ggplot(
  annotation_df,
  aes(
    x = "Module",
    y = Module,
    fill = ModuleColor
  )
) +
  geom_tile() +
  scale_fill_manual(
    values = module_color_map,
    guide = "none"
  ) +
  scale_y_discrete(
    limits = rev(levels(heatmap_df$Module))
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_void() +
  theme(
    plot.margin = margin(5, 0, 5, 5)
  )

# Remove y-axis labels from the main heatmap
p_trait_clean <- p_trait +
  theme(
    axis.text.y = element_blank()
  )

# Add module names as a separate text column
p_module_names <- ggplot(
  heatmap_df,
  aes(
    x = 1,
    y = Module,
    label = Module
  )
) +
  geom_text(
    hjust = 1,
    size = 3.5
  ) +
  scale_y_discrete(
    limits = rev(levels(heatmap_df$Module))
  ) +
  xlim(0, 1.05) +
  theme_void()

# Combine:
# module names | module color bar | heatmap
p_final_heatmap <-
  p_module_names +
  p_module_bar +
  p_trait_clean +
  plot_layout(
    widths = c(1.8, 0.25, 3.5)
  )

p_final_heatmap

# ------------------------------------------------------------
# Export final publication-style module-trait heatmap
# ------------------------------------------------------------

ggsave(
  filename = "~/Desktop/WGCNA_Module_Trait_Heatmap_Final.pdf",
  plot = p_trait,
  width = 6,
  height = 10,
  units = "in"
)

ggsave(
  filename = "~/Desktop/WGCNA_darkred_MM_GS_Top15.pdf",
  plot = p_hub,
  width = 7,
  height = 7,
  units = "in"
)

top15_hubs_table <- head(hubCandidates, 15)

write.csv(
  top15_hubs_table,
  "~/Desktop/WGCNA_darkred_Top15_Hub_Genes.csv",
  row.names = FALSE
)

write.csv(
  MM_GS_darkred,
  "~/Desktop/WGCNA_darkred_All_Genes_MM_GS.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 15. Save WGCNA summary tables
# ------------------------------------------------------------

# 1) Add BH-adjusted P values to module-trait results
moduleTraitResults$FDR <- p.adjust(
  moduleTraitResults$P_value,
  method = "BH"
)

# Sort by absolute correlation with Asthma
moduleTraitResults <- moduleTraitResults[
  order(abs(moduleTraitResults$Correlation), decreasing = TRUE),
]

# Save module-trait table
write.csv(
  moduleTraitResults,
  "~/Desktop/WGCNA_Module_Trait_Results.csv",
  row.names = FALSE
)


# 2) Save module sizes
moduleSizeTable <- as.data.frame(
  table(moduleColors)
)

colnames(moduleSizeTable) <- c(
  "Module",
  "Gene_Count"
)

# Remove grey because grey = unassigned genes
moduleSizeTable_noGrey <- moduleSizeTable[
  moduleSizeTable$Module != "grey",
]

# Sort by module size
moduleSizeTable_noGrey <- moduleSizeTable_noGrey[
  order(moduleSizeTable_noGrey$Gene_Count, decreasing = TRUE),
]

write.csv(
  moduleSizeTable_noGrey,
  "~/Desktop/WGCNA_Module_Sizes.csv",
  row.names = FALSE
)


# Check
head(moduleTraitResults, 10)
head(moduleSizeTable_noGrey, 10)

file.exists(
  path.expand("~/Desktop/WGCNA_Module_Trait_Results.csv")
)

file.exists(
  path.expand("~/Desktop/WGCNA_Module_Sizes.csv")
)

# ------------------------------------------------------------
# 18. GO enrichment for darkred module
# ------------------------------------------------------------

library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(enrichplot)
library(ggplot2)

# ------------------------------------------------------------
# 18A. Prepare darkred module genes
# ------------------------------------------------------------

# All genes in darkred module
darkred_genes <- colnames(datExpr)[moduleColors == "darkred"]

length(darkred_genes)

# Remove Ensembl version / keep Ensembl ID only
# Gene format is like ENSG00000006606-CCL26
darkred_ensembl <- sub("-.*$", "", darkred_genes)

head(darkred_ensembl)


# ------------------------------------------------------------
# 18B. Prepare WGCNA background universe
# ------------------------------------------------------------

all_wgcna_genes <- colnames(datExpr)

all_wgcna_ensembl <- sub("-.*$", "", all_wgcna_genes)

length(all_wgcna_ensembl)


# ------------------------------------------------------------
# 18C. Convert Ensembl IDs to Entrez IDs
# ------------------------------------------------------------

darkred_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(darkred_ensembl),
  keytype = "ENSEMBL",
  columns = c("ENSEMBL", "ENTREZID", "SYMBOL")
)

background_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(all_wgcna_ensembl),
  keytype = "ENSEMBL",
  columns = c("ENSEMBL", "ENTREZID")
)

# Remove unmapped genes
darkred_entrez <- unique(
  na.omit(darkred_map$ENTREZID)
)

background_entrez <- unique(
  na.omit(background_map$ENTREZID)
)

# Check mapping
length(darkred_genes)
length(darkred_entrez)

length(all_wgcna_genes)
length(background_entrez)

# ------------------------------------------------------------
# 18D. GO enrichment: BP / CC / MF
# ------------------------------------------------------------

ego_BP_darkred <- enrichGO(
  gene          = darkred_entrez,
  universe      = background_entrez,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

ego_CC_darkred <- enrichGO(
  gene          = darkred_entrez,
  universe      = background_entrez,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

ego_MF_darkred <- enrichGO(
  gene          = darkred_entrez,
  universe      = background_entrez,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

# Convert to data frames
BP_darkred <- as.data.frame(ego_BP_darkred)
CC_darkred <- as.data.frame(ego_CC_darkred)
MF_darkred <- as.data.frame(ego_MF_darkred)

# How many significant GO terms?
nrow(BP_darkred)
nrow(CC_darkred)
nrow(MF_darkred)

# Look at the top terms
head(
  BP_darkred[, c(
    "Description",
    "GeneRatio",
    "Count",
    "p.adjust"
  )],
  15
)

head(
  CC_darkred[, c(
    "Description",
    "GeneRatio",
    "Count",
    "p.adjust"
  )],
  15
)

head(
  MF_darkred[, c(
    "Description",
    "GeneRatio",
    "Count",
    "p.adjust"
  )],
  15
)

nrow(BP_darkred)
nrow(CC_darkred)
nrow(MF_darkred)

View(
  BP_darkred[, c(
    "Description",
    "GeneRatio",
    "Count",
    "p.adjust"
  )]
)

# ------------------------------------------------------------
# 18E. Plot GO BP enrichment for darkred module
# ------------------------------------------------------------

p_BP_darkred <- dotplot(
  ego_BP_darkred,
  showCategory = 15,
  orderBy = "p.adjust"
) +
  ggtitle("darkred module - GO Biological Process") +
  theme(
    axis.text.y = element_text(size = 10),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

p_BP_darkred

p_BP_darkred <- dotplot(
  ego_BP_darkred,
  showCategory = 15,
  orderBy = "p.adjust"
) +
  ggtitle("Darkred module: GO Biological Process") +
  theme(
    axis.text.y = element_text(size = 9),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

p_BP_darkred

ggsave(
  "~/Desktop/WGCNA_darkred_GO_BP.pdf",
  plot = p_BP_darkred,
  width = 9,
  height = 7,
  units = "in"
)

# CC
p_CC_darkred <- dotplot(
  ego_CC_darkred,
  showCategory = 7,
  orderBy = "p.adjust"
) +
  ggtitle("Darkred module: GO Cellular Component") +
  theme(
    axis.text.y = element_text(size = 9),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

p_CC_darkred

ggsave(
  "~/Desktop/WGCNA_darkred_GO_CC.pdf",
  plot = p_CC_darkred,
  width = 9,
  height = 6,
  units = "in"
)


# MF
p_MF_darkred <- dotplot(
  ego_MF_darkred,
  showCategory = 15,
  orderBy = "p.adjust"
) +
  ggtitle("Darkred module: GO Molecular Function") +
  theme(
    axis.text.y = element_text(size = 9),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

p_MF_darkred

ggsave(
  "~/Desktop/WGCNA_darkred_GO_MF.pdf",
  plot = p_MF_darkred,
  width = 9,
  height = 7,
  units = "in"
)


# ------------------------------------------------------------
# 18F. Save GO enrichment tables
# ------------------------------------------------------------

write.csv(
  BP_darkred,
  "~/Desktop/WGCNA_darkred_GO_BP_All.csv",
  row.names = FALSE
)

write.csv(
  CC_darkred,
  "~/Desktop/WGCNA_darkred_GO_CC_All.csv",
  row.names = FALSE
)

write.csv(
  MF_darkred,
  "~/Desktop/WGCNA_darkred_GO_MF_All.csv",
  row.names = FALSE
)

# Also save the terms displayed in the figures
write.csv(
  head(BP_darkred, 15),
  "~/Desktop/WGCNA_darkred_GO_BP_Top15.csv",
  row.names = FALSE
)

write.csv(
  CC_darkred,
  "~/Desktop/WGCNA_darkred_GO_CC_All7.csv",
  row.names = FALSE
)

write.csv(
  head(MF_darkred, 15),
  "~/Desktop/WGCNA_darkred_GO_MF_Top15.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 19. KEGG enrichment for darkred module
# ------------------------------------------------------------

ekegg_darkred <- enrichKEGG(
  gene          = darkred_entrez,
  universe      = background_entrez,
  organism      = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05
)

KEGG_darkred <- as.data.frame(ekegg_darkred)

# How many significant pathways?
nrow(KEGG_darkred)

# View results
View(
  KEGG_darkred[, c(
    "Description",
    "GeneRatio",
    "Count",
    "p.adjust"
  )]
)

write.csv(
  KEGG_darkred,
  "~/Desktop/WGCNA_darkred_KEGG_All.csv",
  row.names = FALSE
)

# Show the full KEGG result
KEGG_darkred[, c(
  "Description",
  "GeneRatio",
  "Count",
  "p.adjust",
  "geneID"
)]

# Extract the 10 Entrez IDs
kegg_gene_entrez <- unlist(
  strsplit(KEGG_darkred$geneID[1], "/")
)

# Convert to gene symbols
kegg_gene_symbols <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = kegg_gene_entrez,
  keytype = "ENTREZID",
  columns = c("ENTREZID", "SYMBOL")
)

kegg_gene_symbols

write.csv(
  kegg_gene_symbols,
  "~/Desktop/WGCNA_darkred_KEGG_Cytokine_Genes.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 20. Plot KEGG enrichment for darkred module
# ------------------------------------------------------------

library(enrichplot)
library(ggplot2)

p_KEGG_darkred <- dotplot(
  ekegg_darkred,
  showCategory = 5,
  orderBy = "p.adjust"
) +
  ggtitle("Darkred module: KEGG Pathway Enrichment") +
  theme(
    axis.text.y = element_text(size = 10),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )

p_KEGG_darkred

ggsave(
  "~/Desktop/WGCNA_darkred_KEGG.pdf",
  plot = p_KEGG_darkred,
  width = 9,
  height = 5,
  units = "in"
)

# ------------------------------------------------------------
# Export soft-threshold selection plot
# ------------------------------------------------------------

pdf(
  "~/Desktop/WGCNA_Soft_Threshold.pdf",
  width = 8,
  height = 6
)

plot(
  sft$fitIndices[, 1],
  -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
  xlab = "Soft Threshold (power)",
  ylab = "Scale Free Topology Model Fit, signed R^2",
  type = "n",
  main = "Scale independence"
)

text(
  sft$fitIndices[, 1],
  -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
  labels = powers,
  col = "red"
)

abline(
  h = 0.80,
  col = "red",
  lty = 2
)

dev.off()

# ------------------------------------------------------------
# Export sample clustering plot
# ------------------------------------------------------------

pdf(
  "~/Desktop/WGCNA_Sample_Clustering.pdf",
  width = 12,
  height = 7
)

plot(
  sampleTree,
  labels = FALSE,
  hang = 0.03,
  main = "Sample Clustering & Quality Control",
  sub = "",
  xlab = "",
  ylab = "Height"
)

abline(
  h = 200,
  col = "red",
  lty = 2
)

dev.off()

# ------------------------------------------------------------
# Export gene dendrogram and module colors
# ------------------------------------------------------------

pdf(
  "~/Desktop/WGCNA_Module_Dendrogram.pdf",
  width = 14,
  height = 7
)

for (block in 1:length(net$dendrograms)) {
  
  plotDendroAndColors(
    net$dendrograms[[block]],
    moduleColors[net$blockGenes[[block]]],
    "Module colors",
    dendroLabels = FALSE,
    hang = 0.03,
    addGuide = TRUE,
    guideHang = 0.05,
    main = paste(
      "Gene Dendrogram and Module Colors - Block",
      block
    )
  )
}

dev.off()