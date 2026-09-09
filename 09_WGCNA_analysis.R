# =====================================
# WGCNA analysis
# Input: normalized expression data
# Purpose: identify gene co-expression modules
# =====================================


library(readxl)
library(WGCNA)

options(stringsAsFactors = FALSE)

library(readxl)
library(WGCNA)

options(stringsAsFactors = FALSE)

list.files()

# Load normalized expression data

expr_data <- read_excel(
  "GSE240567_标准化矩阵_桌面版.xlsx"
)

# Check dimensions
dim(expr_data)

# Check first rows
head(expr_data)

# Remove gene ID column
expr_matrix <- expr_data[, -1]

# Convert to matrix
expr_matrix <- as.matrix(expr_matrix)

# Transpose for WGCNA
datExpr <- t(expr_matrix)

# Check dimensions
dim(datExpr)

# Check first rows
head(datExpr)
dim(datExpr)

# Check sample and gene quality

gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)

gsg$allOK


# Sample clustering to detect outliers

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


plot(
  sampleTree,
  main = "Sample clustering to detect outliers",
  sub = "",
  xlab = "",
  cex.lab = 1.5,
  cex.axis = 1.2,
  cex.main = 1.5,
  labels = FALSE
)


# Choose soft-thresholding power

powers <- c(1:20)

sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  verbose = 5
)


# Plot scale independence and mean connectivity

par(mfrow = c(1,2))

plot(
  sft$fitIndices[,1],
  -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
  xlab="Soft Threshold (power)",
  ylab="Scale Free Topology Model Fit",
  type="n",
  main="Scale independence"
)

text(
  sft$fitIndices[,1],
  -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
  labels=powers,
  col="red"
)


plot(
  sft$fitIndices[,1],
  sft$fitIndices[,5],
  xlab="Soft Threshold (power)",
  ylab="Mean Connectivity",
  type="n",
  main="Mean connectivity"
)

text(
  sft$fitIndices[,1],
  sft$fitIndices[,5],
  labels=powers,
  col="red"
)

softPower <- 4


# Construct network and identify modules

net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "unsigned",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  verbose = 3
)

moduleColors <- labels2colors(net$colors)

table(moduleColors)


write.csv(
  data.frame(
    Gene = colnames(datExpr),
    Module = moduleColors
  ),
  "WGCNA_gene_module_assignment.csv",
  row.names = FALSE
)

expr_data <- read_excel(
  "GSE240567_标准化矩阵_桌面版.xlsx"
)

gene_names <- expr_data$Gene


head(gene_names)


colnames(datExpr) <- gene_names

colnames(datExpr)[1:10]

write.csv(
  data.frame(
    Gene = colnames(datExpr),
    Module = moduleColors
  ),
  "WGCNA_gene_module_assignment.csv",
  row.names = FALSE
)

table(moduleColors)

plotDendroAndColors(
  net$dendrograms[[1]],
  moduleColors[net$blockGenes[[1]]],
  "Module colors",
  dendroLabels = FALSE,
  hang = 0.03
)


MEs <- moduleEigengenes(
  datExpr,
  colors = moduleColors
)$eigengenes

head(MEs)


list.files()


library(readr)

pheno <- read.csv(
  "GSE240567_phenoData.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

head(pheno)

dim(pheno)

colnames(pheno)

moduleTraitCor

table(pheno$`case_control_definition:ch1`)


names(pheno)


grep("case", names(pheno), value = TRUE)


unique(pheno$`case_control_definition:ch1`)


table(pheno$`case_control_definition:ch1`, useNA = "always")

table(pheno$`active asthma:ch1`)

table(pheno$`asthma:ch1`)


trait_astma <- ifelse(
  pheno$`asthma:ch1` == "Asthmatic",
  1,
  0
)

table(trait_astma)

MEs <- moduleEigengenes(
  datExpr,
  colors = moduleColors
)$eigengenes


head(MEs)

moduleTraitCor <- cor(
  MEs,
  trait_astma,
  use = "p"
)

moduleTraitPvalue <- corPvalueStudent(
  moduleTraitCor,
  nSamples = nrow(datExpr)
)


nrow(MEs)

length(trait_astma)

length(colnames(datExpr))

head(rownames(datExpr))

head(pheno$geo_accession)


grep("^X", names(pheno), value = TRUE)

names(pheno)


head(colnames(datExpr))

head(rownames(datExpr))

soft <- readLines("GSE240567_family.soft")

grep("X479870", soft, value = TRUE)

grep("479870", soft, value = TRUE)

grep("GSM7701820", soft, value = TRUE)

idx <- grep("479870 Case", soft)

idx

soft[(idx-10):(idx+5)]

sample_idx <- grep("^!Sample_geo_accession", soft)

length(sample_idx)

geo_id <- gsub(
  "!Sample_geo_accession = ",
  "",
  soft[sample_idx]
)

head(geo_id)


title_idx <- grep("^!Sample_title", soft)

titles <- gsub(
  "!Sample_title = ",
  "",
  soft[title_idx]
)

head(titles)


mapping <- data.frame(
  GEO = geo_id,
  title = titles
)

head(mapping)


rownames(datExpr)

sample_short <- gsub(
  "X",
  "",
  rownames(datExpr)
)

head(sample_short)

mapping$sample_id <- gsub(
  " (Case|Control)$",
  "",
  mapping$title
)


match_id <- match(
  sample_short,
  mapping$sample_id
)

sum(is.na(match_id))


pheno_wgcna <- pheno[match_id, ]


trait_asthma <- ifelse(
  pheno_wgcna$`asthma:ch1` == "Asthmatic",
  1,
  0
)


moduleTraitCor <- cor(
  MEs,
  trait_asthma,
  use="p"
)

moduleTraitPvalue <- corPvalueStudent(
  moduleTraitCor,
  nSamples = nrow(datExpr)
)

moduleTraitCor

moduleTraitPvalue


textMatrix <- paste(
  signif(moduleTraitCor, 2),
  "\n(",
  signif(moduleTraitPvalue, 2),
  ")",
  sep=""
)

dim(textMatrix)

labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = "Asthma",
  yLabels = names(MEs),
  ySymbols = names(MEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 0.8,
  zlim = c(-1,1),
  main = "Module-trait relationships"
)

significant_modules <- rownames(moduleTraitCor)[
  abs(moduleTraitCor[,1]) > 0.3 &
    moduleTraitPvalue[,1] < 0.05
]

significant_modules


darkturquoise_genes <- colnames(datExpr)[
  moduleColors == "darkturquoise"
]

length(darkturquoise_genes)

head(darkturquoise_genes)


darkturquoise_symbols <- sub(
  ".*-",
  "",
  darkturquoise_genes
)

head(darkturquoise_symbols)


length(unique(darkturquoise_symbols))


library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)


gene_entrez <- bitr(
  darkturquoise_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

head(gene_entrez)

dim(gene_entrez)


ego_BP <- enrichGO(
  gene = gene_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  readable = TRUE
)

head(ego_BP)


dotplot(
  ego_BP,
  showCategory = 10
)

ggsave(
  "WGCNA_darkturquoise_GO_BP_dotplot.png",
  plot = dotplot(ego_BP, showCategory = 10),
  width = 8,
  height = 6,
  dpi = 300
)


moduleTraitCor["MEdarkturquoise", ]


moduleTraitPvalue["MEdarkturquoise", ]



darkturquoise_cor <- matrix(
  moduleTraitCor["MEdarkturquoise", ],
  nrow = 1,
  dimnames = list(
    "darkturquoise module",
    "Asthma"
  )
)

darkturquoise_cor


darkturquoise_p <- matrix(
  moduleTraitPvalue["MEdarkturquoise", ],
  nrow = 1
)


library(WGCNA)

textMatrix <- paste(
  round(darkturquoise_cor, 2),
  "\n(p=",
  signif(darkturquoise_p, 2),
  ")",
  sep=""
)


labeledHeatmap(
  Matrix = darkturquoise_cor,
  xLabels = "Asthma",
  yLabels = "Darkturquoise module",
  ySymbols = "Darkturquoise module",
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 1.5,
  zlim = c(-1,1),
  main = "Darkturquoise module–Asthma relationship"
)

labeledHeatmap(
  Matrix = darkturquoise_cor,
  xLabels = "Asthma",
  yLabels = "Darkturquoise module",
  ySymbols = "Darkturquoise module",
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 1.5,
  zlim = c(-1,1),
  main = "Darkturquoise module–Asthma relationship"
)

par(mar=c(5,8,4,2))

labeledHeatmap(
  Matrix = darkturquoise_cor,
  xLabels = "Asthma",
  yLabels = "Darkturquoise module",
  ySymbols = "Darkturquoise module",
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 1.5,
  zlim = c(-1,1),
  main = "Darkturquoise module–Asthma relationship"
)


png(
  "WGCNA_darkturquoise_module_trait_relationship.png",
  width = 1500,
  height = 800,
  res = 200
)

par(mar=c(5,8,4,2))

labeledHeatmap(
  Matrix = darkturquoise_cor,
  xLabels = "Asthma",
  yLabels = "MEdarkturquoise",
  ySymbols = "MEdarkturquoise",
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  setStdMargins = FALSE,
  cex.text = 2,
  zlim = c(-1,1),
  main = "Darkturquoise module–Asthma relationship"
)

dev.off()


# Calculate module membership (MM)

MM <- cor(
  datExpr,
  MEs,
  use = "p"
)

MM_pvalue <- corPvalueStudent(
  MM,
  nrow(datExpr)
)

trait_asthma


GS <- cor(
  datExpr,
  trait_asthma,
  use = "p"
)

GS_pvalue <- corPvalueStudent(
  GS,
  nrow(datExpr)
)

hub_data <- data.frame(
  Gene = darkturquoise_genes,
  MM = MM[darkturquoise_genes, "MEdarkturquoise"],
  GS = GS[darkturquoise_genes,1]
)


head(hub_data)

hub_data <- hub_data[
  order(-abs(hub_data$MM)),
]

head(hub_data,10)


write.csv(
  hub_data,
  "WGCNA_darkturquoise_hub_genes.csv",
  row.names = FALSE
)


library(ggplot2)
library(ggrepel)


top10 <- head(hub_data,10)


ggplot(
  hub_data,
  aes(
    x = MM,
    y = GS
  )
)+
  geom_point()+
  geom_text_repel(
    data = top10,
    aes(label = sub(".*-", "", Gene))
  )+
  theme_classic()+
  xlab("Module Membership (MM)")+
  ylab("Gene Significance (GS)")



library(ggplot2)
library(ggrepel)

top10 <- head(hub_data,10)

p <- ggplot(
  hub_data,
  aes(
    x = MM,
    y = GS
  )
)+
  geom_point()+
  geom_text_repel(
    data = top10,
    aes(label = sub(".*-", "", Gene))
  )+
  theme_classic()+
  xlab("Module Membership (MM)")+
  ylab("Gene Significance (GS)")

p


geom_text_repel(
  data = top10,
  aes(label = sub(".*-", "", Gene)),
  size = 4,
  max.overlaps = Inf,
  box.padding = 0.5,
  point.padding = 0.3
)



ggplot(
  hub_data,
  aes(
    x = MM,
    y = GS
  )
)+
  geom_point()+
  geom_point(
    data = top10,
    color = "red",
    size = 3
  )+
  geom_text_repel(
    data = top10,
    aes(label = sub(".*-", "", Gene)),
    size = 4
  )+
  theme_classic()+
  xlab("Module Membership (MM)")+
  ylab("Gene Significance (GS)")




p <- ggplot(
  hub_data,
  aes(
    x = MM,
    y = GS
  )
)+
  geom_point()+
  geom_point(
    data = top10,
    color = "red",
    size = 3
  )+
  geom_text_repel(
    data = top10,
    aes(label = sub(".*-", "", Gene)),
    size = 4
  )+
  theme_classic()+
  xlab("Module Membership (MM)")+
  ylab("Gene Significance (GS)")


p


ggsave(
  "WGCNA_darkturquoise_hub_gene_MM_GS_plot.png",
  plot = p,
  width = 7,
  height = 6,
  dpi = 300
)



top10_hub_genes <- head(hub_data, 10)

top10_hub_genes



top10_table <- data.frame(
  Gene = sub(".*-", "", top10_hub_genes$Gene),
  MM = top10_hub_genes$MM,
  GS = top10_hub_genes$GS
)

top10_table



write.csv(
  top10_table,
  "WGCNA_darkturquoise_top10_hub_genes.csv",
  row.names = FALSE
)