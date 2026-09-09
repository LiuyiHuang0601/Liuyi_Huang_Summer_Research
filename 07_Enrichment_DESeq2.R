# ============================================================
# DESeq2 enrichment analysis
# GO: BP, CC, MF
# KEGG pathway analysis
# Input: DESeq2 significant DEGs
# ============================================================

# Install BiocManager if it is not already installed
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Bioconductor packages
bioc_packages <- c(
  "clusterProfiler",
  "org.Hs.eg.db",
  "AnnotationDbi",
  "enrichplot"
)

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

# CRAN packages
cran_packages <- c(
  "ggplot2",
  "dplyr",
  "readr"
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(readr)

library(clusterProfiler)
library(AnnotationDbi)

deseq2_deg <- read.csv(
  "DESeq2_significant_DEGs.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

head(deseq2_deg)
colnames(deseq2_deg)
dim(deseq2_deg)

deseq2_deg <- read.csv(
  "DESeq2_significant_DEGs.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

head(deseq2_deg)

deseq2_deg$ensembl_id <- sub(
  "-.*",
  "",
  deseq2_deg$gene_id
)

head(deseq2_deg$ensembl_id)

gene_convert <- bitr(
  deseq2_deg$ensembl_id,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

head(gene_convert)

conversion_rate <- nrow(gene_convert) / nrow(deseq2_deg)

conversion_rate

entrez_gene <- gene_convert$ENTREZID

head(entrez_gene)

ego_BP <- enrichGO(
  gene = entrez_gene,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

head(ego_BP)

dim(ego_BP)

write.csv(
  as.data.frame(ego_BP),
  "DESeq2_GO_BP_results.csv",
  row.names = FALSE
)

dotplot(
  ego_BP,
  showCategory = 10
)

ego_CC <- enrichGO(
  gene = entrez_gene,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

head(ego_CC)

length(entrez_gene)

ego_CC_relaxed <- enrichGO(
  gene = entrez_gene,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.1,
  qvalueCutoff = 0.2,
  readable = TRUE
)

head(ego_CC_relaxed)

ego_MF <- enrichGO(
  gene = entrez_gene,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

head(ego_MF)

dim(ego_MF)

write.csv(
  as.data.frame(ego_MF),
  "DESeq2_GO_MF_results.csv",
  row.names = FALSE
)

dotplot(
  ego_BP,
  showCategory = 10
)

ggsave(
  "DESeq2_GO_BP_dotplot.png",
  width = 8,
  height = 6
)

library(ggplot2)

ggsave(
  "DESeq2_GO_BP_dotplot.png",
  width = 8,
  height = 6
)

p_MF <- dotplot(
  ego_MF,
  showCategory = 10
)

p_MF

ggsave(
  "DESeq2_GO_MF_dotplot.png",
  plot = p_MF,
  width = 8,
  height = 6
)

write.csv(
  as.data.frame(ego_MF),
  "DESeq2_GO_MF_results.csv",
  row.names = FALSE
)

ekegg <- enrichKEGG(
  gene = entrez_gene,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)


deseq2_deg <- read.csv(
  "DESeq2_significant_DEGs.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

head(deseq2_deg)


deseq2_deg$ensembl_id <- sub(
  "-.*",
  "",
  deseq2_deg$gene_id
)

head(deseq2_deg$ensembl_id)


gene_convert <- bitr(
  deseq2_deg$ensembl_id,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

head(gene_convert)

entrez_gene <- gene_convert$ENTREZID

head(entrez_gene)


ekegg <- enrichKEGG(
  gene = entrez_gene,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

ekegg <- enrichKEGG(
  gene = entrez_gene,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)


deseq2_deg$ensembl_id <- sub(
  "-.*",
  "",
  deseq2_deg$gene_id
)

gene_convert <- bitr(
  deseq2_deg$ensembl_id,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

head(gene_convert)

entrez_gene <- gene_convert$ENTREZID

ego_BP <- enrichGO(
  gene = entrez_gene,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

dotplot(
  ego_BP,
  showCategory = 10
)

ego_CC <- enrichGO(
  gene = entrez_gene,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

dotplot(
  ego_CC,
  showCategory = 10
)

ggsave(
  "DESeq2_GO_CC_dotplot.png",
  width = 8,
  height = 6
)

ego_MF <- enrichGO(
  gene = entrez_gene,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

dotplot(
  ego_MF,
  showCategory = 10
)

ggsave(
  "DESeq2_GO_MF_dotplot.png",
  width = 8,
  height = 6
)

ggsave(
  "DESeq2_GO_MF_dotplot.png",
  width = 8,
  height = 6
)

list.files()

dim(as.data.frame(ego_CC))

head(as.data.frame(ego_BP))

head(as.data.frame(ego_MF))