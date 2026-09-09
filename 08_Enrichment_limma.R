list.files()

# =========================================
# limma enrichment analysis
# Input: limma significant DEGs
# =========================================


library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)


limma_deg <- read.csv(
  "limma_voom_significant_DEGs.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)


head(limma_deg)


limma_deg$ensembl_id <- sub(
  "-.*",
  "",
  limma_deg$gene_id
)

head(limma_deg$ensembl_id)


gene_convert_limma <- bitr(
  limma_deg$ensembl_id,
  fromType = "ENSEMBL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

head(gene_convert_limma)


limma_entrez <- gene_convert_limma$ENTREZID


limma_BP <- enrichGO(
  gene = limma_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

limma_MF <- enrichGO(
  gene = limma_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)


head(as.data.frame(limma_BP))


head(as.data.frame(limma_MF))

dotplot(
  limma_BP,
  showCategory = 10
)

ggsave(
  "limma_GO_BP_dotplot.png",
  width = 8,
  height = 6
)

dotplot(
  limma_MF,
  showCategory = 10
)

ggsave(
  "limma_GO_MF_dotplot.png",
  width = 8,
  height = 6
)


write.csv(
  as.data.frame(limma_BP),
  "limma_GO_BP_results.csv",
  row.names = FALSE
)


write.csv(
  as.data.frame(limma_MF),
  "limma_GO_MF_results.csv",
  row.names = FALSE
)

limma_CC <- enrichGO(
  gene = limma_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

dotplot(
  limma_CC,
  showCategory = 10
)

ggsave(
  "limma_GO_CC_dotplot.png",
  width = 8,
  height = 6
)

write.csv(
  as.data.frame(limma_CC),
  "limma_GO_CC_results.csv",
  row.names = FALSE
)