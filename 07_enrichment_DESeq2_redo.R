rm(list = ls())

library(dplyr)
library(readr)

res_deseq <- read_csv(
  "Desktop/学习/科研/26summer 科研项目/asthma vs control/deseq2/DESeq2_results.csv"
)

# Count genes under different thresholds
cat("padj < 0.05:",
    sum(!is.na(res_deseq$padj) & res_deseq$padj < 0.05), "\n")

cat("padj < 0.01:",
    sum(!is.na(res_deseq$padj) & res_deseq$padj < 0.01), "\n")

cat("pvalue < 0.05:",
    sum(!is.na(res_deseq$pvalue) & res_deseq$pvalue < 0.05), "\n")

cat("padj < 0.05 & |log2FC| >= 0.5:",
    sum(!is.na(res_deseq$padj) &
          res_deseq$padj < 0.05 &
          abs(res_deseq$log2FoldChange) >= 0.5), "\n")

cat("padj < 0.01 & |log2FC| >= 0.5:",
    sum(!is.na(res_deseq$padj) &
          res_deseq$padj < 0.01 &
          abs(res_deseq$log2FoldChange) >= 0.5), "\n")

cat("pvalue < 0.01 & |log2FC| >= 0.5:",
    sum(!is.na(res_deseq$pvalue) &
          res_deseq$pvalue < 0.01 &
          abs(res_deseq$log2FoldChange) >= 0.5), "\n")


# Test stricter fold-change thresholds

cat("padj < 0.05 & |log2FC| >= 0.75:",
    sum(!is.na(res_deseq$padj) &
          res_deseq$padj < 0.05 &
          abs(res_deseq$log2FoldChange) >= 0.75), "\n")

cat("padj < 0.01 & |log2FC| >= 0.75:",
    sum(!is.na(res_deseq$padj) &
          res_deseq$padj < 0.01 &
          abs(res_deseq$log2FoldChange) >= 0.75), "\n")

cat("padj < 0.05 & |log2FC| >= 0.8:",
    sum(!is.na(res_deseq$padj) &
          res_deseq$padj < 0.05 &
          abs(res_deseq$log2FoldChange) >= 0.8), "\n")

cat("padj < 0.01 & |log2FC| >= 0.8:",
    sum(!is.na(res_deseq$padj) &
          res_deseq$padj < 0.01 &
          abs(res_deseq$log2FoldChange) >= 0.8), "\n")

cat("padj < 0.05 & |log2FC| >= 1:",
    sum(!is.na(res_deseq$padj) &
          res_deseq$padj < 0.05 &
          abs(res_deseq$log2FoldChange) >= 1), "\n")


sum(!is.na(res_deseq$padj) & res_deseq$padj < 0.05 &
      abs(res_deseq$log2FoldChange) >= 0.75)

sum(!is.na(res_deseq$padj) & res_deseq$padj < 0.01 &
      abs(res_deseq$log2FoldChange) >= 0.75)


# Select genes for enrichment analysis
enrich_genes_deseq <- res_deseq %>%
  filter(
    !is.na(padj),
    padj < 0.05,
    abs(log2FoldChange) >= 0.75
  )

# Check
dim(enrich_genes_deseq)

# Upregulated vs downregulated
table(ifelse(
  enrich_genes_deseq$log2FoldChange > 0,
  "Upregulated",
  "Downregulated"
))


library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

# Extract Ensembl ID
enrich_genes_deseq <- enrich_genes_deseq %>%
  mutate(
    Ensembl_ID = sub("-.*", "", gene_id)
  )

# Convert Ensembl ID to ENTREZ ID
gene_mapping <- bitr(
  enrich_genes_deseq$Ensembl_ID,
  fromType = "ENSEMBL",
  toType = c("ENTREZID", "SYMBOL"),
  OrgDb = org.Hs.eg.db
)

# Check mapping
dim(gene_mapping)
head(gene_mapping)

# How many of the 329 genes were successfully mapped?
length(unique(gene_mapping$ENSEMBL))

# Mapping percentage
length(unique(gene_mapping$ENSEMBL)) / 329 * 100


# Identify unmapped genes
unmapped_genes <- enrich_genes_deseq %>%
  filter(!Ensembl_ID %in% gene_mapping$ENSEMBL)

# Check number
nrow(unmapped_genes)

# Look at the first 20 unmapped genes
unmapped_genes %>%
  dplyr::select(gene_id, Ensembl_ID, log2FoldChange, padj) %>%
  head(20)

# Prepare unique ENTREZ IDs for enrichment
entrez_genes <- unique(gene_mapping$ENTREZID)

length(entrez_genes)

# GO Biological Process enrichment
ego_bp <- enrichGO(
  gene          = entrez_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

# Check results
bp_results <- as.data.frame(ego_bp)

dim(bp_results)

bp_results %>%
  dplyr::select(
    ID,
    Description,
    GeneRatio,
    Count,
    pvalue,
    p.adjust,
    qvalue
  ) %>%
  head(15)

bp_results %>%
  dplyr::select(
    Description,
    GeneRatio,
    Count,
    p.adjust
  ) %>%
  head(15)

cat(
  paste0(
    1:15, ". ",
    bp_results$Description[1:15],
    collapse = "\n"
  )
)

# Build background gene set for enrichment
background_deseq <- res_deseq %>%
  filter(!is.na(padj)) %>%
  mutate(
    Ensembl_ID = sub("-.*", "", gene_id)
  )

background_mapping <- bitr(
  unique(background_deseq$Ensembl_ID),
  fromType = "ENSEMBL",
  toType = c("ENTREZID", "SYMBOL"),
  OrgDb = org.Hs.eg.db
)

background_entrez <- unique(background_mapping$ENTREZID)

length(unique(background_deseq$Ensembl_ID))
length(background_entrez)


ego_bp <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

bp_results <- as.data.frame(ego_bp)

dim(bp_results)

cat(
  paste0(
    1:min(15, nrow(bp_results)), ". ",
    bp_results$Description[1:min(15, nrow(bp_results))],
    collapse = "\n"
  )
)

# Check final BP enrichment results
nrow(bp_results)

bp_top15 <- bp_results %>%
  arrange(p.adjust) %>%
  dplyr::select(
    ID,
    Description,
    GeneRatio,
    Count,
    pvalue,
    p.adjust,
    qvalue,
    geneID
  ) %>%
  head(15)

bp_top15


# View final Top 15 BP terms clearly
View(
  bp_top15 %>%
    dplyr::select(
      Description,
      GeneRatio,
      Count,
      p.adjust
    )
)


View(
  bp_top15[, c("Description", "GeneRatio", "Count", "p.adjust")]
)

# Final GO Biological Process dotplot
bp_plot <- dotplot(
  ego_bp,
  showCategory = 15,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("GO Biological Process Enrichment - DESeq2") +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 45)) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 9)
  )

bp_plot


# GO Cellular Component enrichment
ego_cc <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

cc_results <- as.data.frame(ego_cc)

nrow(cc_results)

cat(
  paste0(
    1:min(15, nrow(cc_results)), ". ",
    cc_results$Description[1:min(15, nrow(cc_results))],
    collapse = "\n"
  )
)


# Check final CC enrichment results
cc_top <- cc_results %>%
  arrange(p.adjust) %>%
  dplyr::select(
    ID,
    Description,
    GeneRatio,
    Count,
    pvalue,
    p.adjust,
    qvalue,
    geneID
  )

View(
  cc_top[, c("Description", "GeneRatio", "Count", "p.adjust")]
)


# Final GO Cellular Component dotplot
cc_plot <- dotplot(
  ego_cc,
  showCategory = 3,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("GO Cellular Component Enrichment - DESeq2") +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 45)) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 9)
  )

cc_plot


# Final sanity check for CC
ego_cc@result %>%
  dplyr::select(
    ID,
    Description,
    GeneRatio,
    BgRatio,
    pvalue,
    p.adjust,
    qvalue,
    Count
  ) %>%
  arrange(p.adjust) %>%
  head(20)



# GO Molecular Function enrichment
ego_mf <- enrichGO(
  gene = entrez_genes,
  universe = background_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

mf_results <- as.data.frame(ego_mf)

nrow(mf_results)

cat(
  paste0(
    1:min(15, nrow(mf_results)), ". ",
    mf_results$Description[1:min(15, nrow(mf_results))],
    collapse = "\n"
  )
)


# Check final MF enrichment results
nrow(mf_results)

mf_top15 <- mf_results %>%
  arrange(p.adjust) %>%
  dplyr::select(
    ID,
    Description,
    GeneRatio,
    Count,
    pvalue,
    p.adjust,
    qvalue,
    geneID
  ) %>%
  head(15)

View(
  mf_top15[, c("Description", "GeneRatio", "Count", "p.adjust")]
)
nrow(mf_results)

mf_top15 <- mf_results %>%
  arrange(p.adjust) %>%
  dplyr::select(
    ID,
    Description,
    GeneRatio,
    Count,
    pvalue,
    p.adjust,
    qvalue,
    geneID
  ) %>%
  head(15)

View(
  mf_top15[, c("Description", "GeneRatio", "Count", "p.adjust")]
)

# Final GO Molecular Function dotplot
mf_plot <- dotplot(
  ego_mf,
  showCategory = 15,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("GO Molecular Function Enrichment - DESeq2") +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 45)) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 9)
  )

mf_plot

# KEGG pathway enrichment
ekegg <- enrichKEGG(
  gene = entrez_genes,
  universe = background_entrez,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

kegg_results <- as.data.frame(ekegg)

nrow(kegg_results)

cat(
  paste0(
    1:min(15, nrow(kegg_results)), ". ",
    kegg_results$Description[1:min(15, nrow(kegg_results))],
    collapse = "\n"
  )
)

# Check KEGG results
kegg_top <- kegg_results %>%
  arrange(p.adjust) %>%
  dplyr::select(
    ID,
    Description,
    GeneRatio,
    BgRatio,
    Count,
    pvalue,
    p.adjust,
    qvalue,
    geneID
  )

View(
  kegg_top[, c("Description", "GeneRatio", "Count", "p.adjust")]
)

# Final KEGG dotplot
kegg_plot <- dotplot(
  ekegg,
  showCategory = 4,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("KEGG Pathway Enrichment - DESeq2") +
  scale_y_discrete(
    labels = function(x) stringr::str_wrap(x, width = 40)
  ) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.y = element_text(size = 10),
    aspect.ratio = 0.65
  )

kegg_plot

# Final KEGG table
kegg_table <- kegg_results %>%
  arrange(p.adjust) %>%
  dplyr::select(
    Description,
    GeneRatio,
    Count,
    p.adjust,
    geneID
  ) %>%
  rename(
    Pathway = Description,
    Genes = geneID
  )

View(kegg_table)

# Convert KEGG Entrez IDs to gene symbols
convert_entrez_to_symbol <- function(x) {
  
  ids <- unlist(strsplit(x, "/"))
  
  symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = ids,
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"
  )
  
  symbols <- symbols[!is.na(symbols)]
  
  paste(symbols, collapse = ", ")
}

kegg_table$Genes <- sapply(
  kegg_table$Genes,
  convert_entrez_to_symbol
)

View(kegg_table)

write.csv(
  kegg_table,
  "~/Desktop/DESeq2_KEGG_Top_Pathways.csv",
  row.names = FALSE
)

# Final GO BP table
bp_table <- bp_results %>%
  arrange(p.adjust) %>%
  dplyr::select(
    Description,
    GeneRatio,
    Count,
    p.adjust,
    geneID
  ) %>%
  head(15) %>%
  rename(
    Term = Description,
    Genes = geneID
  )

View(bp_table)

# Export final BP table
write.csv(
  bp_table,
  "~/Desktop/DESeq2_GO_BP_Top15.csv",
  row.names = FALSE
)

# Final CC table
cc_table <- cc_results %>%
  arrange(p.adjust) %>%
  dplyr::select(
    Description,
    GeneRatio,
    Count,
    p.adjust,
    geneID
  ) %>%
  rename(
    Term = Description,
    Genes = geneID
  )

View(cc_table)

# Export final CC table
write.csv(
  cc_table,
  "~/Desktop/DESeq2_GO_CC_All.csv",
  row.names = FALSE
)

write.csv(
  cc_table,
  "~/Desktop/DESeq2_GO_CC_All.csv",
  row.names = FALSE
)

# Final MF Top 15 table
mf_table <- mf_results %>%
  arrange(p.adjust) %>%
  head(15) %>%
  dplyr::select(
    Description,
    GeneRatio,
    Count,
    p.adjust,
    geneID
  ) %>%
  rename(
    Term = Description,
    Genes = geneID
  )

View(mf_table)

# Export final MF table
write.csv(
  mf_table,
  "~/Desktop/DESeq2_GO_MF_Top15.csv",
  row.names = FALSE
)

# Export final KEGG table
write.csv(
  kegg_table,
  "~/Desktop/DESeq2_KEGG_All.csv",
  row.names = FALSE
)

# Re-export DESeq2 BP
ggsave(
  "~/Desktop/DESeq2_GO_BP_dotplot.png",
  plot = bp_plot,
  width = 13,
  height = 8,
  dpi = 300,
  bg = "white"
)

# Re-export DESeq2 CC
ggsave(
  "~/Desktop/DESeq2_GO_CC_dotplot.png",
  plot = cc_plot,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

# Re-export DESeq2 MF
ggsave(
  "~/Desktop/DESeq2_GO_MF_dotplot.png",
  plot = mf_plot,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)

# Re-export DESeq2 KEGG
ggsave(
  "~/Desktop/DESeq2_KEGG_dotplot.png",
  plot = kegg_plot,
  width = 11,
  height = 6.5,
  dpi = 300,
  bg = "white"
)


library(enrichplot)
library(ggplot2)
library(stringr)

bp_plot <- dotplot(
  ego_bp,
  showCategory = 15,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("GO Biological Process Enrichment - DESeq2") +
  scale_y_discrete(
    labels = function(x) str_wrap(x, width = 42)
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    axis.title = element_text(size = 13),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
  )

bp_plot

ggsave(
  "~/Desktop/DESeq2_GO_BP_dotplot_NEW.png",
  plot = bp_plot,
  width = 13,
  height = 8,
  dpi = 300,
  bg = "white"
)

ont = "BP"