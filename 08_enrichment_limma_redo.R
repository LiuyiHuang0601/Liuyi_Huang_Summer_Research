rm(list = ls())

library(dplyr)
library(readr)

# Load final limma-voom results
res_limma <- read_csv(
  "Desktop/学习/科研/26summer 科研项目/asthma vs control/limma/limma_voom_results.csv"
)

# Check data
dim(res_limma)
colnames(res_limma)
head(res_limma)

# Check different thresholds for enrichment input

threshold_counts <- data.frame(
  Criterion = c(
    "adj.P.Val < 0.05 & |logFC| >= 0.5",
    "adj.P.Val < 0.01 & |logFC| >= 0.5",
    "adj.P.Val < 0.05 & |logFC| >= 0.75",
    "adj.P.Val < 0.01 & |logFC| >= 0.75",
    "adj.P.Val < 0.05 & |logFC| >= 0.8",
    "adj.P.Val < 0.05 & |logFC| >= 1"
  ),
  N_genes = c(
    sum(res_limma$adj.P.Val < 0.05 & abs(res_limma$logFC) >= 0.5, na.rm = TRUE),
    sum(res_limma$adj.P.Val < 0.01 & abs(res_limma$logFC) >= 0.5, na.rm = TRUE),
    sum(res_limma$adj.P.Val < 0.05 & abs(res_limma$logFC) >= 0.75, na.rm = TRUE),
    sum(res_limma$adj.P.Val < 0.01 & abs(res_limma$logFC) >= 0.75, na.rm = TRUE),
    sum(res_limma$adj.P.Val < 0.05 & abs(res_limma$logFC) >= 0.8, na.rm = TRUE),
    sum(res_limma$adj.P.Val < 0.05 & abs(res_limma$logFC) >= 1, na.rm = TRUE)
  )
)

threshold_counts


# Select genes for limma enrichment
enrich_genes_limma <- res_limma %>%
  filter(
    !is.na(adj.P.Val),
    adj.P.Val < 0.05,
    abs(logFC) >= 0.5
  )

# Check number of genes
nrow(enrich_genes_limma)

# Check direction
table(
  ifelse(
    enrich_genes_limma$logFC > 0,
    "Up",
    "Down"
  )
)

library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

# Extract Ensembl IDs
enrich_genes_limma <- enrich_genes_limma %>%
  mutate(
    Ensembl_ID = sub("-.*", "", gene_id)
  )

# Convert Ensembl IDs to ENTREZ IDs
gene_mapping_limma <- bitr(
  enrich_genes_limma$Ensembl_ID,
  fromType = "ENSEMBL",
  toType = c("ENTREZID", "SYMBOL"),
  OrgDb = org.Hs.eg.db
)

# Check mapping
length(unique(gene_mapping_limma$ENSEMBL))

# Mapping percentage
length(unique(gene_mapping_limma$ENSEMBL)) / 281 * 100

# Prepare unique ENTREZ IDs
entrez_genes_limma <- unique(gene_mapping_limma$ENTREZID)

length(entrez_genes_limma)library(clusterProfiler)
library(org.Hs.eg.db)
library(AnnotationDbi)

# Extract Ensembl IDs
enrich_genes_limma <- enrich_genes_limma %>%
  mutate(
    Ensembl_ID = sub("-.*", "", gene_id)
  )

# Convert Ensembl IDs to ENTREZ IDs
gene_mapping_limma <- bitr(
  enrich_genes_limma$Ensembl_ID,
  fromType = "ENSEMBL",
  toType = c("ENTREZID", "SYMBOL"),
  OrgDb = org.Hs.eg.db
)

# Check mapping
length(unique(gene_mapping_limma$ENSEMBL))

# Mapping percentage
length(unique(gene_mapping_limma$ENSEMBL)) / 281 * 100

# Prepare unique ENTREZ IDs
entrez_genes_limma <- unique(gene_mapping_limma$ENTREZID)

length(entrez_genes_limma)

# Build background gene set for limma enrichment
background_limma <- res_limma %>%
  filter(!is.na(adj.P.Val)) %>%
  mutate(
    Ensembl_ID = sub("-.*", "", gene_id)
  )

background_mapping_limma <- bitr(
  unique(background_limma$Ensembl_ID),
  fromType = "ENSEMBL",
  toType = c("ENTREZID", "SYMBOL"),
  OrgDb = org.Hs.eg.db
)

background_entrez_limma <- unique(background_mapping_limma$ENTREZID)

# Check background size
length(unique(background_limma$Ensembl_ID))
length(background_entrez_limma)

# GO Biological Process enrichment - limma
ego_bp_limma <- enrichGO(
  gene = entrez_genes_limma,
  universe = background_entrez_limma,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

bp_results_limma <- as.data.frame(ego_bp_limma)

nrow(bp_results_limma)

cat(
  paste0(
    1:min(15, nrow(bp_results_limma)), ". ",
    bp_results_limma$Description[1:min(15, nrow(bp_results_limma))],
    collapse = "\n"
  )
)

# Check final limma BP results
nrow(bp_results_limma)

bp_top15_limma <- bp_results_limma %>%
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
  bp_top15_limma[, c("Description", "GeneRatio", "Count", "p.adjust")]
)

# Final BP Top 15 table - limma
bp_table_limma <- bp_results_limma %>%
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

View(bp_table_limma)

# Export BP table
write.csv(
  bp_table_limma,
  "~/Desktop/limma_GO_BP_Top15.csv",
  row.names = FALSE
)

# Final GO Biological Process dotplot - limma
bp_plot_limma <- dotplot(
  ego_bp_limma,
  showCategory = 15,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("GO Biological Process Enrichment - limma") +
  scale_y_discrete(
    labels = function(x) stringr::str_wrap(x, width = 45)
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 16
    ),
    axis.text.y = element_text(size = 9),
    plot.margin = margin(
      t = 15,
      r = 25,
      b = 15,
      l = 25
    )
  )

bp_plot_limma

ggsave(
  "~/Desktop/limma_GO_BP_dotplot.png",
  plot = bp_plot_limma,
  width = 13,
  height = 8,
  dpi = 300,
  bg = "white"
)

# GO Cellular Component enrichment - limma
ego_cc_limma <- enrichGO(
  gene = entrez_genes_limma,
  universe = background_entrez_limma,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

cc_results_limma <- as.data.frame(ego_cc_limma)

nrow(cc_results_limma)

cat(
  paste0(
    1:min(15, nrow(cc_results_limma)), ". ",
    cc_results_limma$Description[1:min(15, nrow(cc_results_limma))],
    collapse = "\n"
  )
)

# Make final CC table
cc_table_limma <- cc_results_limma %>%
  arrange(p.adjust) %>%
  dplyr::select(
    ID,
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

View(cc_table_limma)

# Export CC table
write.csv(
  cc_table_limma,
  "~/Desktop/limma_GO_CC_ALL.csv",
  row.names = FALSE
)

# Final GO Cellular Component dotplot - limma
cc_plot_limma <- dotplot(
  ego_cc_limma,
  showCategory = 12,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("GO Cellular Component Enrichment - limma") +
  scale_y_discrete(
    labels = function(x) stringr::str_wrap(x, width = 40)
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 16
    ),
    axis.text.y = element_text(size = 9)
  )

cc_plot_limma

ggsave(
  "~/Desktop/limma_GO_CC_dotplot.png",
  plot = cc_plot_limma,
  width = 12,
  height = 8,
  dpi = 300
)

# GO Molecular Function enrichment - limma
ego_mf_limma <- enrichGO(
  gene = entrez_genes_limma,
  universe = background_entrez_limma,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

mf_results_limma <- as.data.frame(ego_mf_limma)

nrow(mf_results_limma)

cat(
  paste0(
    1:min(15, nrow(mf_results_limma)), ". ",
    mf_results_limma$Description[1:min(15, nrow(mf_results_limma))],
    collapse = "\n"
  )
)

# GO Molecular Function enrichment - limma
ego_mf_limma <- enrichGO(
  gene = entrez_genes_limma,
  universe = background_entrez_limma,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

mf_results_limma <- as.data.frame(ego_mf_limma)

nrow(mf_results_limma)

cat(
  paste0(
    1:min(15, nrow(mf_results_limma)), ". ",
    mf_results_limma$Description[1:min(15, nrow(mf_results_limma))],
    collapse = "\n"
  )
)

# Make final MF table - limma
mf_table_limma <- mf_results_limma %>%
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

View(mf_table_limma)

# Export MF table
write.csv(
  mf_table_limma,
  "~/Desktop/limma_GO_MF_ALL.csv",
  row.names = FALSE
)

# MF dotplot
mf_plot_limma <- dotplot(
  ego_mf_limma,
  showCategory = 15,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("GO Molecular Function Enrichment - limma") +
  scale_y_discrete(
    labels = function(x) stringr::str_wrap(x, width = 40)
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    axis.text.y = element_text(size = 9)
  )

mf_plot_limma

ggsave(
  "~/Desktop/limma_GO_MF_dotplot.png",
  plot = mf_plot_limma,
  width = 12,
  height = 8,
  dpi = 300
)

# KEGG pathway enrichment - limma
ekegg_limma <- enrichKEGG(
  gene = entrez_genes_limma,
  universe = background_entrez_limma,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

kegg_results_limma <- as.data.frame(ekegg_limma)

nrow(kegg_results_limma)

cat(
  paste0(
    1:min(15, nrow(kegg_results_limma)), ". ",
    kegg_results_limma$Description[1:min(15, nrow(kegg_results_limma))],
    collapse = "\n"
  )
)

# KEGG results table - limma
kegg_table_limma <- kegg_results_limma %>%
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

View(kegg_table_limma)

View(
  kegg_table_limma[, c(
    "Description",
    "GeneRatio",
    "Count",
    "p.adjust"
  )]
)

# KEGG dotplot - limma
kegg_plot_limma <- dotplot(
  ekegg_limma,
  showCategory = 6,
  x = "GeneRatio",
  color = "p.adjust"
) +
  ggtitle("KEGG Pathway Enrichment - limma") +
  scale_y_discrete(
    labels = function(x) stringr::str_wrap(x, width = 40)
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 16
    ),
    axis.text.y = element_text(size = 10)
  )

kegg_plot_limma

ggsave(
  "~/Desktop/KEGG_limma.png",
  plot = kegg_plot_limma,
  width = 11,
  height = 6.5,
  dpi = 300
)


# Prepare KEGG enrichment table - limma
kegg_table_limma <- kegg_results_limma %>%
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

View(kegg_table_limma)

# Export KEGG enrichment table
write.csv(
  kegg_table_limma,
  "~/Desktop/limma_KEGG_enrichment_table.csv",
  row.names = FALSE
)