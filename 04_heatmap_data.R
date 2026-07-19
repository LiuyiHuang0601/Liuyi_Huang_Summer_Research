# ============================================================
# 04_heatmap_data.R
# Purpose:
# Prepare normalized expression data and metadata for heatmap
# ============================================================

getwd()

list.files()

library(readxl)
library(dplyr)
library(tibble)


expr_raw <- read_excel(
  "GSE240567_标准化矩阵_桌面版.xlsx",
  sheet = 1
)

dim(expr_raw)

colnames(expr_raw)[1:15]

head(expr_raw[, 1:8])

pheno <- read.csv(
  
  "GSE240567_phenoData.csv",
  
  check.names = FALSE,
  
  stringsAsFactors = FALSE
  
)

dim(pheno)

colnames(pheno)

head(pheno)

# ==========================
# Check expression matrix
# ==========================

colnames(expr_raw)

head(expr_raw)

str(expr_raw)

# ==========================
# Check metadata
# ==========================

colnames(pheno)

# ============================================================
# Identify gene column and sample ID column
# ============================================================

colnames(expr_raw)[1:5]

head(expr_raw[[1]], 10)

colnames(pheno)[1:15]

head(pheno[, 1:10])

grep(
  "sample|accession|geo|title|id",
  colnames(pheno),
  value = TRUE,
  ignore.case = TRUE
)

colnames(expr_raw)[1:5]

head(expr_raw[[1]], 10)

# ============================================================
# Extract gene symbols
# ============================================================

expr_raw$GeneSymbol <- sub(".*-", "", expr_raw$Gene)

head(expr_raw[, c("Gene", "GeneSymbol")])


# ============================================================
# Define the 8 signature genes
# ============================================================

t2_genes <- c(
  "POSTN",
  "SERPINB2",
  "CLCA1"
)

t17_genes <- c(
  "CXCL1",
  "CXCL2",
  "CXCL3",
  "CSF3",
  "CXCL8"
)

genes_use <- c(t2_genes, t17_genes)


# Check whether all 8 genes are present
missing_genes <- setdiff(
  genes_use,
  unique(expr_raw$GeneSymbol)
)

missing_genes

colnames(expr_raw)


expr_raw$GeneSymbol <- sub(".*-", "", expr_raw$Gene)

tail(colnames(expr_raw), 5)

head(expr_raw[, c("Gene", "GeneSymbol")], 10)

missing_genes <- setdiff(
  genes_use,
  unique(expr_raw$GeneSymbol)
)

missing_genes

# ============================================================
# Extract the 8 signature genes
# ============================================================

expr_8 <- expr_raw |>
  filter(GeneSymbol %in% genes_use)

nrow(expr_8)

expr_8$GeneSymbol

# ============================================================
# Arrange genes in the desired order
# ============================================================

expr_8$GeneSymbol <- factor(
  expr_8$GeneSymbol,
  levels = genes_use
)

expr_8 <- expr_8 |>
  arrange(GeneSymbol)

expr_8$GeneSymbol

# ============================================================
# Create numeric expression matrix
# ============================================================

expr_mat_8 <- expr_8 |>
  select(-Gene, -GeneSymbol) |>
  as.matrix()

rownames(expr_mat_8) <- as.character(expr_8$GeneSymbol)

dim(expr_mat_8)
rownames(expr_mat_8)

# ============================================================
# Create numeric expression matrix
# ============================================================

expr_mat_8 <- expr_8 |>
  dplyr::select(-Gene, -GeneSymbol) |>
  as.data.frame() |>
  as.matrix()

rownames(expr_mat_8) <- as.character(expr_8$GeneSymbol)

dim(expr_mat_8)
rownames(expr_mat_8)

class(expr_mat_8)

sum(is.na(expr_mat_8))

range(expr_mat_8, na.rm = TRUE)

# ============================================================
# Row Z-score transformation
# ============================================================

expr_z <- t(scale(t(expr_mat_8)))

dim(expr_z)
rownames(expr_z)
range(expr_z, na.rm = TRUE)
sum(is.na(expr_z))


# ============================================================
# K-means clustering of samples
# ============================================================

set.seed(123)

km3 <- kmeans(
  t(expr_z),
  centers = 3,
  nstart = 100
)

table(km3$cluster)

sample_cluster <- data.frame(
  sample_id = colnames(expr_z),
  kmeans_cluster = km3$cluster,
  stringsAsFactors = FALSE
)

head(sample_cluster)
table(sample_cluster$kmeans_cluster)

write.csv(
  expr_z,
  "heatmap_8gene_row_zscore_matrix.csv",
  row.names = TRUE
)

write.csv(
  sample_cluster,
  "heatmap_sample_cluster_assignments.csv",
  row.names = FALSE
)

range(expr_z, na.rm = TRUE)
table(km3$cluster)