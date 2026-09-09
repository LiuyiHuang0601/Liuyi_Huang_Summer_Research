rm(list = ls())

library(readxl)
library(readr)
library(dplyr)
library(ggplot2)

# Load normalized expression data
expr <- read_excel(
  "Desktop/学习/科研/26summer 科研项目/GSE240567_标准化矩阵_桌面版.xlsx"
)

# Load phenotype/metadata
meta <- read_csv(
  "Desktop/学习/科研/26summer 科研项目/GSE240567_phenoData.csv"
)

# Check dimensions
dim(expr)
dim(meta)

# Check expression sample IDs
colnames(expr)[1:10]

# Check metadata
colnames(meta)
head(meta[, c("title", "Sex:ch1")])


# Create sample IDs in metadata
meta <- meta %>%
  mutate(
    sample_id = sub("\\s.*$", "", title)
  )

# Create sample IDs from expression matrix
expr_sample_ids <- colnames(expr)[-1]
expr_sample_ids <- sub("^X", "", expr_sample_ids)

# Check sample matching
length(expr_sample_ids)
length(intersect(expr_sample_ids, meta$sample_id))

setdiff(expr_sample_ids, meta$sample_id)

meta_match <- meta %>%
  filter(sample_id %in% expr_sample_ids)

meta_match <- meta_match[
  match(expr_sample_ids, meta_match$sample_id),
]

all(meta_match$sample_id == expr_sample_ids)

table(meta_match$`Sex:ch1`)


# Build expression matrix for PCA
expr_mat <- as.matrix(expr[, -1])

rownames(expr_mat) <- expr$Gene

expr_mat <- t(expr_mat)

dim(expr_mat)


gene_sd <- apply(expr_mat, 2, sd, na.rm = TRUE)

sum(gene_sd == 0 | is.na(gene_sd))

expr_mat_pca <- expr_mat[
  ,
  !is.na(gene_sd) & gene_sd > 0,
  drop = FALSE
]

dim(expr_mat_pca)


# Run PCA
pca <- prcomp(
  expr_mat_pca,
  center = TRUE,
  scale. = FALSE
)

summary(pca)

# Variance explained by each PC
pca_var <- pca$sdev^2 / sum(pca$sdev^2)

pc1_var <- round(pca_var[1] * 100, 1)
pc2_var <- round(pca_var[2] * 100, 1)

pc1_var
pc2_var

# Create PCA dataframe
pca_df <- data.frame(
  Sample_ID = expr_sample_ids,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Sex = meta_match$`Sex:ch1`
)

head(pca_df)
table(pca_df$Sex)


# Plot PCA colored by sex
pca_plot <- ggplot(
  pca_df,
  aes(x = PC1, y = PC2, color = Sex)
) +
  geom_point(size = 2.5, alpha = 0.8) +
  theme_classic(base_size = 14) +
  labs(
    title = "PCA of normalized gene expression",
    subtitle = "GSE240567",
    x = paste0("PC1 (", pc1_var, "%)"),
    y = paste0("PC2 (", pc2_var, "%)"),
    color = "Sex"
  )

pca_plot


# Add other metadata variables to PCA dataframe
pca_df$Site <- meta_match$`site:ch1`

pca_df$Status <- ifelse(
  grepl("Case", meta_match$title),
  "Case",
  "Control"
)


ggplot(
  pca_df,
  aes(x = PC1, y = PC2, color = Site)
) +
  geom_point(size = 2.5, alpha = 0.8) +
  theme_classic(base_size = 14) +
  labs(
    title = "PCA colored by site",
    x = paste0("PC1 (", pc1_var, "%)"),
    y = paste0("PC2 (", pc2_var, "%)"),
    color = "Site"
  )

ggplot(
  pca_df,
  aes(x = PC1, y = PC2, color = Status)
) +
  geom_point(size = 2.5, alpha = 0.8) +
  theme_classic(base_size = 14) +
  labs(
    title = "PCA colored by asthma status",
    x = paste0("PC1 (", pc1_var, "%)"),
    y = paste0("PC2 (", pc2_var, "%)"),
    color = "Status"
  )


# Split gene ID and gene symbol
expr <- expr %>%
  mutate(
    Ensembl_ID = sub("-.*$", "", Gene),
    Gene_symbol = sub("^.*-", "", Gene)
  )

head(expr[, c("Gene", "Ensembl_ID", "Gene_symbol")])


library(AnnotationDbi)
library(org.Hs.eg.db)

gene_annotation <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(expr$Ensembl_ID),
  keytype = "ENSEMBL",
  columns = c("ENSEMBL", "SYMBOL", "CHR")
)

head(gene_annotation)


xy_annotation <- gene_annotation %>%
  filter(CHR %in% c("X", "Y")) %>%
  distinct(ENSEMBL, .keep_all = TRUE)

table(xy_annotation$CHR)

nrow(xy_annotation)


xy_annotation %>%
  filter(CHR == "Y")


# Check Y-linked genes directly from gene symbols in expression data

y_genes_check <- c(
  "RPS4Y1",
  "KDM5D",
  "DDX3Y",
  "EIF1AY",
  "UTY",
  "USP9Y",
  "ZFY",
  "TMSB4Y",
  "NLGN4Y",
  "TXLNGY",
  "PRKY",
  "PCDH11Y",
  "TBL1Y",
  "SRY",
  "TTTY10"
)

expr %>%
  filter(Gene_symbol %in% y_genes_check) %>%
  dplyr::select(Gene, Ensembl_ID, Gene_symbol)


sex_chr_expr <- expr %>%
  filter(Ensembl_ID %in% sex_chr_annotation$ensembl_gene_id)

dim(sex_chr_expr)



library(biomaRt)

ensembl <- useEnsembl(
  biomart = "genes",
  dataset = "hsapiens_gene_ensembl",
  mirror = "useast"
)

biomart_annotation <- getBM(
  attributes = c(
    "ensembl_gene_id",
    "chromosome_name",
    "hgnc_symbol"
  ),
  filters = "ensembl_gene_id",
  values = unique(expr$Ensembl_ID),
  mart = ensembl
)


dim(biomart_annotation)
head(biomart_annotation)

sex_chr_annotation <- biomart_annotation %>%
  filter(chromosome_name %in% c("X", "Y")) %>%
  distinct(ensembl_gene_id, .keep_all = TRUE)

table(sex_chr_annotation$chromosome_name)
nrow(sex_chr_annotation)


sex_chr_expr <- expr %>%
  filter(Ensembl_ID %in% sex_chr_annotation$ensembl_gene_id)

dim(sex_chr_expr)


sample_cols <- colnames(expr)[2:537]

sex_chr_mat <- sex_chr_expr %>%
  dplyr::select(all_of(sample_cols)) %>%
  as.matrix()

rownames(sex_chr_mat) <- make.unique(sex_chr_expr$Ensembl_ID)

sex_chr_pca_input <- t(sex_chr_mat)

dim(sex_chr_pca_input)



sex_chr_sd <- apply(
  sex_chr_pca_input,
  2,
  sd,
  na.rm = TRUE
)

sum(sex_chr_sd == 0 | is.na(sex_chr_sd))

sex_chr_pca_input <- sex_chr_pca_input[
  ,
  !is.na(sex_chr_sd) & sex_chr_sd > 0,
  drop = FALSE
]

dim(sex_chr_pca_input)



# PCA using all sex-chromosome genes
sex_chr_pca <- prcomp(
  sex_chr_pca_input,
  center = TRUE,
  scale. = FALSE
)

# Calculate variance explained
sex_chr_var <- sex_chr_pca$sdev^2 / sum(sex_chr_pca$sdev^2)

sex_chr_pc1 <- round(sex_chr_var[1] * 100, 1)
sex_chr_pc2 <- round(sex_chr_var[2] * 100, 1)

sex_chr_pc1
sex_chr_pc2


sex_chr_pca_df <- data.frame(
  Sample_ID = expr_sample_ids,
  PC1 = sex_chr_pca$x[, 1],
  PC2 = sex_chr_pca$x[, 2],
  Sex = meta_match$`Sex:ch1`
)

head(sex_chr_pca_df)
table(sex_chr_pca_df$Sex)


sex_chr_pca_plot <- ggplot(
  sex_chr_pca_df,
  aes(x = PC1, y = PC2, color = Sex)
) +
  geom_point(size = 2.5, alpha = 0.8) +
  theme_classic(base_size = 14) +
  labs(
    title = "PCA based on all sex-chromosome genes",
    subtitle = "681 genes: 675 X-linked and 6 Y-linked",
    x = paste0("PC1 (", sex_chr_pc1, "%)"),
    y = paste0("PC2 (", sex_chr_pc2, "%)"),
    color = "Sex"
  )

sex_chr_pca_plot