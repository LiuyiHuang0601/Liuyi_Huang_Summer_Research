rm(list = ls())

library(readxl)
library(dplyr)
library(ggplot2)
library(tibble)
library(readr)

expr <- read_excel(
  "data/GSE240567_标准化矩阵_桌面版.xlsx"
)

meta <- read_csv(
  "data/GSE240567_phenoData.csv"
)

dim(expr)
dim(meta)

colnames(expr)[1:10]
colnames(meta)

head(expr[, 1:min(6, ncol(expr))])
head(meta)

excel_sheets("data/GSE240567_标准化矩阵_桌面版.xlsx")

dim(expr)

colnames(expr)[1:10]

head(expr[, 1:6])

names(expr)[1]

ncol(expr)

which(
  sapply(meta, function(x) any(grepl("479870", as.character(x), fixed = TRUE)))
)
colnames(meta)[
  which(
    sapply(meta, function(x) any(grepl("479870", as.character(x), fixed = TRUE)))
  )
]
meta %>%
  select(
    geo_accession,
    all_of(
      colnames(meta)[
        which(
          sapply(meta, function(x) any(grepl("479870", as.character(x), fixed = TRUE)))
        )
      ]
    )
  ) %>%
  head()
expr_sample_ids <- sub("^X", "", colnames(expr)[-1])

head(expr_sample_ids)
length(expr_sample_ids)

expr_sample_ids <- sub("^X", "", colnames(expr)[-1])

meta <- meta %>%
  mutate(
    sample_id = sub("\\s.*$", "", title)
  )

length(intersect(expr_sample_ids, meta$sample_id))

setdiff(expr_sample_ids, meta$sample_id)

sex_columns <- colnames(meta)[
  sapply(
    meta,
    function(x) {
      any(
        grepl(
          "male|female",
          as.character(x),
          ignore.case = TRUE
        ),
        na.rm = TRUE
      )
    }
  )
]

sex_columns

table(meta[[sex_columns[1]]], useNA = "ifany")

meta_match <- meta %>%
  filter(sample_id %in% expr_sample_ids)

meta_match <- meta_match[
  match(expr_sample_ids, meta_match$sample_id),
]

all(meta_match$sample_id == expr_sample_ids)

meta_match$Sex <- gsub("Sex: ", "", meta_match$characteristics_ch1.1)

table(meta_match$Sex)

expr_mat <- as.matrix(expr[, -1])

rownames(expr_mat) <- expr$Gene

expr_mat <- t(expr_mat)

dim(expr_mat)

pca <- prcomp(
  expr_mat,
  center = TRUE,
  scale. = TRUE
)

pca_df <- data.frame(
  PC1 = pca$x[,1],
  PC2 = pca$x[,2],
  Sex = meta_match$Sex
)

summary(pca)

ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2,
    color = Sex
  )
) +
  geom_point(size = 2) +
  theme_classic() +
  labs(
    title = "PCA of GSE240567",
    x = "PC1",
    y = "PC2"
  )

expr$Gene_symbol <- sub("^.*-", "", expr$Gene)

head(expr[, c("Gene", "Gene_symbol")])

sex_marker_genes <- c(
  "XIST",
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
  "SRY"
)

sex_expr <- expr %>%
  filter(Gene_symbol %in% sex_marker_genes)

nrow(sex_expr)

sex_expr$Gene_symbol

nrow(sex_expr)

sex_expr$Gene_symbol

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("biomaRt")


expr$Ensembl_ID <- sub("-.*$", "", expr$Gene)

head(expr[, c("Gene", "Ensembl_ID", "Gene_symbol")])

ensembl <- useEnsembl(
  biomart = "genes",
  dataset = "hsapiens_gene_ensembl"
)

gene_annotation <- getBM(
  attributes = c(
    "ensembl_gene_id",
    "chromosome_name",
    "hgnc_symbol"
  ),
  filters = "ensembl_gene_id",
  values = unique(expr$Ensembl_ID),
  mart = ensembl
)

dim(gene_annotation)
head(gene_annotation)

sex_chr_annotation <- gene_annotation %>%
  filter(chromosome_name %in% c("X", "Y")) %>%
  distinct(ensembl_gene_id, .keep_all = TRUE)

table(sex_chr_annotation$chromosome_name)
nrow(sex_chr_annotation)

sex_chr_expr <- expr %>%
  filter(Ensembl_ID %in% sex_chr_annotation$ensembl_gene_id)

nrow(sex_chr_expr)

sex_chr_mat <- sex_chr_expr %>%
  dplyr::select(dplyr::all_of(colnames(expr)[2:537])) %>%
  as.matrix()

rownames(sex_chr_mat) <- make.unique(sex_chr_expr$Ensembl_ID)

sex_chr_pca_input <- t(sex_chr_mat)

dim(sex_chr_pca_input)

gene_sd <- apply(sex_chr_pca_input, 2, sd, na.rm = TRUE)

sex_chr_pca_input <- sex_chr_pca_input[
  ,
  !is.na(gene_sd) & gene_sd > 0,
  drop = FALSE
]

dim(sex_chr_pca_input)

all(
  sub("^X", "", rownames(sex_chr_pca_input)) ==
    meta_match$sample_id
)

sex_chr_pca <- prcomp(
  sex_chr_pca_input,
  center = TRUE,
  scale. = TRUE
)

sex_chr_var <- sex_chr_pca$sdev^2 /
  sum(sex_chr_pca$sdev^2)

sex_chr_pc1 <- round(sex_chr_var[1] * 100, 1)
sex_chr_pc2 <- round(sex_chr_var[2] * 100, 1)

sex_chr_pca_df <- data.frame(
  Sample_ID = meta_match$sample_id,
  PC1 = sex_chr_pca$x[, 1],
  PC2 = sex_chr_pca$x[, 2],
  Sex = meta_match$Sex
)

sex_chr_pca_plot <- ggplot(
  sex_chr_pca_df,
  aes(
    x = PC1,
    y = PC2,
    color = Sex
  )
) +
  geom_point(
    size = 2.5,
    alpha = 0.8
  ) +
  labs(
    title = "PCA based on sex chromosome genes",
    subtitle = "GSE240567",
    x = paste0("PC1 (", sex_chr_pc1, "%)"),
    y = paste0("PC2 (", sex_chr_pc2, "%)"),
    color = "Sex"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold")
  )

sex_chr_pca_plot

ggsave(
  filename = "PCA_sex_chromosome_all_genes.png",
  plot = sex_chr_pca_plot,
  width = 7,
  height = 6,
  dpi = 300
)

getwd()

gene_var <- apply(
  sex_chr_pca_input,
  2,
  var
)

gene_var <- sort(
  gene_var,
  decreasing = TRUE
)

top20 <- names(gene_var)[1:20]

top20_mat <-
  sex_chr_pca_input[, top20]

prcomp()


sex_marker_expr <- sex_chr_expr %>%
  filter(Gene_symbol %in% sex_marker_genes)

sex_marker_expr$Gene_symbol
nrow(sex_marker_expr)


sex_marker_mat <- sex_marker_expr %>%
  dplyr::select(all_of(expr_sample_ids)) %>%
  as.matrix()

rownames(sex_marker_mat) <- sex_marker_expr$Gene_symbol

colnames(sex_marker_expr)

head(expr_sample_ids)

marker_sample_cols <- make.names(expr_sample_ids)

head(marker_sample_cols)

sex_marker_mat <- sex_marker_expr %>%
  dplyr::select(all_of(marker_sample_cols)) %>%
  as.matrix()

rownames(sex_marker_mat) <- sex_marker_expr$Gene_symbol

dim(sex_marker_mat)

sex_marker_pca_input <- t(sex_marker_mat)

dim(sex_marker_pca_input)

apply(sex_marker_pca_input, 2, sd)

sex_marker_var <- summary(sex_marker_pca)$importance[2, ] * 100

sex_marker_pc1 <- round(sex_marker_var[1], 1)
sex_marker_pc2 <- round(sex_marker_var[2], 1)

sex_marker_pca_df <- data.frame(
  Sample = expr_sample_ids,
  PC1 = sex_marker_pca$x[, 1],
  PC2 = sex_marker_pca$x[, 2],
  Sex = meta_match$Sex
)

sex_marker_pca <- prcomp(
  sex_marker_pca_input,
  center = TRUE,
  scale. = TRUE
)

sex_marker_var <- summary(sex_marker_pca)$importance[2, ] * 100

sex_marker_pc1 <- round(sex_marker_var[1], 1)
sex_marker_pc2 <- round(sex_marker_var[2], 1)

sex_marker_pca_df <- data.frame(
  Sample = expr_sample_ids,
  PC1 = sex_marker_pca$x[, 1],
  PC2 = sex_marker_pca$x[, 2],
  Sex = meta_match$Sex
)

sex_marker_pca_plot <- ggplot(
  sex_marker_pca_df,
  aes(x = PC1, y = PC2, color = Sex)
) +
  geom_point(size = 2.5, alpha = 0.8) +
  theme_classic() +
  labs(
    title = "PCA based on sex marker genes",
    subtitle = "GSE240567",
    x = paste0("PC1 (", sex_marker_pc1, "%)"),
    y = paste0("PC2 (", sex_marker_pc2, "%)"),
    color = "Sex"
  )

sex_marker_pca_plot

ggsave(
  filename = "PCA_sex_marker_genes.png",
  plot = sex_marker_pca_plot,
  width = 7,
  height = 6,
  dpi = 300
)