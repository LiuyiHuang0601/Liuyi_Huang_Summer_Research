# ============================================================
# 05_heatmap_plot.R
# Purpose:
# Generate publication-quality heatmaps for the 8-gene
# T2/T17 signatures across three K-means clusters
# ============================================================


# ============================================================
# 1. Load packages
# ============================================================

library(ComplexHeatmap)
library(circlize)
library(grid)


# ============================================================
# 2. Read prepared data
# ============================================================

# 8 genes × 536 samples, row Z-score matrix
expr_z <- read.csv(
  "heatmap_8gene_row_zscore_matrix.csv",
  row.names = 1,
  check.names = FALSE
)

expr_z <- as.matrix(expr_z)


# Sample-to-cluster assignments with biological labels
sample_cluster <- read.csv(
  "heatmap_sample_cluster_assignments_labeled.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# ============================================================
# 3. Check and align sample order
# ============================================================

stopifnot(
  all(colnames(expr_z) %in% sample_cluster$sample_id)
)

sample_cluster <- sample_cluster[
  match(colnames(expr_z), sample_cluster$sample_id),
]

stopifnot(
  identical(
    colnames(expr_z),
    sample_cluster$sample_id
  )
)


# ============================================================
# 4. Define gene groups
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

gene_order <- c(
  t2_genes,
  t17_genes
)

# Force the desired gene order
expr_z <- expr_z[gene_order, , drop = FALSE]

gene_signature <- factor(
  c(
    rep("T2 signature", length(t2_genes)),
    rep("T17 signature", length(t17_genes))
  ),
  levels = c(
    "T2 signature",
    "T17 signature"
  )
)

names(gene_signature) <- gene_order


# ============================================================
# 5. Define cluster order and colors
# ============================================================

cluster_order <- c(
  "T17HIGH",
  "T2HIGH",
  "T2LOW/T17LOW"
)

sample_cluster$cluster_label <- factor(
  sample_cluster$cluster_label,
  levels = cluster_order
)

cluster_colors <- c(
  "T17HIGH" = "#E69F00",
  "T2HIGH" = "#0072B2",
  "T2LOW/T17LOW" = "#6DBF67"
)

gene_signature_colors <- c(
  "T2 signature" = "#4E79A7",
  "T17 signature" = "#E15759"
)


# ============================================================
# 6. Order samples by biological cluster
# ============================================================

sample_order <- order(
  sample_cluster$cluster_label
)

expr_z_ordered <- expr_z[
  ,
  sample_order,
  drop = FALSE
]

sample_cluster_ordered <- sample_cluster[
  sample_order,
  ,
  drop = FALSE
]


# Add sample counts to the three panel titles
cluster_counts <- table(
  sample_cluster_ordered$cluster_label
)

cluster_panel_labels <- c(
  paste0(
    "T17HIGH (n = ",
    cluster_counts["T17HIGH"],
    ")"
  ),
  paste0(
    "T2HIGH (n = ",
    cluster_counts["T2HIGH"],
    ")"
  ),
  paste0(
    "T2LOW/T17LOW (n = ",
    cluster_counts["T2LOW/T17LOW"],
    ")"
  )
)

cluster_panel <- factor(
  as.character(sample_cluster_ordered$cluster_label),
  levels = cluster_order,
  labels = cluster_panel_labels
)


# ============================================================
# 7. Heatmap color scale
# ============================================================

expression_colors <- colorRamp2(
  c(-2, 0, 2),
  c(
    "#2166AC",
    "#FFFFFF",
    "#B2182B"
  )
)


# ============================================================
# 8. Column annotation
# ============================================================

top_annotation <- HeatmapAnnotation(
  Cluster = sample_cluster_ordered$cluster_label,
  
  col = list(
    Cluster = cluster_colors
  ),
  
  annotation_name_gp = gpar(
    fontsize = 13,
    fontface = "bold"
  ),
  
  annotation_legend_param = list(
    Cluster = list(
      title = "Expression cluster",
      title_gp = gpar(
        fontsize = 13,
        fontface = "bold"
      ),
      labels_gp = gpar(
        fontsize = 12
      )
    )
  ),
  
  simple_anno_size = unit(
    5,
    "mm"
  )
)


# ============================================================
# 9. Row annotation
# ============================================================

left_annotation <- rowAnnotation(
  Signature = gene_signature,
  
  col = list(
    Signature = gene_signature_colors
  ),
  
  annotation_name_gp = gpar(
    fontsize = 13,
    fontface = "bold"
  ),
  
  annotation_legend_param = list(
    Signature = list(
      title = "Gene signature",
      title_gp = gpar(
        fontsize = 13,
        fontface = "bold"
      ),
      labels_gp = gpar(
        fontsize = 12
      )
    )
  ),
  
  simple_anno_size = unit(
    6,
    "mm"
  )
)


# ============================================================
# 10. Function for generating the heatmap
# ============================================================

make_heatmap <- function(show_sample_ids = FALSE) {
  
  Heatmap(
    expr_z_ordered,
    
    name = "Expression",
    
    col = expression_colors,
    
    top_annotation = top_annotation,
    
    left_annotation = left_annotation,
    
    column_split = cluster_panel,
    
    row_split = gene_signature,
    
    cluster_columns = TRUE,
    
    cluster_column_slices = FALSE,
    
    cluster_rows = FALSE,
    
    show_row_names = TRUE,
    
    show_column_names = show_sample_ids,
    
    row_names_side = "right",
    
    row_names_gp = gpar(
      fontsize = 15,
      fontface = "bold"
    ),
    
    row_title_gp = gpar(
      fontsize = 14,
      fontface = "bold"
    ),
    
    column_title_gp = gpar(
      fontsize = 15,
      fontface = "bold"
    ),
    
    column_names_gp = gpar(
      fontsize = 4
    ),
    
    column_names_rot = 90,
    
    column_gap = unit(
      4,
      "mm"
    ),
    
    row_gap = unit(
      3,
      "mm"
    ),
    
    border = TRUE,
    
    rect_gp = gpar(
      col = NA
    ),
    
    use_raster = FALSE,
    
    
    heatmap_legend_param = list(
      title = "Relative expression\n(row Z-score)",
      
      title_gp = gpar(
        fontsize = 13,
        fontface = "bold"
      ),
      
      labels_gp = gpar(
        fontsize = 12
      ),
      
      at = c(
        -2,
        -1,
        0,
        1,
        2
      )
    ),
    
    column_title =
      "Eight-gene expression patterns across three K-means clusters"
  )
}


# ============================================================
# 11. Generate heatmap without sample IDs
#     Recommended for presentation and manuscript
# ============================================================

heatmap_no_id <- make_heatmap(
  show_sample_ids = FALSE
)

pdf(
  "heatmap_8gene_three_clusters_no_ID.pdf",
  width = 18,
  height = 8,
  onefile = FALSE
)

draw(
  heatmap_no_id,
  
  heatmap_legend_side = "right",
  
  annotation_legend_side = "right",
  
  merge_legends = TRUE,
  
  padding = unit(
    c(10, 10, 10, 10),
    "mm"
  )
)

dev.off()


png(
  "heatmap_8gene_three_clusters_no_ID.png",
  width = 5400,
  height = 2400,
  res = 300
)

draw(
  heatmap_no_id,
  
  heatmap_legend_side = "right",
  
  annotation_legend_side = "right",
  
  merge_legends = TRUE,
  
  padding = unit(
    c(10, 10, 10, 10),
    "mm"
  )
)

dev.off()


# ============================================================
# 12. Generate heatmap with sample IDs
#     Recommended for record keeping and GitHub
# ============================================================

heatmap_with_id <- make_heatmap(
  show_sample_ids = TRUE
)

pdf(
  "heatmap_8gene_three_clusters_with_ID.pdf",
  width = 36,
  height = 11,
  onefile = FALSE
)

draw(
  heatmap_with_id,
  
  heatmap_legend_side = "right",
  
  annotation_legend_side = "right",
  
  merge_legends = TRUE,
  
  padding = unit(
    c(10, 10, 15, 10),
    "mm"
  )
)

dev.off()


png(
  "heatmap_8gene_three_clusters_with_ID.png",
  width = 10800,
  height = 3300,
  res = 300
)

draw(
  heatmap_with_id,
  
  heatmap_legend_side = "right",
  
  annotation_legend_side = "right",
  
  merge_legends = TRUE,
  
  padding = unit(
    c(10, 10, 15, 10),
    "mm"
  )
)

dev.off()


# ============================================================
# 13. Generate one separate heatmap for each cluster
# ============================================================

for (current_cluster in cluster_order) {
  
  keep_samples <-
    sample_cluster_ordered$cluster_label == current_cluster
  
  cluster_matrix <- expr_z_ordered[
    ,
    keep_samples,
    drop = FALSE
  ]
  
  cluster_annotation <- HeatmapAnnotation(
    Cluster = factor(
      rep(
        current_cluster,
        ncol(cluster_matrix)
      ),
      levels = cluster_order
    ),
    
    col = list(
      Cluster = cluster_colors
    ),
    
    annotation_name_gp = gpar(
      fontsize = 13,
      fontface = "bold"
    ),
    
    annotation_legend_param = list(
      Cluster = list(
        title = "Expression cluster",
        
        title_gp = gpar(
          fontsize = 13,
          fontface = "bold"
        ),
        
        labels_gp = gpar(
          fontsize = 12
        )
      )
    ),
    
    simple_anno_size = unit(
      5,
      "mm"
    )
  )
  
  cluster_heatmap <- Heatmap(
    cluster_matrix,
    
    name = "Expression",
    
    col = expression_colors,
    
    top_annotation = cluster_annotation,
    
    left_annotation = left_annotation,
    
    row_split = gene_signature,
    
    cluster_columns = TRUE,
    
    cluster_rows = FALSE,
    
    show_column_names = FALSE,
    
    show_row_names = TRUE,
    
    row_names_side = "right",
    
    row_names_gp = gpar(
      fontsize = 15,
      fontface = "bold"
    ),
    
    row_title_gp = gpar(
      fontsize = 14,
      fontface = "bold"
    ),
    
    column_title = paste0(
      current_cluster,
      " cluster (n = ",
      ncol(cluster_matrix),
      ")"
    ),
    
    column_title_gp = gpar(
      fontsize = 16,
      fontface = "bold"
    ),
    
    row_gap = unit(
      3,
      "mm"
    ),
    
    border = TRUE,
    
    use_raster = FALSE,
    
    
    heatmap_legend_param = list(
      title = "Relative expression\n(row Z-score)",
      
      title_gp = gpar(
        fontsize = 13,
        fontface = "bold"
      ),
      
      labels_gp = gpar(
        fontsize = 12
      ),
      
      at = c(
        -2,
        -1,
        0,
        1,
        2
      )
    )
  )
  
  safe_cluster_name <- gsub(
    "/",
    "_",
    current_cluster
  )
  
  pdf(
    paste0(
      "heatmap_8gene_",
      safe_cluster_name,
      "_only.pdf"
    ),
    width = 10,
    height = 8,
    onefile = FALSE
  )
  
  draw(
    cluster_heatmap,
    
    heatmap_legend_side = "right",
    
    annotation_legend_side = "right",
    
    merge_legends = TRUE,
    
    padding = unit(
      c(10, 10, 10, 10),
      "mm"
    )
  )
  
  dev.off()
}


# ============================================================
# 14. Save final ordered sample information
# ============================================================

write.csv(
  sample_cluster_ordered,
  
  "heatmap_sample_cluster_assignments_final_order.csv",
  
  row.names = FALSE
)


# ============================================================
# 15. Completion message
# ============================================================

cat(
  "\nHeatmap generation completed successfully.\n",
  "\nFiles generated:\n",
  "- heatmap_8gene_three_clusters_no_ID.pdf\n",
  "- heatmap_8gene_three_clusters_no_ID.png\n",
  "- heatmap_8gene_three_clusters_with_ID.pdf\n",
  "- heatmap_8gene_three_clusters_with_ID.png\n",
  "- heatmap_8gene_T17HIGH_only.pdf\n",
  "- heatmap_8gene_T2HIGH_only.pdf\n",
  "- heatmap_8gene_T2LOW_T17LOW_only.pdf\n",
  "- heatmap_sample_cluster_assignments_final_order.csv\n"
)


