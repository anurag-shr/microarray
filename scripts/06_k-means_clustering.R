# 1. Prepare your expression matrix (rows = genes, columns = samples)
# Example simulated data: 1000 genes across 10 samples
set.seed(123)
exp_mat <- matrix(rnorm(10000, mean = 8, sd = 2), nrow = 1000, ncol = 10)
rownames(expr_matrix) <- paste0("Gene_", 1:1000)
colnames(expr_matrix) <- paste0("Sample_", 1:10)

# 2. Filter low-variance genes (recommended for microarray data)
# Keeps top 50% most variable genes to reduce noise
gene_vars <- apply(expr_matrix, 1, var)
expr_filtered <- expr_matrix[gene_vars > quantile(gene_vars, 0.50), ]

# 3. Scale rows (Z-score transformation)
# Essential so genes are grouped by expression pattern/shape, not absolute intensity
expr_scaled <- t(scale(t(expr_filtered)))

# Remove any rows that became NA (e.g., if a gene had zero variance)
expr_scaled <- na.omit(expr_scaled)

# 4. Run K-means clustering
set.seed(123) # Ensures reproducible cluster assignments
k <- 4        # Number of desired gene clusters
km_res <- kmeans(expr_scaled, centers = k, nstart = 25, iter.max = 100)

# 5. Extract gene cluster assignments
gene_clusters <- data.frame(
  Gene = names(km_res$cluster),
  Cluster = km_res$cluster
)
head(gene_clusters)
table(gene_clusters$Cluster) # Number of genes per cluster

#------------------------Option A: Visualize clusters using a heatmap--------------------------------------------
library(pheatmap)

# Order genes by their assigned cluster
ordered_genes <- names(sort(km_res$cluster))
mat_ordered <- expr_scaled[ordered_genes, ]

# Create row annotation bar for clusters
annotation_row <- data.frame(Cluster = factor(sort(km_res$cluster)))
rownames(annotation_row) <- ordered_genes

pheatmap(
  mat_ordered,
  cluster_rows = FALSE, # Keep rows strictly grouped by k-means cluster
  cluster_cols = TRUE,  # Cluster samples
  show_rownames = FALSE,
  annotation_row = annotation_row,
  main = "K-means Clustering of Microarray Genes"
)


#----------------------Option B: Choosing the optimal number of clusters using the Elbow Method-------------------
wss <- sapply(1:10, function(k) {
  kmeans(expr_scaled, centers = k, nstart = 10)$tot.withinss
})

plot(1:10, wss, type = "b", pch = 19,
     xlab = "Number of Clusters (k)",
     ylab = "Total Within-Cluster Sum of Squares")


