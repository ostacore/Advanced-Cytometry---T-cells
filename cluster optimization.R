# CLUSTER NUMBER OPTIMIZATION

library(ggplot2)
library(cluster)
library(FlowSOM)
library(dplyr)
library(tidyr)

# install.packages("mclust") # if needed
library(mclust)

# Output directory
out_cluster <- file.path(out, "cluster_selection")

dir.create(out_cluster,
           recursive = TRUE,
           showWarnings = FALSE)

# Function to display and save figures
save_cluster_figure <- function(p, name,
                                width = 10, height = 7) {
  print(p)
  
  ggsave(
    filename = file.path(out_cluster, paste0(name, ".png")),
    plot = p,
    width = width,
    height = height,
    dpi = 300
  )
}

# Verify clustering markers
stopifnot(length(all_markers) == 17)
stopifnot(all(all_markers %in% colnames(downsampled_data)))
stopifnot(!any(c("CD3", "CD4", "CD8") %in% all_markers))

# Expression matrix: 17 markers
x <- as.matrix(
  downsampled_data[, all_markers, drop = FALSE]
)

stopifnot(all(is.finite(x)))

# Inspect marker variability
apply(x, 2, sd)

# Cluster numbers to test
k_values <- 2:20

set.seed(123)

# Balanced subset for cluster optimization
# 100 cells per sample = approximately 4500 cells
opt_idx <- unlist(
  lapply(
    split(seq_len(nrow(x)), downsampled_data$sample),
    function(idx) sample(idx, min(100, length(idx)))
  ),
  use.names = FALSE
)

x_opt <- x[opt_idx, , drop = FALSE]

# Distance matrix for silhouette analysis
dist_opt <- dist(x_opt)

dim(x)
dim(x_opt)

# Store results
km_models <- vector("list", length(k_values))
names(km_models) <- as.character(k_values)

km_metrics <- data.frame(
  k = k_values,
  WSS = NA_real_,
  silhouette = NA_real_,
  CH_index = NA_real_,
  stability = NA_real_
)

# Test different numbers of clusters
for (i in seq_along(k_values)) {
  
  k <- k_values[i]
  
  message("Testing k-means: k = ", k)
  
  set.seed(123)
  
  km <- kmeans(
    x_opt,
    centers = k,
    nstart = 25,
    iter.max = 100
  )
  
  km_models[[as.character(k)]] <- km
  
  # Within-cluster sum of squares
  km_metrics$WSS[i] <- km$tot.withinss
  
  # Mean silhouette score
  sil <- silhouette(km$cluster, dist_opt)
  
  km_metrics$silhouette[i] <- mean(sil[, 3])
  
  # Calinski-Harabasz index
  km_metrics$CH_index[i] <-
    (km$betweenss / (k - 1)) /
    (km$tot.withinss / (nrow(x_opt) - k))
  
  # Stability across random seeds
  ari_scores <- sapply(1:5, function(s) {
    
    set.seed(s)
    
    km_repeat <- kmeans(
      x_opt,
      centers = k,
      nstart = 10,
      iter.max = 100
    )
    
    adjustedRandIndex(
      km$cluster,
      km_repeat$cluster
    )
  })
  
  km_metrics$stability[i] <- mean(ari_scores)
}

print(km_metrics)

write.csv(
  km_metrics,
  file.path(out_cluster, "kmeans_optimization.csv"),
  row.names = FALSE
)

saveRDS(
  km_models,
  file.path(out_cluster, "kmeans_candidate_models.rds")
)

p_elbow <- ggplot(km_metrics, aes(x = k, y = WSS)) +
  geom_line(color = "#2166AC", linewidth = 1) +
  geom_point(color = "#2166AC", size = 3) +
  scale_x_continuous(breaks = k_values) +
  labs(
    title = "K-means Cluster Optimization: Elbow Method",
    x = "Number of clusters",
    y = "Within-cluster sum of squares"
  ) +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank())

save_cluster_figure(p_elbow, "01_kmeans_elbow")

best_sil <- km_metrics$k[
  which.max(km_metrics$silhouette)
]

p_silhouette <- ggplot(
  km_metrics,
  aes(x = k, y = silhouette)
) +
  geom_line(color = "#2166AC", linewidth = 1) +
  geom_point(color = "#2166AC", size = 3) +
  geom_vline(
    xintercept = best_sil,
    linetype = "dashed",
    color = "red"
  ) +
  scale_x_continuous(breaks = k_values) +
  labs(
    title = "K-means Cluster Optimization: Silhouette Score",
    subtitle = paste("Maximum silhouette at k =", best_sil),
    x = "Number of clusters",
    y = "Mean silhouette score"
  ) +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank())

save_cluster_figure(p_silhouette, "02_kmeans_silhouette")

best_CH <- km_metrics$k[
  which.max(km_metrics$CH_index)
]

p_CH <- ggplot(
  km_metrics,
  aes(x = k, y = CH_index)
) +
  geom_line(color = "#2166AC", linewidth = 1) +
  geom_point(color = "#2166AC", size = 3) +
  geom_vline(
    xintercept = best_CH,
    linetype = "dashed",
    color = "red"
  ) +
  scale_x_continuous(breaks = k_values) +
  labs(
    title = "Calinski-Harabasz Index",
    subtitle = paste("Maximum index at k =", best_CH),
    x = "Number of clusters",
    y = "Calinski-Harabasz index"
  ) +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank())

save_cluster_figure(p_CH, "03_kmeans_CH_index")

p_stability <- ggplot(
  km_metrics,
  aes(x = k, y = stability)
) +
  geom_line(color = "#2166AC", linewidth = 1) +
  geom_point(color = "#2166AC", size = 3) +
  scale_x_continuous(breaks = k_values) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "K-means Clustering Stability",
    subtitle = "Agreement across five random seeds",
    x = "Number of clusters",
    y = "Mean adjusted Rand index"
  ) +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank())

save_cluster_figure(p_stability, "04_kmeans_stability")

# FLOWSOM CLUSTER OPTIMIZATION

library(FlowSOM)
library(cluster)

fsom_k_values <- c(5, 6, 8, 10, 12, 15, 20)

# Recreate expression matrix
x <- as.matrix(
  downsampled_data[, all_markers, drop = FALSE]
)

stopifnot(ncol(x) == 17)
stopifnot(all(is.finite(x)))

# Store candidate models
fsom_models <- vector("list", length(fsom_k_values))
names(fsom_models) <- as.character(fsom_k_values)

# Store optimization metrics
fsom_metrics <- data.frame(
  k = fsom_k_values,
  silhouette = NA_real_,
  min_abundance = NA_real_,
  max_abundance = NA_real_
)

for (i in seq_along(fsom_k_values)) {
  
  k <- fsom_k_values[i]
  
  message("Testing FlowSOM: k = ", k)
  
  set.seed(123)
  
  fsom_test <- tryCatch(
    
    FlowSOM::FlowSOM(
      input = x,
      transform = FALSE,
      scale = FALSE,
      xdim = 10,
      ydim = 10,
      nClus = k,
      seed = 123
    ),
    
    error = function(e) {
      message("FlowSOM failed for k = ", k,
              ": ", conditionMessage(e))
      return(NULL)
    }
  )
  
  # Skip unsuccessful models
  if (is.null(fsom_test)) next
  
  fsom_models[[as.character(k)]] <- fsom_test
  
  # Extract cluster assignments
  cl <- FlowSOM::GetMetaclusters(fsom_test)
  
  stopifnot(length(cl) == nrow(x))
  
  # Silhouette score
  cl_opt <- as.integer(factor(cl[opt_idx]))
  
  if (length(unique(cl_opt)) > 1) {
    
    sil <- cluster::silhouette(cl_opt, dist_opt)
    
    fsom_metrics$silhouette[i] <- mean(sil[, 3])
  }
  
  # Cluster abundance
  props <- prop.table(
    table(factor(cl, levels = seq_len(k)))
  ) * 100
  
  fsom_metrics$min_abundance[i] <- min(props)
  fsom_metrics$max_abundance[i] <- max(props)
  
  message("Completed k = ", k)
}

print(fsom_metrics)

# Keep successful resolutions only
selected_k <- fsom_k_values[
  !vapply(fsom_models, is.null, logical(1))
]

# Save results
write.csv(
  fsom_metrics,
  file.path(out_cluster, "flowsom_optimization.csv"),
  row.names = FALSE
)

saveRDS(
  fsom_models,
  file.path(out_cluster, "flowsom_candidate_models.rds")
)

best_fsom <- fsom_metrics$k[
  which.max(fsom_metrics$silhouette)
]

p_fsom_sil <- ggplot(
  fsom_metrics,
  aes(x = k, y = silhouette)
) +
  geom_line(color = "#2166AC", linewidth = 1) +
  geom_point(color = "#2166AC", size = 3) +
  geom_vline(
    xintercept = best_fsom,
    linetype = "dashed",
    color = "red"
  ) +
  scale_x_continuous(breaks = fsom_k_values) +
  labs(
    title = "FlowSOM Cluster Optimization",
    subtitle = paste("Maximum silhouette at k =", best_fsom),
    x = "Number of metaclusters",
    y = "Mean silhouette score"
  ) +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank())

save_cluster_figure(
  p_fsom_sil,
  "05_flowsom_silhouette"
)

fsom_size_long <- fsom_metrics %>%
  select(k, min_abundance, max_abundance) %>%
  pivot_longer(
    cols = -k,
    names_to = "metric",
    values_to = "abundance"
  )

p_size <- ggplot(
  fsom_size_long,
  aes(x = k, y = abundance, color = metric)
) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  scale_x_continuous(breaks = fsom_k_values) +
  scale_color_manual(
    values = c(
      "min_abundance" = "#2166AC",
      "max_abundance" = "#B2182B"
    ),
    labels = c(
      "Largest cluster",
      "Smallest cluster"
    )
  ) +
  labs(
    title = "FlowSOM Cluster Size Across Resolutions",
    x = "Number of metaclusters",
    y = "Percentage of CD4+ T cells",
    color = NULL
  ) +
  theme_bw(base_size = 14)

save_cluster_figure(
  p_size,
  "06_flowsom_cluster_sizes"
)

# FLOWSOM HEATMAP COMPARISON

selected_k <- c(5, 6, 8, 10, 12, 15, 20)

# Common reference for standardization
global_mean <- colMeans(x)
global_sd <- apply(x, 2, sd)

global_sd[global_sd == 0] <- 1

for (k in selected_k) {
  
  message("Generating heatmaps for k = ", k)
  
  cl <- GetMetaclusters(
    fsom_models[[as.character(k)]]
  )
  
  # Median expression per cluster
  med <- aggregate(
    as.data.frame(x),
    by = list(cluster = cl),
    FUN = median
  )
  
  mat <- as.matrix(med[, all_markers])
  
  rownames(mat) <- paste0("C", med$cluster)
  
  # Cluster abundance
  abundance <- prop.table(table(cl)) * 100
  
  cluster_labels <- paste0(
    "C", med$cluster,
    " (",
    round(abundance[as.character(med$cluster)], 1),
    "%)"
  )
  
  # Standardization relative to all cells
  mat_z <- sweep(mat, 2, global_mean, "-")
  mat_z <- sweep(mat_z, 2, global_sd, "/")
  
  # Prepare raw expression data
  raw_df <- as.data.frame(mat)
  raw_df$cluster <- cluster_labels
  
  raw_long <- raw_df %>%
    pivot_longer(
      cols = all_of(all_markers),
      names_to = "marker",
      values_to = "expression"
    )
  
  raw_long$marker <- factor(
    raw_long$marker,
    levels = all_markers
  )
  
  raw_long$cluster <- factor(
    raw_long$cluster,
    levels = rev(cluster_labels)
  )
  
  # Raw expression heatmap
  p_raw <- ggplot(
    raw_long,
    aes(x = marker, y = cluster, fill = expression)
  ) +
    geom_tile(color = "white") +
    scale_fill_viridis_c(option = "inferno") +
    labs(
      title = paste("FlowSOM:", k, "metaclusters"),
      subtitle = "Unscaled median arcsinh expression",
      x = NULL,
      y = "Cluster",
      fill = "Median"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      panel.grid = element_blank()
    )
  
  save_cluster_figure(
    p_raw,
    paste0("flowsom_k", k, "_heatmap_raw"),
    width = 12,
    height = 8
  )
  
  # Prepare standardized expression data
  z_df <- as.data.frame(mat_z)
  z_df$cluster <- cluster_labels
  
  z_long <- z_df %>%
    pivot_longer(
      cols = all_of(all_markers),
      names_to = "marker",
      values_to = "expression"
    )
  
  z_long$marker <- factor(
    z_long$marker,
    levels = all_markers
  )
  
  z_long$cluster <- factor(
    z_long$cluster,
    levels = rev(cluster_labels)
  )
  
  # Standardized heatmap
  p_z <- ggplot(
    z_long,
    aes(x = marker, y = cluster, fill = expression)
  ) +
    geom_tile(color = "white") +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-3, 3),
      oob = scales::squish
    ) +
    labs(
      title = paste("FlowSOM:", k, "metaclusters"),
      subtitle = "Standardized relative to all cells",
      x = NULL,
      y = "Cluster",
      fill = "Standardized\nexpression"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      ),
      panel.grid = element_blank()
    )
  
  save_cluster_figure(
    p_z,
    paste0("flowsom_k", k, "_heatmap_standardized"),
    width = 12,
    height = 8
  )
  
  # Save median expression values
  write.csv(
    med,
    file.path(
      out_cluster,
      paste0("flowsom_k", k, "_medians.csv")
    ),
    row.names = FALSE
  )
}

downsampled_data$tSNE_1 <- tsne_result$Y[, 1]
downsampled_data$tSNE_2 <- tsne_result$Y[, 2]

# Compare clustering resolutions on the same t-SNE

for (k in selected_k) {
  
  plot_data <- downsampled_data
  
  plot_data$cluster_test <- factor(
    GetMetaclusters(
      fsom_models[[as.character(k)]]
    )
  )
  
  p <- ggplot(
    plot_data,
    aes(
      x = tSNE_1,
      y = tSNE_2,
      color = cluster_test
    )
  ) +
    geom_point(size = 0.3, alpha = 0.7) +
    guides(
      color = guide_legend(
        override.aes = list(size = 3, alpha = 1)
      )
    ) +
    labs(
      title = paste("FlowSOM:", k, "metaclusters"),
      x = "t-SNE 1",
      y = "t-SNE 2",
      color = "Cluster"
    ) +
    theme_bw(base_size = 14) +
    theme(panel.grid = element_blank()) +
    coord_equal()
  
  save_cluster_figure(
    p,
    paste0("flowsom_k", k, "_tSNE")
  )
}