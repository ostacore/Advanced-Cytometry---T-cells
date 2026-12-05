# Optional installation (disabled in original Quarto file)
# options(repos = c(
#   BioCsoft = "https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.20/bioc",
#   BioCann  = "https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.20/data/annotation",
#   CRAN     = "https://cloud.r-project.org"
# ))

# install.packages(c("Rtsne", "uwot", "ggplot2", "devtools", "RcppParallel"), type = "binary")
# install.packages(c("cytolib", "flowCore", "FlowSOM"), type = "binary")
# devtools::install_github("tchitchek-lab/CellVizR", upgrade = "never")

library(flowCore)
library(Rtsne)
library(ggplot2)

getwd()

# Output directory
out <- "03_results/05_Corentin"

dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Display and save every figure as a separate PNG
save_figure <- function(p, name, width = 12, height = 8) {
  print(p)
  ggplot2::ggsave(filename = file.path(out, paste0(name, ".png")),
                  plot = p, width = width, height = height, dpi = 300)
  invisible(p)
}


# List fcs files in data
fcs_files <- list.files(
  path = "02_data/T-cells_CD4p",
  pattern = "\\.fcs$",
  full.names = TRUE,
  ignore.case = TRUE
)

# Create a flowSet object
flow_set <- read.flowSet(fcs_files)

# Number of fcs files (9 timepoints for 5 macaques)
length(flow_set)

# Checking sample names and signification
sampleNames(flow_set)
# BPD19 : Before Prime Day (baseline)
# PPDXY : Post Prime Day (3-57 Days)
# PBDZW : Post Boost Day (3-28 Days)
# 5 Individuals : BB078, BB231, BC641, BD619, and BD620
# _CD4 : Files are pre-gated on CD4+ T-cells 

# Checking nrow by sample
fsApply(flow_set, nrow)
# Variation from 15k cells to 80k cells --> Need to normalise counts  : use proportions % ?
# Total of 2 million cells --> Need to downsample ? Use stratified downsampling to have equal number of cells per file

# Check column names (metal isotopes)
colnames(flow_set)
# 36 channels (time + markers)

# Check marker names (antibodies attached to metal isotopes - markers)
markernames(flow_set)
# 35 markers

# Check quantiles for fcs 1 (Baseline)
round(apply(exprs(flow_set[[1]]), 2, quantile, probs = c(0, 0.05, 0.5, 0.95, 1)), 2)

# Isolate technical channels from biological markers
tech_channels <- c("Time", "Cell_length", "(Rh103)Di", "(Ce140)Di", "(Ir191)Di", "(Ir193)Di")
bio_channels  <- setdiff(colnames(flow_set), tech_channels)

# Create arcsinh transformation object
transformation <- arcsinhTransform()

# Create transformation list mapping markers to their transformation
transform_list <- transformList(from = bio_channels, tfun = transformation)

# Apply transformation to flowSet data
transformed_flowset <- transform_list %on% flow_set

# Create empty list with 45 pre-allocated slots 
data_list <- vector("list", length(transformed_flowset))

for (i in 1:length(transformed_flowset)) {
  # Extract file name for sample i
  sample_name <- basename(fcs_files)[i] 
  
  # Remove extension ".fcs" from sample name
  sample_name <- gsub("\\.fcs$", "", sample_name) 
  
  # Extract data from flowSet for current sample (i)
  sample_data <- data.frame(exprs(transformed_flowset[[i]]))
  
  # Add sample name to data frame
  sample_data$sample <- sample_name
  
  # Add sample data frame to list
  data_list[[i]] <- sample_data
}

# Combine data frames in list
data <- do.call(rbind, data_list)

# Delete data list
rm(data_list)

# Retrieve 35 marker names
markers <- markernames(transformed_flowset)

# Assemble 37 column names : "Time" + 35 marker names + "sample"
colnames(data) <- make.unique(c("Time", markers, "sample")) # make.unique used because two isotopes were mapped to "Cells"

# Dimensions of the assembled data frame
dim(data)

# Verify columns names
colnames(data)

# Isolate technical columns
tech_cols <- c("Cell_length", "Dead", "Beads", "Cells", "Cells.1")

# Applies, for each technical column, quantile function for 5 distribution cutoffs across all 2.14 million cells
round(apply(data[, tech_cols], 2, quantile, probs = c(0, 0.01, 0.5, 0.75, 0.99, 1)), 2)

# Check for correlation of DNA intercalator columns (1 and 2)
cor(data$Cells, data$Cells.1)

# Isolate columns of interest
lineage_cols <- c("CD3", "CD4", "CD8")

# Check quantiles
round(apply(data[, lineage_cols], 2, quantile, probs = c(0, 0.01, 0.5, 0.99, 1)), 2)

# Set seed for "random" sampling
set.seed(123)

# Down samples to 30k cells for visualisation
sub_idx <- sample(nrow(data), 30000)


save_figure(
ggplot(data[sub_idx, ], aes(x = CD4, y = CD8)) +
  geom_bin2d(bins = 80) +
  xlim(0, 7.8) +
  ylim(-1, 7.8) +
  labs(title = "CD4+ T-Cell Lineage Purity (30k Subsampled Cells)",
       x = "CD4 (arcsinh)", y = "CD8 (arcsinh)") +
  theme_bw(),
  "01_lineage_purity"
)

# Drop 6 technical columns from data
data_clean <- data[, !(colnames(data) %in% c("Time", tech_cols))]

# Split sample name for timepoint and animal id columns creation
sample_parts <- do.call(rbind, strsplit(data_clean$sample, "_"))
data_clean$timepoint <- sample_parts[, 1]
data_clean$animal_id <- sample_parts[, 2]


set.seed(123)

# Choice of 1000 cells per sample
n_per_sample <- 1000

# Partition row indices into 45 separate lists, run sampling function on each file
idx_list <- lapply(split(seq_len(nrow(data_clean)), data_clean$sample), function(idx) {
  sample(idx, min(length(idx), n_per_sample))
})

# Create balanced anlysis downsampled data frame
downsampled_data <- data_clean[unlist(idx_list), ]

# Avoid alphabetical sorting of timepoint
timepoint_order <- c("BPD19", "PPD03", "PPD08", "PPD14", "PPD57",
                     "PBD03", "PBD08", "PBD14", "PBD28")

downsampled_data$timepoint <- factor(downsampled_data$timepoint, levels = timepoint_order)

# Add phase column
downsampled_data$phase <- factor(
  sub("[0-9]+$", "", downsampled_data$timepoint),
  levels = c("BPD", "PPD", "PBD"),
  labels = c("Baseline", "Prime", "Boost")
)

# Reset row indices
rownames(downsampled_data) <- NULL

# Check dimensions, head and cell counts for each timepoint/animal
dim(downsampled_data)
head(downsampled_data)
table(downsampled_data$timepoint, downsampled_data$animal_id)

# Trusted markers (CD3, CD4, CD8 excluded from analysis: flat after CD4+ pre-gating)
lineage_markers <- c("CD3", "CD4", "CD8")
activ_markers <- c("CD69", "CD154", "CD278", "HLADR")
costim_markers <- c("CD28", "CD27")
cytotox_markers <- c("GranzymeB", "Perforin")
prolif_markers <- c("Ki67", "Bcl2")
cytok_markers <- c("IFNg", "TNFa", "IL2", "IL4", "IL10", "IL17", "MIP1b")
all_markers <- c(activ_markers, costim_markers, cytotox_markers, prolif_markers, cytok_markers)
lin_cos_markers <- c(lineage_markers, costim_markers)
func_markers <- c(activ_markers, cytotox_markers, prolif_markers, cytok_markers)

length(all_markers)

library(Rtsne)

# Trusted markers only (CD8, metadata and untrusted markers excluded)
tsne_input <- downsampled_data[, all_markers]

set.seed(123)

# t-SNE Run, adapt parameter if needed
tsne_result <- Rtsne(
  tsne_input,
  dims = 2,
  perplexity = 30,
  pca = FALSE,
  check_duplicates = FALSE,
  verbose = TRUE,
  num_threads = 0
)

# Store t-SNE coordinates for visualisation
downsampled_data$tSNE_1 <- tsne_result$Y[, 1]
downsampled_data$tSNE_2 <- tsne_result$Y[, 2]

set.seed(123)
p_all <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2, color = phase)) +
  geom_point(size = 0.3, alpha = 0.4) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Global CD4+ T-Cell Landscape by Vaccination Phase") +
  theme_bw()

save_figure(
p_all,
  "02_tSNE_phase"
)

p_all_animal <- ggplot(downsampled_data[sample(nrow(downsampled_data)), ],
                aes(x = tSNE_1, y = tSNE_2, color = animal_id)) +
  geom_point(size = 0.3, alpha = 0.4) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Global CD4+ T-Cell Landscape by Animal id") +
  theme_bw()

p_animal <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2, color = animal_id)) +
  geom_point(size = 0.3, alpha = 0.4) +
  facet_wrap(~ animal_id, nrow = 1) +
  guides(color = "none") +
  labs(title = "t-SNE Distribution Across Individual Macaques") +
  theme_bw()

p_animal_dens <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(size = 0.1, alpha = 0.08, color = "grey45") +
  stat_density_2d(
    aes(fill = after_stat(nlevel)),
    geom = "polygon",
    contour_var = "ndensity",
    bins = 12,
    alpha = 0.85
  ) +
  scale_fill_viridis_c(option = "turbo") +
  facet_wrap(~ animal_id, nrow = 1) +
  labs(title = "Density Distribution Across Individual Macaques", fill = "Rel. density") +
  theme_bw()

save_figure(
p_all_animal,
  "03_tSNE_animal"
)
save_figure(
p_animal,
  "04_tSNE_animal_facets"
)
save_figure(
p_animal_dens,
  "05_tSNE_animal_density"
)

p_time <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2, color = phase)) +
  geom_point(size = 0.3, alpha = 0.4) +
  facet_wrap(~ timepoint, nrow = 2) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(title = "Longitudinal Kinetics Across Baseline, Prime, and Boost") +
  theme_bw()

p_time_dens <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(size = 0.1, alpha = 0.08, color = "grey45") +
  stat_density_2d(
    aes(fill = after_stat(nlevel)),
    geom = "polygon",
    contour_var = "ndensity",
    bins = 12,
    alpha = 0.85
  ) +
  scale_fill_viridis_c(option = "turbo") +
  facet_wrap(~ timepoint, nrow = 2) +
  labs(title = "Longitudinal Density Kinetics Across Timepoints", fill = "Rel. density") +
  theme_bw()

save_figure(
p_time,
  "06_tSNE_timepoint"
)
save_figure(
p_time_dens,
  "07_tSNE_timepoint_density"
)

# Plot function for markers visualisation
plot_tsne_markers <- function(df, markers, title, ncol = 5) {
  markers <- intersect(markers, colnames(df))
  long_df <- do.call(rbind, lapply(markers, function(m) {
    vals <- df[[m]]
    q <- quantile(vals, probs = c(0.01, 0.99), na.rm = TRUE)
    
    # Normalize each marker to [0,1] and plot brightest cells on top
    scaled <- pmin(pmax((vals - q[1]) / (q[2] - q[1]), 0), 1)
    ord <- order(scaled)
    data.frame(tSNE_1 = df$tSNE_1[ord], tSNE_2 = df$tSNE_2[ord], marker = m, expr = scaled[ord])
  }))
  long_df$marker <- factor(long_df$marker, levels = markers)

  ggplot(long_df, aes(x = tSNE_1, y = tSNE_2, color = expr)) +
    geom_point(size = 0.2, alpha = 0.6) +
    scale_color_viridis_c(option = "inferno") +
    facet_wrap(~ marker, ncol = ncol) +
    labs(title = title, color = "Scaled\nexpr.") +
    theme_bw()
}

# Plot thematic marker panels
save_figure(
plot_tsne_markers(downsampled_data, lineage_markers, "Lineage & Costimulation Markers", ncol = 5),
  "08_tSNE_lineage_markers"
)
save_figure(
plot_tsne_markers(downsampled_data, func_markers, "Activation, Cytokine, Cytotoxicity & Survival Markers", ncol = 5),
  "09_tSNE_functional_markers"
)

# Plot per-animal and cohort median expression trajectories across timepoints
plot_marker_kinetics <- function(df, markers, title, ncol = 5) {
  markers <- intersect(markers, colnames(df))
  long_df <- do.call(rbind, lapply(markers, function(m) {
    agg <- aggregate(df[[m]], by = list(timepoint = df$timepoint, animal_id = df$animal_id), FUN = median)
    colnames(agg)[3] <- "expr"
    agg$marker <- m
    agg
  }))
  long_df$marker <- factor(long_df$marker, levels = markers)
  long_df$tp_num <- as.numeric(long_df$timepoint)

  ggplot(long_df, aes(x = timepoint, y = expr, group = animal_id, color = tp_num)) +
    geom_line(alpha = 0.45, linewidth = 0.5) +
    geom_point(size = 1.2, alpha = 0.7) +
    stat_summary(aes(group = 1), fun = median, geom = "line", color = "black", linewidth = 0.9) +
    scale_color_viridis_c(option = "plasma", breaks = 1:9, labels = levels(df$timepoint)) +
    facet_wrap(~ marker, scales = "free_y", ncol = ncol) +
    labs(title = title, x = NULL, y = "Median arcsinh expr.", color = "Timepoint") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
}

save_figure(
plot_marker_kinetics(downsampled_data, lin_cos_markers, "Lineage & Costimulation Kinetics Across Timepoints"),
  "10_lineage_kinetics"
)
save_figure(
plot_marker_kinetics(downsampled_data, all_markers, "Activation & Functional Kinetics Across Timepoints"),
  "11_functional_kinetics"
)

set.seed(123)
# Cluster 2D t-SNE coordinates into spatial neighborhoods
x = as.matrix(downsampled_data[, all_markers])
kmeans_result = kmeans(
  x,
  centers = 7, # cluster number
  nstart = 25,
  iter.max = 100
)
downsampled_data$cluster = factor(kmeans_result$cluster)

library(ggplot2)

save_figure(
ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2, color = cluster)) +
  geom_point(size = 0.2) +
  xlab("tSNE-1") +
  ylab("tSNE-2") +
  theme_bw() +
  theme(
    aspect.ratio = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ),
  "12_kmeans_tSNE"
)

# Longitudinal t-SNE colored by k-means cluster

p_time_kmeans <- ggplot(
  downsampled_data,
  aes(x = tSNE_1, y = tSNE_2, color = cluster)
) +
  geom_point(size = 0.3, alpha = 0.6) +
  facet_wrap(~ timepoint, nrow = 3) +
  guides(color = guide_legend(
    override.aes = list(size = 3, alpha = 1)
  )) +
  labs(
    title = "Longitudinal Kinetics of k-means Clusters",
    x = "tSNE-1",
    y = "tSNE-2",
    color = "Cluster"
  ) +
  theme_bw() +
  theme(
    aspect.ratio = 1,
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold")
  )

save_figure(
  p_time_kmeans,
  "12b_kmeans_tSNE_timepoints",
  width = 14,
  height = 12
)

# Compute cluster proportions (%) per sample (animal_id x timepoint)
prop_df <- as.data.frame(prop.table(table(downsampled_data$animal_id,
                                          downsampled_data$timepoint,
                                          downsampled_data$cluster), margin = c(1, 2)))
colnames(prop_df) <- c("animal_id", "timepoint", "cluster", "prop")
prop_df$cluster <- factor(prop_df$cluster, levels = as.character(seq_len(max(as.numeric(downsampled_data$cluster)))))
prop_df$timepoint <- factor(prop_df$timepoint, levels = levels(downsampled_data$timepoint))

# Mean cluster proportion (%) across the 5 macaques per timepoint
mean_prop <- aggregate(prop * 100 ~ cluster + timepoint, data = prop_df, FUN = mean)
colnames(mean_prop)[3] <- "pct"

save_figure(
ggplot(mean_prop, aes(x = timepoint, y = cluster, fill = pct)) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(option = "magma") +
  labs(title = "Mean Cluster Abundance (% of CD4+ T Cells) Across Timepoints",
       x = NULL, y = "k-means cluster", fill = "Mean %") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)),
  "13_kmeans_abundance"
)

# Keep only rows with a valid cluster assignment
df_clean <- downsampled_data[!is.na(downsampled_data$cluster), , drop = FALSE]
cluster_lvls <- as.character(sort(unique(as.numeric(as.character(df_clean$cluster)))))
df_clean$cluster <- factor(as.character(df_clean$cluster), levels = cluster_lvls)

# Compute median marker expression per cluster
cluster_med <- aggregate(
  df_clean[, all_markers, drop = FALSE],
  by = list(cluster = df_clean$cluster),
  FUN = median,
  na.rm = TRUE
)

mat <- as.matrix(cluster_med[, -1, drop = FALSE])
rownames(mat) <- as.character(cluster_med$cluster)

# Scale each marker across clusters to [0, 1]
mat_scaled <- apply(mat, 2, function(col) {
  rng <- max(col, na.rm = TRUE) - min(col, na.rm = TRUE)
  if (is.na(rng) || rng == 0) rep(0, length(col)) else (col - min(col, na.rm = TRUE)) / rng
})
if (is.null(dim(mat_scaled))) {
  mat_scaled <- matrix(mat_scaled, nrow = nrow(mat), dimnames = list(rownames(mat), colnames(mat)))
}

hm_df <- do.call(rbind, lapply(colnames(mat_scaled), function(m) {
  data.frame(
    cluster = factor(rownames(mat_scaled), levels = cluster_lvls),
    marker = factor(m, levels = all_markers),
    scaled_med = mat_scaled[, m]
  )
}))

save_figure(
ggplot(hm_df, aes(x = marker, y = cluster, fill = scaled_med)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_viridis_c(option = "inferno") +
  labs(
    title = "Median Marker Expression Across k-means Clusters",
    subtitle = "Scaled [0, 1] per marker across clusters",
    x = NULL,
    y = "Cluster",
    fill = "Scaled\nmedian"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    panel.grid = element_blank()
  ),
  "14_kmeans_marker_heatmap"
)

library(FlowSOM)
library(ggplot2)

set.seed(123)
fsom <- FlowSOM(
  input = as.matrix(downsampled_data[, all_markers, drop = FALSE]),
  transform = FALSE,
  scale = FALSE,
  xdim = 10,
  ydim = 10,
  nClus = 8, # cluster number
  seed = 123
)

meta_clus <- GetMetaclusters(fsom)
downsampled_data$fsom_cluster <- factor(
  meta_clus,
  levels = as.character(sort(unique(meta_clus)))
)

save_figure(
ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2, color = fsom_cluster)) +
  geom_point(size = 0.2) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 3))) +
  xlab("tSNE-1") +
  ylab("tSNE-2") +
  theme_bw() +
  theme(
    aspect.ratio = 1,
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ),
  "15_flowsom_tSNE"
)

# Longitudinal t-SNE colored by FlowSOM cluster
p_time_fsom <- ggplot(
  downsampled_data,
  aes(x = tSNE_1, y = tSNE_2, color = fsom_cluster)
) +
  geom_point(size = 0.3, alpha = 0.6) +
  facet_wrap(~ timepoint, nrow = 3) +
  guides(color = guide_legend(
    ncol = 2,
    override.aes = list(size = 3, alpha = 1)
  )) +
  labs(
    title = "Longitudinal Kinetics of FlowSOM Clusters",
    x = "tSNE-1",
    y = "tSNE-2",
    color = "FlowSOM cluster"
  ) +
  theme_bw() +
  theme(
    aspect.ratio = 1,
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold")
  )

save_figure(
  p_time_fsom,
  "15b_flowsom_tSNE_timepoints",
  width = 14,
  height = 12
)

library(ggplot2)

df_bar <- downsampled_data[!is.na(downsampled_data$fsom_cluster), , drop = FALSE]
df_bar$fsom_cluster <- factor(
  as.character(df_bar$fsom_cluster),
  levels = as.character(sort(unique(as.numeric(as.character(df_bar$fsom_cluster)))))
)
df_bar$timepoint <- factor(df_bar$timepoint, levels = timepoint_order)

save_figure(
ggplot(df_bar, aes(x = timepoint, fill = fsom_cluster)) +
  geom_bar(position = "fill", color = "white", linewidth = 0.25) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title = "FlowSOM Cluster Distribution Across Timepoints",
    subtitle = "Relative share of cells per cluster at each timepoint",
    x = NULL,
    y = "Share of cells (%)",
    fill = "FlowSOM\ncluster"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    panel.grid.minor = element_blank()
  ),
  "16_flowsom_stacked_abundance"
)

# Compute FlowSOM cluster proportions (%) per sample (animal_id x timepoint)
fsom_prop_df <- as.data.frame(prop.table(
  table(downsampled_data$animal_id, downsampled_data$timepoint, downsampled_data$fsom_cluster),
  margin = c(1, 2)
))
colnames(fsom_prop_df) <- c("animal_id", "timepoint", "fsom_cluster", "prop")

fsom_prop_df$fsom_cluster <- factor(
  fsom_prop_df$fsom_cluster,
  levels = levels(downsampled_data$fsom_cluster)
)
fsom_prop_df$timepoint <- factor(
  fsom_prop_df$timepoint,
  levels = levels(downsampled_data$timepoint)
)

# Average across the 5 macaques per timepoint
fsom_mean_prop <- aggregate(prop * 100 ~ fsom_cluster + timepoint, data = fsom_prop_df, FUN = mean)
colnames(fsom_mean_prop)[3] <- "pct"

save_figure(
ggplot(fsom_mean_prop, aes(x = timepoint, y = fsom_cluster, fill = pct)) +
  geom_tile(color = "grey85", linewidth = 0.3) +
  scale_fill_gradientn(
    colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"),
    limits = c(0, 100),
    name = "Mean %"
  ) +
  labs(
    title = "Mean FlowSOM Cluster Abundance (% of CD4+ T Cells)",
    x = NULL,
    y = "FlowSOM cluster"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)),
  "17_flowsom_abundance"
)

# Mean abundance kinetics of all FlowSOM clusters

p_fsom_kinetics <- ggplot(
  fsom_mean_prop,
  aes(
    x = timepoint,
    y = pct,
    color = fsom_cluster,
    group = fsom_cluster
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  labs(
    title = "Longitudinal Abundance of FlowSOM Clusters",
    subtitle = "Mean abundance across the five macaques",
    x = NULL,
    y = "% of CD4+ T cells",
    color = "FlowSOM cluster"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank()
  )

save_figure(
  p_fsom_kinetics,
  "17b_flowsom_abundance_kinetics",
  width = 12,
  height = 7
)

# Individual abundance kinetics for each FlowSOM cluster

p_fsom_kinetics_facet <- ggplot(
  fsom_mean_prop,
  aes(
    x = timepoint,
    y = pct,
    color = fsom_cluster,
    group = fsom_cluster
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ fsom_cluster,
    scales = "free_y",
    ncol = 4,
    labeller = label_both
  ) +
  labs(
    title = "Population-Specific Abundance Kinetics",
    subtitle = "Mean abundance across the five macaques",
    x = NULL,
    y = "% of CD4+ T cells"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 45, hjust = 1, size = 8
    ),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

save_figure(
  p_fsom_kinetics_facet,
  "17c_flowsom_abundance_kinetics_faceted",
  width = 16,
  height = 10
)

# Individual macaque kinetics for each FlowSOM cluster

fsom_individual_prop <- downsampled_data %>%
  dplyr::filter(!is.na(fsom_cluster)) %>%
  dplyr::count(animal_id, timepoint, fsom_cluster,
               name = "n_cells") %>%
  tidyr::complete(
    tidyr::nesting(animal_id, timepoint),
    fsom_cluster,
    fill = list(n_cells = 0)
  ) %>%
  dplyr::group_by(animal_id, timepoint) %>%
  dplyr::mutate(
    pct = 100 * n_cells / sum(n_cells)
  ) %>%
  dplyr::ungroup()

# Plot individual kinetics

p_individual_kinetics <- ggplot(
  fsom_individual_prop,
  aes(
    x = timepoint,
    y = pct,
    group = animal_id,
    color = animal_id
  )
) +
  geom_line(linewidth = 0.7, alpha = 0.7) +
  geom_point(size = 2) +
  stat_summary(
    aes(group = 1),
    fun = mean,
    geom = "line",
    color = "black",
    linewidth = 1.3
  ) +
  facet_wrap(
    ~ fsom_cluster,
    scales = "free_y",
    ncol = 4,
    labeller = label_both
  ) +
  labs(
    title = "Individual FlowSOM Cluster Kinetics",
    subtitle = "Black line: mean across macaques",
    x = NULL,
    y = "% of analysed CD4+ cells",
    color = "Macaque"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 45, hjust = 1, size = 8
    ),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold")
  )

print(p_individual_kinetics)

save_figure(
  p_individual_kinetics,
  "17d_flowsom_individual_kinetics",
  width = 16,
  height = 10
)

# Save individual abundance data

write.csv(
  fsom_individual_prop,
  file.path(out, "flowsom_individual_proportions.csv"),
  row.names = FALSE
)

base_pct <- fsom_mean_prop$pct[match(fsom_mean_prop$fsom_cluster, fsom_mean_prop$fsom_cluster) &
                                fsom_mean_prop$timepoint == "BPD19"]
bpd19_map <- setNames(
  fsom_mean_prop$pct[fsom_mean_prop$timepoint == "BPD19"],
  fsom_mean_prop$fsom_cluster[fsom_mean_prop$timepoint == "BPD19"]
)
fsom_mean_prop$delta_pct <- fsom_mean_prop$pct - bpd19_map[as.character(fsom_mean_prop$fsom_cluster)]

save_figure(
ggplot(fsom_mean_prop, aes(x = timepoint, y = fsom_cluster, fill = delta_pct)) +
  geom_tile(color = "grey85", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
    midpoint = 0, name = "Δ vs. BPD19\n(pct pts)"
  ) +
  labs(
    title = "Absolute Abundance Shift vs. Baseline (BPD19)",
    x = NULL,
    y = "FlowSOM cluster"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)),
  "18_flowsom_baseline_shift"
)

# Compute median arcsinh expression per FlowSOM cluster
fsom_med <- aggregate(
  downsampled_data[, all_markers, drop = FALSE],
  by = list(fsom_cluster = downsampled_data$fsom_cluster),
  FUN = median,
  na.rm = TRUE
)

mat_fsom <- as.matrix(fsom_med[, -1, drop = FALSE])
rownames(mat_fsom) <- as.character(fsom_med$fsom_cluster)

fsom_hm_df <- do.call(rbind, lapply(colnames(mat_fsom), function(m) {
  data.frame(
    fsom_cluster = factor(rownames(mat_fsom), levels = levels(downsampled_data$fsom_cluster)),
    marker = factor(m, levels = all_markers),
    med_expr = mat_fsom[, m]
  )
}))

save_figure(
ggplot(fsom_hm_df, aes(x = marker, y = fsom_cluster, fill = med_expr)) +
  geom_tile(color = "grey85", linewidth = 0.3) +
  scale_fill_gradientn(
    colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"),
    name = "Median\narcsinh"
  ) +
  labs(
    title = "Median Marker Expression Across FlowSOM Clusters",
    subtitle = "Unscaled arcsinh medians (light = low/background, dark = higher)",
    x = NULL,
    y = "FlowSOM cluster"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    panel.grid = element_blank()
  ),
  "19_flowsom_marker_heatmap"
)

library(ggplot2)

# Proportions (%) par animal_id x timepoint x fsom_cluster
animal_prop_df <- as.data.frame(prop.table(
  table(
    downsampled_data$animal_id,
    downsampled_data$timepoint,
    downsampled_data$fsom_cluster
  ),
  margin = c(1, 2)
))
colnames(animal_prop_df) <- c("animal_id", "timepoint", "fsom_cluster", "prop")

animal_prop_df$pct <- animal_prop_df$prop * 100
animal_prop_df$fsom_cluster <- factor(
  animal_prop_df$fsom_cluster,
  levels = levels(downsampled_data$fsom_cluster)
)
animal_prop_df$timepoint <- factor(
  animal_prop_df$timepoint,
  levels = levels(downsampled_data$timepoint)
)

save_figure(
ggplot(animal_prop_df, aes(x = timepoint, y = fsom_cluster, fill = pct)) +
  geom_tile(color = "grey85", linewidth = 0.25) +
  facet_wrap(~ animal_id, ncol = 3) +
  scale_fill_gradientn(
    colours = c("#F7FBFF", "#9ECAE1", "#2171B5", "#08306B"),
    limits = c(0, 100),
    name = "% CD4+"
  ) +
  labs(
    title = "FlowSOM Cluster Abundance (% of CD4+ T Cells) by Macaque",
    x = NULL,
    y = "FlowSOM cluster"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 6.5),
    axis.text.y = element_text(size = 7),
    strip.text = element_text(size = 8.5),
    panel.grid = element_blank()
  ),
  "20_flowsom_abundance_by_animal"
)

# ============================================================
# Detailed analysis of the FlowSOM cluster of interest
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# ------------------------------------------------------------
# 1. Select cluster of interest
# ------------------------------------------------------------

target_cluster <- "1"

lab_tgt <- paste0("Cluster ", target_cluster)

cluster_ids <- sort(unique(
  as.numeric(as.character(downsampled_data$fsom_cluster))
))

cluster_ids <- as.character(cluster_ids)

stopifnot(target_cluster %in% cluster_ids)

reference_clusters <- setdiff(cluster_ids, target_cluster)

print(reference_clusters)

# Create dedicated output folder
cluster_out <- file.path(
  out, paste0("Cluster_", target_cluster, "_analysis")
)

dir.create(cluster_out, recursive = TRUE, showWarnings = FALSE)

# Function to display and save figures
save_cluster_figure <- function(p, name,
                                width = 12, height = 8) {
  print(p)
  
  ggsave(
    filename = file.path(cluster_out, paste0(name, ".png")),
    plot = p,
    width = width,
    height = height,
    dpi = 300
  )
}

# Remove cells without cluster assignment
df <- downsampled_data %>%
  dplyr::filter(!is.na(fsom_cluster)) %>%
  dplyr::mutate(fsom_cluster = as.character(fsom_cluster))

# Extract cells belonging to the target cluster
target_cells <- df %>%
  dplyr::filter(fsom_cluster == target_cluster)

# ------------------------------------------------------------
# 2. Highlight target cluster on t-SNE
# ------------------------------------------------------------

p <- ggplot() +
  geom_point(
    data = df %>% dplyr::filter(fsom_cluster != target_cluster),
    aes(x = tSNE_1, y = tSNE_2),
    color = "grey85",
    size = 0.25,
    alpha = 0.6
  ) +
  geom_point(
    data = target_cells,
    aes(x = tSNE_1, y = tSNE_2),
    color = "#08306B",
    size = 0.45,
    alpha = 0.85
  ) +
  labs(
    title = paste("FlowSOM", lab_tgt),
    x = "tSNE-1",
    y = "tSNE-2"
  ) +
  theme_bw() +
  theme(
    aspect.ratio = 1,
    panel.grid = element_blank()
  )

save_cluster_figure(p, "01_target_cluster_tSNE")

# ------------------------------------------------------------
# 3. Target cluster abundance
# ------------------------------------------------------------

# Total number of cells
nrow(target_cells)

# Percentage of all analysed cells
100 * nrow(target_cells) / nrow(df)

# Counts per timepoint
table(target_cells$timepoint)

# Counts per macaque
table(target_cells$animal_id)

# Abundance per animal and timepoint
target_abundance <- df %>%
  group_by(animal_id, timepoint) %>%
  summarise(
    total_cells = n(),
    target_count = sum(fsom_cluster == target_cluster),
    pct = 100 * target_count / total_cells,
    .groups = "drop"
  )

print(target_abundance)

write.csv(
  target_abundance,
  file.path(cluster_out, "target_cluster_abundance.csv"),
  row.names = FALSE
)

# Abundance kinetics
p <- ggplot(
  target_abundance,
  aes(x = timepoint, y = pct, group = animal_id)
) +
  geom_line(aes(color = animal_id), linewidth = 0.7) +
  geom_point(aes(color = animal_id), size = 2) +
  stat_summary(
    aes(group = 1),
    fun = mean,
    geom = "line",
    color = "black",
    linewidth = 1.2
  ) +
  labs(
    title = paste("Temporal Abundance of", lab_tgt),
    subtitle = "Black line: mean across macaques",
    x = NULL,
    y = "% of CD4+ T cells",
    color = "Macaque"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank()
  )

save_cluster_figure(p, "02_target_cluster_kinetics")

# ------------------------------------------------------------
# 4. Marker expression within the target cluster
# ------------------------------------------------------------

target_long <- target_cells %>%
  select(all_of(all_markers)) %>%
  pivot_longer(
    cols = everything(),
    names_to = "marker",
    values_to = "expression"
  )

target_long$marker <- factor(
  target_long$marker,
  levels = all_markers
)

# Density plots for all 17 markers
p <- ggplot(target_long, aes(x = expression)) +
  geom_density(
    fill = "#9ECAE1",
    color = "#08306B",
    alpha = 0.75
  ) +
  facet_wrap(~ marker, scales = "free", ncol = 4) +
  labs(
    title = paste("Marker Expression Within", lab_tgt),
    subtitle = paste(nrow(target_cells), "cells"),
    x = "Arcsinh expression",
    y = "Density"
  ) +
  theme_bw()

save_cluster_figure(
  p, "03_target_marker_density",
  width = 14, height = 10
)

# ------------------------------------------------------------
# 5. Marker expression across all clusters
# ------------------------------------------------------------

all_long <- df %>%
  select(fsom_cluster, all_of(all_markers)) %>%
  pivot_longer(
    cols = all_of(all_markers),
    names_to = "marker",
    values_to = "expression"
  )

all_long$fsom_cluster <- factor(
  all_long$fsom_cluster,
  levels = cluster_ids
)

all_long$marker <- factor(
  all_long$marker,
  levels = all_markers
)

all_long$group <- ifelse(
  all_long$fsom_cluster == target_cluster,
  "Target",
  "Other"
)

# Boxplots highlighting the target cluster
p <- ggplot(
  all_long,
  aes(x = fsom_cluster, y = expression, fill = group)
) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3) +
  facet_wrap(~ marker, scales = "free_y", ncol = 4) +
  scale_fill_manual(
    values = c("Target" = "#08306B", "Other" = "grey80")
  ) +
  labs(
    title = paste(lab_tgt, "Compared With All Clusters"),
    x = "FlowSOM cluster",
    y = "Arcsinh expression",
    fill = NULL
  ) +
  theme_bw()

save_cluster_figure(
  p, "04_marker_boxplots_all_clusters",
  width = 16, height = 12
)

# ------------------------------------------------------------
# 6. Median expression per cluster
# ------------------------------------------------------------

cluster_medians <- df %>%
  group_by(fsom_cluster) %>%
  summarise(
    across(all_of(all_markers), ~ median(.x, na.rm = TRUE)),
    .groups = "drop"
  )

write.csv(
  cluster_medians,
  file.path(cluster_out, "all_cluster_medians.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Pairwise comparison of median expression
# ------------------------------------------------------------

# Compare the target cluster to every other cluster separately

for (ref in reference_clusters) {
  
  lab_ref <- paste("Cluster", ref)
  
  target_med <- as.numeric(unlist(
    cluster_medians[
      cluster_medians$fsom_cluster == target_cluster,
      all_markers
    ]
  ))
  
  ref_med <- as.numeric(unlist(
    cluster_medians[
      cluster_medians$fsom_cluster == ref,
      all_markers
    ]
  ))
  
  diff_df <- data.frame(
    marker = all_markers,
    target = target_med,
    reference = ref_med,
    delta = target_med - ref_med
  )
  
  diff_df$marker <- reorder(diff_df$marker, diff_df$delta)
  
  p <- ggplot(diff_df, aes(y = marker)) +
    geom_segment(
      aes(x = reference, xend = target, yend = marker),
      color = "grey65",
      linewidth = 0.8
    ) +
    geom_point(
      aes(x = reference, color = lab_ref),
      size = 3
    ) +
    geom_point(
      aes(x = target, color = lab_tgt),
      size = 3
    ) +
    scale_color_manual(
      values = setNames(
        c("#6BAED6", "#08306B"),
        c(lab_ref, lab_tgt)
      )
    ) +
    labs(
      title = paste(lab_tgt, "vs.", lab_ref),
      subtitle = "Median marker expression",
      x = "Median arcsinh expression",
      y = NULL,
      color = NULL
    ) +
    theme_bw() +
    theme(legend.position = "top")
  
  save_cluster_figure(
    p,
    paste0("05_C", target_cluster, "_vs_C", ref, "_medians")
  )
}

# ------------------------------------------------------------
# 8. Differential marker expression function
# ------------------------------------------------------------

# Paired t-test using macaques as biological replicates
# rather than individual cells

compare_clusters <- function(df, markers, target, reference) {
  
  if (reference == "Rest") {
    
    sub_df <- df
    
    sub_df$group <- ifelse(
      sub_df$fsom_cluster == target,
      "Target", "Reference"
    )
    
  } else {
    
    sub_df <- df %>%
      dplyr::filter(fsom_cluster %in% c(target, reference))
    
    sub_df$group <- ifelse(
      sub_df$fsom_cluster == target,
      "Target", "Reference"
    )
  }
  
  res <- lapply(markers, function(m) {
    
    per_animal <- sub_df %>%
      group_by(animal_id, group) %>%
      summarise(
        med_expr = median(.data[[m]], na.rm = TRUE),
        .groups = "drop"
      ) %>%
      pivot_wider(
        names_from = group,
        values_from = med_expr
      )
    
    if (!all(c("Target", "Reference") %in% names(per_animal))) {
      per_animal$Target <- NA_real_
      per_animal$Reference <- NA_real_
    }
    
    per_animal <- per_animal %>%
      dplyr::filter(is.finite(Target), is.finite(Reference))
    
    delta <- per_animal$Target - per_animal$Reference
    
    # Avoid errors with insufficient pairs or constant data
    p_value <- tryCatch(
      {
        if (length(delta) >= 3) {
          t.test(
            per_animal$Target,
            per_animal$Reference,
            paired = TRUE
          )$p.value
        } else {
          NA_real_
        }
      },
      error = function(e) NA_real_
    )
    
    data.frame(
      marker = m,
      target = target,
      reference = reference,
      n_pairs = length(delta),
      mean_target = mean(per_animal$Target),
      mean_reference = mean(per_animal$Reference),
      mean_delta = mean(delta),
      p_value = p_value
    )
  })
  
  bind_rows(res)
}

# ------------------------------------------------------------
# 9. Run all differential expression comparisons
# ------------------------------------------------------------

# Cluster 1 versus every individual cluster
ds_pairwise <- bind_rows(
  lapply(reference_clusters, function(ref) {
    
    message("Comparing cluster ", target_cluster, " vs ", ref)
    
    compare_clusters(
      df,
      all_markers,
      target_cluster,
      ref
    )
  })
)

# Cluster 1 versus all remaining cells pooled together
ds_rest <- compare_clusters(
  df,
  all_markers,
  target_cluster,
  "Rest"
)

# Combine all comparisons
ds_all <- bind_rows(ds_pairwise, ds_rest)

# BH correction across all markers and comparisons
ds_all$p_adj <- p.adjust(ds_all$p_value, method = "BH")

ds_all <- ds_all %>%
  arrange(reference, p_adj, desc(abs(mean_delta)))

print(ds_all)

write.csv(
  ds_all,
  file.path(cluster_out, "all_differential_expression.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. Plot each differential expression comparison
# ------------------------------------------------------------

for (ref in c(reference_clusters, "Rest")) {
  
  plot_df <- ds_all %>%
    dplyr::filter(reference == ref)
  
  plot_df$marker <- reorder(
    plot_df$marker,
    plot_df$mean_delta
  )
  
  plot_df$significance <- case_when(
    is.na(plot_df$p_adj) ~ "Not tested",
    plot_df$p_adj < 0.05 ~ "FDR < 0.05",
    TRUE ~ "FDR >= 0.05"
  )
  
  lab_ref <- ifelse(
    ref == "Rest",
    "All other clusters",
    paste("Cluster", ref)
  )
  
  p <- ggplot(plot_df, aes(x = mean_delta, y = marker)) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey50"
    ) +
    geom_segment(
      aes(x = 0, xend = mean_delta, yend = marker),
      color = "grey75"
    ) +
    geom_point(
      aes(color = significance),
      size = 3
    ) +
    scale_color_manual(
      values = c(
        "FDR < 0.05" = "#B2182B",
        "FDR >= 0.05" = "#2166AC",
        "Not tested" = "grey60"
      )
    ) +
    labs(
      title = paste(lab_tgt, "vs.", lab_ref),
      subtitle = "Paired macaque-level marker expression",
      x = "Mean paired difference in median arcsinh expression",
      y = NULL,
      color = NULL
    ) +
    theme_bw() +
    theme(legend.position = "top")
  
  save_cluster_figure(
    p,
    paste0("06_C", target_cluster, "_vs_", ref, "_DE")
  )
  
  write.csv(
    plot_df,
    file.path(
      cluster_out,
      paste0("C", target_cluster, "_vs_", ref, ".csv")
    ),
    row.names = FALSE
  )
}

# ------------------------------------------------------------
# 11. Summary heatmap of all comparisons
# ------------------------------------------------------------

heatmap_df <- ds_all

heatmap_df$reference <- factor(
  heatmap_df$reference,
  levels = c(reference_clusters, "Rest")
)

heatmap_df$marker <- factor(
  heatmap_df$marker,
  levels = all_markers
)

heatmap_df$significance <- ifelse(
  !is.na(heatmap_df$p_adj) & heatmap_df$p_adj < 0.05,
  "*",
  ""
)

p <- ggplot(
  heatmap_df,
  aes(x = marker, y = reference, fill = mean_delta)
) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = significance), size = 5) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "Mean paired\nexpression difference"
  ) +
  labs(
    title = paste("Differential Marker Expression:", lab_tgt),
    subtitle = "* BH-adjusted p < 0.05",
    x = NULL,
    y = "Reference cluster"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

save_cluster_figure(
  p, "07_summary_DE_heatmap",
  width = 14, height = 8
)

# ------------------------------------------------------------
# 12. Summary of significant markers
# ------------------------------------------------------------

significant_markers <- ds_all %>%
  dplyr::filter(!is.na(p_adj), p_adj < 0.05) %>%
  arrange(reference, p_adj)

print(significant_markers)

write.csv(
  significant_markers,
  file.path(cluster_out, "significant_markers.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 13. Save processed data and clustering objects
# ------------------------------------------------------------

saveRDS(data_clean, file.path(out, "data_clean.rds"))
saveRDS(downsampled_data, file.path(out, "downsampled_data.rds"))

saveRDS(tsne_result, file.path(out, "tsne_result.rds"))
saveRDS(kmeans_result, file.path(out, "kmeans_result.rds"))
saveRDS(fsom, file.path(out, "flowsom_result.rds"))
saveRDS(all_markers, file.path(out, "analysis_markers.rds"))

saveRDS(target_cells, file.path(cluster_out, "target_cells.rds"))
saveRDS(ds_all, file.path(cluster_out, "DE_results.rds"))

# Save cluster abundance tables
write.csv(
  prop_df,
  file.path(out, "kmeans_proportions.csv"),
  row.names = FALSE
)

write.csv(
  fsom_prop_df,
  file.path(out, "flowsom_proportions.csv"),
  row.names = FALSE
)

write.csv(
  fsom_mean_prop,
  file.path(out, "flowsom_mean_proportions.csv"),
  row.names = FALSE
)

# Save marker expression tables
write.csv(
  cluster_med,
  file.path(out, "kmeans_marker_medians.csv"),
  row.names = FALSE
)

write.csv(
  fsom_med,
  file.path(out, "flowsom_marker_medians.csv"),
  row.names = FALSE
)

message("Analysis completed.")
message("Results saved in: ", cluster_out)
