
# ============================================================
# EXPLORATION AND QUALITY CONTROL
# CD4+ T cells - Vaccination project
# ============================================================


# ============================================================
# 1. LIBRARIES AND DIRECTORIES
# ============================================================

library(flowCore)
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)

# set working directory
setwd("~/Desktop/su/4_M2S1/itsi/lectures/cytometry/project")

# define directories
data_dir = "02_data/T-cells_CD4p"
results_dir = "03_results/01_QC"

# create results directory
dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# function to display and save figures
save_plot = function(plot, filename,
                     width = 10, height = 7) {
  
  print(plot)
  
  ggsave(
    filename = file.path(results_dir, filename),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
}

# reproducibility
set.seed(123)


# ============================================================
# 2. IMPORT FCS FILES
# ============================================================

files = list.files(
  path = data_dir,
  pattern = "\\.fcs$",
  ignore.case = TRUE,
  full.names = TRUE
)

# check files
files
length(files)

if (length(files) == 0) {
  stop("No FCS files found.")
}

# import FCS files
flowset = read.flowSet(
  files = files,
  transformation = FALSE,
  truncate_max_range = FALSE
)

# explore flowset
flowset
sampleNames(flowset)
colnames(flowset)

# extract marker information
markers = pData(parameters(flowset[[1]]))

# display correspondence between channels and markers
markers[, c("name", "desc")]

# save marker information
write.csv(
  markers,
  file.path(results_dir, "marker_information.csv"),
  row.names = FALSE
)

# check marker consistency across samples
marker_consistency = all(
  sapply(seq_along(flowset), function(i) {
    identical(
      pData(parameters(flowset[[i]]))[, c("name", "desc")],
      markers[, c("name", "desc")]
    )
  })
)

marker_consistency

if (!marker_consistency) {
  stop("Marker names are inconsistent across FCS files.")
}


# ============================================================
# 3. SAMPLE METADATA
# ============================================================

metadata = data.frame(
  sample = sampleNames(flowset)
)

# extract timepoint and macaque ID
metadata$timepoint = sub(
  "_.*", "", metadata$sample
)

metadata$macaque = sub(
  "^[^_]+_([^_]+)_.*", "\\1", metadata$sample
)

# assign vaccination phase
metadata$phase = case_when(
  metadata$timepoint == "BPD19" ~ "Baseline",
  metadata$timepoint == "PPD57" ~ "Pre-boost",
  metadata$timepoint == "BBD57" ~ "Pre-boost",
  grepl("^PPD", metadata$timepoint) ~ "Post-prime",
  grepl("^PBD", metadata$timepoint) ~ "Post-boost",
  TRUE ~ "Unknown"
)

# chronological order
timepoint_order = c(
  "BPD19",
  "PPD03", "PPD08", "PPD14",
  "PPD57", "BBD57",
  "PBD03", "PBD08", "PBD14", "PBD28"
)

# check for unexpected timepoints
unknown_timepoints = setdiff(
  unique(metadata$timepoint),
  timepoint_order
)

if (length(unknown_timepoints) > 0) {
  warning(
    paste(
      "Unexpected timepoints:",
      paste(unknown_timepoints, collapse = ", ")
    )
  )
}

metadata$timepoint = factor(
  metadata$timepoint,
  levels = c(timepoint_order, unknown_timepoints)
)

# inspect metadata
View(metadata)

# experimental design
unique(metadata$macaque)
table(metadata$timepoint)
table(metadata$macaque, metadata$timepoint)

# count cells per sample
metadata$n_cells = sapply(
  seq_along(flowset),
  function(i) {
    nrow(exprs(flowset[[i]]))
  }
)

# inspect cell counts
metadata
sum(metadata$n_cells)
summary(metadata$n_cells)

# plot cell counts
p_cell_counts = ggplot(
  metadata,
  aes(
    x = timepoint,
    y = n_cells,
    fill = macaque
  )
) +
  geom_col(position = "dodge") +
  theme_bw() +
  labs(
    x = "Timepoint",
    y = "Number of cells",
    title = "Number of CD4+ T cells per sample"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45, hjust = 1
    )
  )

save_plot(
  p_cell_counts,
  "01_cell_counts.png",
  width = 12,
  height = 7
)


# ============================================================
# 4. COMBINE ALL SAMPLES
# ============================================================

data = bind_rows(
  lapply(seq_along(flowset), function(i) {
    
    df = as.data.frame(exprs(flowset[[i]]))
    
    df$sample = sampleNames(flowset)[i]
    
    df
  })
)

# add experimental metadata
data = left_join(
  data,
  metadata[, c(
    "sample", "macaque",
    "timepoint", "phase"
  )],
  by = "sample"
)

# explore dataset
str(data)
dim(data)
head(data)
colnames(data)

View(head(data, 1000))

# check sample distribution
table(data$sample)
table(data$macaque)
table(data$timepoint)

# check expression ranges
summary(data)

# check memory usage
format(object.size(data), units = "MB")


# ============================================================
# 5. IDENTIFY BIOLOGICAL AND TECHNICAL MARKERS
# ============================================================

# extract marker names
marker_names = as.character(markers$desc)

# use original channel names if marker names are missing
missing_names = is.na(marker_names) |
  marker_names == ""

marker_names[missing_names] =
  as.character(markers$name[missing_names])

# ensure unique names
marker_names = make.unique(marker_names)

# rename columns
colnames(data)[
  match(markers$name, colnames(data))
] = marker_names

# inspect renamed columns
colnames(data)

# technical channels
technical_markers = c(
  "Time",
  "Cell_length",
  "Dead",
  "Beads",
  "Cells",
  "Cells.1"
)

# retain only available technical channels
technical_markers = intersect(
  technical_markers,
  colnames(data)
)

# metadata columns
metadata_columns = c(
  "sample",
  "macaque",
  "timepoint",
  "phase"
)

# identify biological markers
biological_markers = setdiff(
  colnames(data),
  c(technical_markers, metadata_columns)
)

biological_markers
length(biological_markers)

# markers presented in the project
project_markers = c(
  "CD3", "CD4", "CD8",
  "CD69", "CD154", "HLADR", "CD278",
  "IL2", "IL4", "IL10", "IL17",
  "TNFa", "IFNg", "MIP1b",
  "CD27", "CD28",
  "GranzymeB", "Perforin",
  "Bcl2", "Ki67"
)

# identify missing project markers
missing_project_markers = setdiff(
  project_markers,
  biological_markers
)

missing_project_markers

if (length(missing_project_markers) > 0) {
  warning(
    paste(
      "Missing project markers:",
      paste(missing_project_markers, collapse = ", ")
    )
  )
}

# retain available project markers
project_markers = intersect(
  project_markers,
  biological_markers
)

# additional biological markers
additional_markers = setdiff(
  biological_markers,
  project_markers
)

additional_markers
length(additional_markers)

# markers intended for clustering
clustering_markers = setdiff(
  project_markers,
  c("CD3", "CD4", "CD8")
)

clustering_markers
length(clustering_markers)

# check required identity markers
if (!all(c("CD3", "CD4", "CD8") %in% biological_markers)) {
  stop("One or more T-cell identity markers are missing.")
}


# ============================================================
# 6. MISSING AND NON-FINITE VALUES
# ============================================================

# check missing values
missing_values = sapply(
  data[, biological_markers, drop = FALSE],
  function(x) sum(is.na(x))
)

# check non-finite values
non_finite_values = sapply(
  data[, biological_markers, drop = FALSE],
  function(x) sum(!is.finite(x))
)

# summarize results
missing_summary = data.frame(
  marker = biological_markers,
  missing = missing_values,
  non_finite = non_finite_values
)

print(missing_summary)

write.csv(
  missing_summary,
  file.path(results_dir, "missing_values.csv"),
  row.names = FALSE
)

# stop if invalid biological expression values are present
if (any(non_finite_values > 0)) {
  stop(
    "Non-finite biological expression values detected. Inspect missing_values.csv before continuing."
  )
}


# ============================================================
# 7. TECHNICAL QUALITY CONTROL
# ============================================================

# downsampling for visualization only
set.seed(123)

technical_qc = data %>%
  group_by(sample) %>%
  slice_sample(n = 2000) %>%
  ungroup()

# inspect technical channels
summary(
  technical_qc[, technical_markers, drop = FALSE]
)

# ------------------------------------------------------------
# 7.1 Median technical channel expression across samples
# ------------------------------------------------------------

if (length(technical_markers) > 0) {
  
  technical_summary = data %>%
    group_by(sample, macaque, timepoint) %>%
    summarise(
      across(
        all_of(technical_markers),
        ~ median(.x, na.rm = TRUE)
      ),
      .groups = "drop"
    )
  
  View(technical_summary)
  
  write.csv(
    technical_summary,
    file.path(results_dir, "technical_summary.csv"),
    row.names = FALSE
  )
  
  technical_long = technical_summary %>%
    pivot_longer(
      cols = all_of(technical_markers),
      names_to = "channel",
      values_to = "expression"
    )
  
  p_technical_QC = ggplot(
    technical_long,
    aes(
      x = timepoint,
      y = expression,
      colour = macaque,
      group = macaque
    )
  ) +
    geom_point(size = 2) +
    geom_line(alpha = 0.6) +
    facet_wrap(~channel, scales = "free_y") +
    theme_bw() +
    labs(
      x = "Timepoint",
      y = "Median channel intensity",
      title = "Technical channel quality control"
    ) +
    theme(
      axis.text.x = element_text(
        angle = 45, hjust = 1
      )
    )
  
  save_plot(
    p_technical_QC,
    "02_technical_QC.png",
    width = 14,
    height = 9
  )
  
  # ----------------------------------------------------------
  # 7.2 Technical channel distributions
  # ----------------------------------------------------------
  
  technical_distribution = technical_qc %>%
    select(sample, all_of(technical_markers)) %>%
    pivot_longer(
      cols = all_of(technical_markers),
      names_to = "channel",
      values_to = "expression"
    )
  
  p_technical_distribution = ggplot(
    technical_distribution,
    aes(x = expression)
  ) +
    geom_histogram(
      bins = 100,
      fill = "#243B64"
    ) +
    facet_wrap(
      ~channel,
      scales = "free",
      ncol = 3
    ) +
    theme_bw() +
    labs(
      x = "Original channel intensity",
      y = "Number of events",
      title = "Distribution of technical channels"
    )
  
  save_plot(
    p_technical_distribution,
    "03_technical_distributions.png",
    width = 12,
    height = 8
  )
}


# ------------------------------------------------------------
# 7.3 Viability assessment
# ------------------------------------------------------------

if ("Dead" %in% technical_markers) {
  
  p_dead = ggplot(
    technical_qc,
    aes(x = asinh(Dead / 5))
  ) +
    geom_histogram(
      bins = 80,
      fill = "#243B64"
    ) +
    theme_bw() +
    labs(
      x = "Dead channel (arcsinh)",
      y = "Number of events",
      title = "Global viability assessment"
    )
  
  save_plot(
    p_dead,
    "04_viability_global.png",
    width = 8,
    height = 6
  )
  
  # viability per sample
  p_dead_samples = ggplot(
    technical_qc,
    aes(x = asinh(Dead / 5))
  ) +
    geom_histogram(
      bins = 60,
      fill = "#243B64"
    ) +
    facet_wrap(
      ~sample,
      scales = "free_y",
      ncol = 6
    ) +
    theme_bw() +
    labs(
      x = "Dead channel (arcsinh)",
      y = "Number of events",
      title = "Viability assessment across samples"
    ) +
    theme(
      strip.text = element_text(size = 6)
    )
  
  save_plot(
    p_dead_samples,
    "05_viability_per_sample.png",
    width = 18,
    height = 16
  )
}


# ------------------------------------------------------------
# 7.4 Doublet assessment
# ------------------------------------------------------------

# assumes Cells is a DNA-intercalator channel

if (all(c("Cells", "Cell_length") %in% technical_markers)) {
  
  p_doublets = ggplot(
    technical_qc,
    aes(
      x = asinh(Cells / 5),
      y = Cell_length
    )
  ) +
    geom_point(
      colour = "#243B64",
      size = 0.3,
      alpha = 0.2
    ) +
    theme_bw() +
    labs(
      x = "Cells channel (arcsinh)",
      y = "Cell length",
      title = "Assessment of potential doublets"
    )
  
  save_plot(
    p_doublets,
    "06_doublet_assessment.png",
    width = 8,
    height = 7
  )
  
  # doublet assessment per sample
  p_doublets_samples = p_doublets +
    facet_wrap(~sample, ncol = 6) +
    theme(
      strip.text = element_text(size = 6)
    )
  
  save_plot(
    p_doublets_samples,
    "07_doublets_per_sample.png",
    width = 18,
    height = 16
  )
}


# ------------------------------------------------------------
# 7.5 DNA content assessment
# ------------------------------------------------------------

# assumes Cells and Cells.1 are DNA-intercalator channels

if (all(c("Cells", "Cells.1") %in% technical_markers)) {
  
  p_DNA = ggplot(
    technical_qc,
    aes(
      x = asinh(Cells / 5),
      y = asinh(Cells.1 / 5)
    )
  ) +
    geom_point(
      colour = "#243B64",
      size = 0.3,
      alpha = 0.2
    ) +
    theme_bw() +
    labs(
      x = "Cells (arcsinh)",
      y = "Cells.1 (arcsinh)",
      title = "DNA channel co-expression"
    )
  
  save_plot(
    p_DNA,
    "08_DNA_content.png",
    width = 8,
    height = 7
  )
}


# ------------------------------------------------------------
# 7.6 Bead assessment
# ------------------------------------------------------------

if (all(c("Beads", "Cells") %in% technical_markers)) {
  
  p_beads = ggplot(
    technical_qc,
    aes(
      x = asinh(Beads / 5),
      y = asinh(Cells / 5)
    )
  ) +
    geom_point(
      colour = "#243B64",
      size = 0.3,
      alpha = 0.2
    ) +
    theme_bw() +
    labs(
      x = "Bead channel (arcsinh)",
      y = "Cells channel (arcsinh)",
      title = "Assessment of residual beads"
    )
  
  save_plot(
    p_beads,
    "09_bead_assessment.png",
    width = 8,
    height = 7
  )
}


# ------------------------------------------------------------
# 7.7 Acquisition stability
# ------------------------------------------------------------

if (all(c("Time", "Cell_length") %in% technical_markers)) {
  
  p_acquisition = ggplot(
    technical_qc,
    aes(
      x = Time,
      y = Cell_length
    )
  ) +
    geom_point(
      colour = "#243B64",
      size = 0.3,
      alpha = 0.3
    ) +
    facet_wrap(
      ~sample,
      scales = "free_x",
      ncol = 6
    ) +
    theme_bw() +
    labs(
      x = "Acquisition time",
      y = "Cell length",
      title = "Acquisition stability across samples"
    ) +
    theme(
      strip.text = element_text(size = 6)
    )
  
  save_plot(
    p_acquisition,
    "10_acquisition_stability.png",
    width = 18,
    height = 16
  )
}


# ============================================================
# 8. OPTIONAL CELL FILTERING
# ============================================================

# The supplied files may already contain gated live,
# single CD4+ T cells.
#
# Do not apply arbitrary thresholds.
# Inspect the technical QC plots and verify the
# original preprocessing before enabling filtering.
#
# All thresholds below refer to ORIGINAL intensities,
# not arcsinh-transformed values.

apply_filtering = FALSE

# record initial cell counts
counts_before = data %>%
  count(sample, name = "before_filtering")

# retain original data unless filtering is enabled
data_filtered = data

if (apply_filtering) {
  
  # replace NA with experimentally justified thresholds
  dead_max = NA_real_
  bead_max = NA_real_
  DNA_min = NA_real_
  DNA_max = NA_real_
  length_min = NA_real_
  length_max = NA_real_
  
  thresholds = c(
    dead_max,
    bead_max,
    DNA_min,
    DNA_max,
    length_min,
    length_max
  )
  
  # verify that thresholds have been defined
  if (any(!is.finite(thresholds))) {
    stop("Define valid gating thresholds before filtering.")
  }
  
  required_channels = c(
    "Dead", "Beads", "Cells", "Cell_length"
  )
  
  if (!all(required_channels %in% colnames(data))) {
    stop("Required technical channels are missing.")
  }
  
  if (DNA_min >= DNA_max ||
      length_min >= length_max) {
    stop("Invalid gating ranges.")
  }
  
  # preliminary rectangular gates
  # use only if supported by technical QC
  data_filtered = data %>%
    filter(
      Dead <= dead_max,
      Beads <= bead_max,
      Cells >= DNA_min,
      Cells <= DNA_max,
      Cell_length >= length_min,
      Cell_length <= length_max
    )
}

# count cells after filtering
counts_after = data_filtered %>%
  count(sample, name = "after_filtering")

# summarize filtering
filtering_summary = counts_before %>%
  left_join(counts_after, by = "sample") %>%
  mutate(
    after_filtering = replace_na(
      after_filtering, 0L
    ),
    removed = before_filtering - after_filtering,
    retained_percent =
      100 * after_filtering / before_filtering
  )

View(filtering_summary)

write.csv(
  filtering_summary,
  file.path(results_dir, "filtering_summary.csv"),
  row.names = FALSE
)

# check retained cells
sum(filtering_summary$before_filtering)
sum(filtering_summary$after_filtering)

# check for empty samples
if (any(filtering_summary$after_filtering == 0)) {
  stop("At least one sample contains no retained cells.")
}

# visualize percentage of retained cells
p_retained = ggplot(
  filtering_summary,
  aes(
    x = reorder(sample, retained_percent),
    y = retained_percent
  )
) +
  geom_col(fill = "#243B64") +
  coord_flip() +
  theme_bw() +
  labs(
    x = "Sample",
    y = "Retained cells (%)",
    title = "Cell retention after optional filtering"
  ) +
  theme(
    axis.text.y = element_text(size = 6)
  )

save_plot(
  p_retained,
  "11_cell_retention.png",
  width = 9,
  height = 14
)

# update sample metadata
metadata = metadata %>%
  left_join(
    filtering_summary,
    by = "sample"
  ) %>%
  mutate(
    n_cells_original = n_cells,
    n_cells = after_filtering
  )

# save filtering status
writeLines(
  paste("Additional filtering applied:", apply_filtering),
  file.path(results_dir, "filtering_status.txt")
)


# ============================================================
# 9. BIOLOGICAL QUALITY CONTROL
# ============================================================

# assess T-cell identity across samples
identity_summary = data_filtered %>%
  group_by(sample, macaque, timepoint) %>%
  summarise(
    CD3 = median(CD3, na.rm = TRUE),
    CD4 = median(CD4, na.rm = TRUE),
    CD8 = median(CD8, na.rm = TRUE),
    .groups = "drop"
  )

View(identity_summary)

summary(
  identity_summary[, c("CD3", "CD4", "CD8")]
)

# save identity summary
write.csv(
  identity_summary,
  file.path(results_dir, "T_cell_identity.csv"),
  row.names = FALSE
)

# convert to long format
identity_long = identity_summary %>%
  pivot_longer(
    cols = c(CD3, CD4, CD8),
    names_to = "marker",
    values_to = "expression"
  )

# plot identity markers
p_identity = ggplot(
  identity_long,
  aes(
    x = marker,
    y = expression,
    fill = marker
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.6
  ) +
  geom_jitter(
    width = 0.15,
    size = 1.5
  ) +
  scale_fill_manual(
    values = c(
      "CD3" = "#243B64",
      "CD4" = "#579C95",
      "CD8" = "#D98BA5"
    )
  ) +
  theme_bw() +
  labs(
    x = "Marker",
    y = "Median expression per sample",
    title = "T-cell identity across samples"
  ) +
  theme(
    legend.position = "none"
  )

save_plot(
  p_identity,
  "12_T_cell_identity.png",
  width = 7,
  height = 6
)


# ------------------------------------------------------------
# 9.1 Select first sample for preliminary exploration
# ------------------------------------------------------------

data_first = data_filtered %>%
  dplyr::filter(sample == metadata$sample[1])

unique(data_first$sample)

summary(
  data_first[, biological_markers, drop = FALSE]
)

# cofactor for transformation
cofactor = 5


# ------------------------------------------------------------
# 9.2 CD3 and CD4 co-expression
# ------------------------------------------------------------

p_CD3_CD4 = ggplot(data_first) +
  geom_point(
    aes(
      x = asinh(CD3 / cofactor),
      y = asinh(CD4 / cofactor)
    ),
    colour = "#243B64",
    size = 0.3,
    alpha = 0.3
  ) +
  theme_bw() +
  labs(
    x = "CD3 (arcsinh)",
    y = "CD4 (arcsinh)",
    title = "CD3 and CD4 expression"
  ) +
  theme(
    aspect.ratio = 1
  )

save_plot(
  p_CD3_CD4,
  "13_CD3_CD4.png",
  width = 7,
  height = 7
)


# ------------------------------------------------------------
# 9.3 CD4 and CD8 co-expression
# ------------------------------------------------------------

p_CD4_CD8 = ggplot(data_first) +
  geom_point(
    aes(
      x = asinh(CD4 / cofactor),
      y = asinh(CD8 / cofactor)
    ),
    colour = "#243B64",
    size = 0.3,
    alpha = 0.3
  ) +
  theme_bw() +
  labs(
    x = "CD4 (arcsinh)",
    y = "CD8 (arcsinh)",
    title = "CD4 and CD8 expression"
  ) +
  theme(
    aspect.ratio = 1
  )

save_plot(
  p_CD4_CD8,
  "14_CD4_CD8.png",
  width = 7,
  height = 7
)


# ============================================================
# 10. ASSESSMENT OF ARCSINH TRANSFORMATION
# ============================================================

# select representative markers
selected_markers = c(
  "CD4", "CD69", "Ki67", "TNFa"
)

selected_markers = intersect(
  selected_markers,
  biological_markers
)

# prepare expression data
expression_long = data_first %>%
  select(all_of(selected_markers)) %>%
  pivot_longer(
    cols = everything(),
    names_to = "marker",
    values_to = "expression"
  )

# calculate transformed expression
expression_long$transformed = asinh(
  expression_long$expression / cofactor
)

# original expression distributions
p_before_transformation = ggplot(
  expression_long,
  aes(x = expression)
) +
  geom_histogram(
    bins = 100,
    fill = "#243B64"
  ) +
  facet_wrap(
    ~marker,
    scales = "free"
  ) +
  theme_bw() +
  labs(
    x = "Original expression",
    y = "Number of cells",
    title = "Before transformation"
  )

save_plot(
  p_before_transformation,
  "15_before_transformation.png",
  width = 10,
  height = 7
)

# transformed expression distributions
p_after_transformation = ggplot(
  expression_long,
  aes(x = transformed)
) +
  geom_histogram(
    bins = 100,
    fill = "#243B64"
  ) +
  facet_wrap(
    ~marker,
    scales = "free"
  ) +
  theme_bw() +
  labs(
    x = "Arcsinh-transformed expression",
    y = "Number of cells",
    title = "After transformation"
  )

save_plot(
  p_after_transformation,
  "16_after_transformation.png",
  width = 10,
  height = 7
)


# ============================================================
# 11. ARCSINH TRANSFORMATION OF COMPLETE DATASET
# ============================================================

# assumes FCS expression values have not already
# undergone arcsinh transformation

data_trans = data_filtered %>%
  mutate(
    across(
      all_of(biological_markers),
      ~ asinh(.x / cofactor)
    )
  )

# inspect transformed dataset
head(data_trans)

summary(
  data_trans[, biological_markers, drop = FALSE]
)

# verify that no cells were lost during transformation
dim(data_filtered)
dim(data_trans)

stopifnot(
  nrow(data_filtered) == nrow(data_trans)
)

# check memory usage
format(object.size(data_trans), units = "MB")


# ============================================================
# 12. MARKER EXPRESSION ACROSS SAMPLES
# ============================================================

# calculate median transformed expression
marker_summary = data_trans %>%
  group_by(sample, macaque, timepoint, phase) %>%
  summarise(
    across(
      all_of(biological_markers),
      ~ median(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

View(marker_summary)

# save numerical results
write.csv(
  marker_summary,
  file.path(results_dir, "marker_expression_summary.csv"),
  row.names = FALSE
)

# convert to long format
marker_long = marker_summary %>%
  pivot_longer(
    cols = all_of(biological_markers),
    names_to = "marker",
    values_to = "expression"
  )

# visualize marker expression
p_marker_expression = ggplot(
  marker_long,
  aes(
    x = marker,
    y = expression
  )
) +
  geom_boxplot(
    fill = "#243B64",
    alpha = 0.5,
    outlier.shape = NA
  ) +
  geom_jitter(
    aes(colour = macaque),
    width = 0.2,
    size = 1.2,
    alpha = 0.7
  ) +
  theme_bw() +
  labs(
    x = "Biological marker",
    y = "Median arcsinh-transformed expression",
    title = "Marker expression across all samples"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 90, hjust = 1
    )
  )

save_plot(
  p_marker_expression,
  "17_marker_expression.png",
  width = 14,
  height = 7
)


# ============================================================
# 13. DOWNSAMPLING FOR QUALITY CONTROL
# ============================================================

# randomly select up to 1000 cells per sample
# only for visualization and variability assessment

set.seed(123)

data_qc = data_trans %>%
  group_by(sample) %>%
  slice_sample(n = 1000) %>%
  ungroup()

# check sampling
table(data_qc$sample)
dim(data_qc)

# sampling summary
sampling_summary = data_qc %>%
  count(sample, name = "n_sampled")

write.csv(
  sampling_summary,
  file.path(results_dir, "QC_sampling_summary.csv"),
  row.names = FALSE
)


# ============================================================
# 14. MARKER EXPRESSION DISTRIBUTIONS
# ============================================================

# convert marker expression to long format
distribution_long = data_qc %>%
  select(
    sample,
    macaque,
    timepoint,
    all_of(biological_markers)
  ) %>%
  pivot_longer(
    cols = all_of(biological_markers),
    names_to = "marker",
    values_to = "expression"
  )

# visualize distributions
p_distributions = ggplot(
  distribution_long,
  aes(x = expression)
) +
  geom_histogram(
    bins = 80,
    fill = "#243B64"
  ) +
  facet_wrap(
    ~marker,
    scales = "free",
    ncol = 5
  ) +
  theme_bw() +
  labs(
    x = "Arcsinh-transformed expression",
    y = "Number of cells",
    title = "Expression distributions of biological markers"
  )

save_plot(
  p_distributions,
  "18_marker_distributions.png",
  width = 16,
  height = 12
)


# ============================================================
# 15. MARKER VARIABILITY
# ============================================================

# expression matrix of all biological markers
x = as.matrix(
  data_qc[, biological_markers, drop = FALSE]
)

# calculate marker variability
marker_variability = data.frame(
  marker = colnames(x),
  SD = apply(x, 2, sd, na.rm = TRUE),
  IQR = apply(x, 2, IQR, na.rm = TRUE),
  median = apply(x, 2, median, na.rm = TRUE)
)

# indicate whether markers are used for clustering
marker_variability$used_for_clustering =
  marker_variability$marker %in% clustering_markers

# order markers by variability
marker_variability = marker_variability %>%
  arrange(desc(SD))

print(marker_variability)
View(marker_variability)

# save numerical results
write.csv(
  marker_variability,
  file.path(results_dir, "marker_variability.csv"),
  row.names = FALSE
)


# ------------------------------------------------------------
# 15.1 Standard deviation of all biological markers
# ------------------------------------------------------------

p_marker_variability = ggplot(
  marker_variability,
  aes(
    x = reorder(marker, SD),
    y = SD
  )
) +
  geom_col(fill = "#243B64") +
  coord_flip() +
  theme_bw() +
  labs(
    x = "Marker",
    y = "Standard deviation",
    title = "Variability of biological markers"
  )

save_plot(
  p_marker_variability,
  "19_marker_variability_SD.png",
  width = 8,
  height = 9
)


# ------------------------------------------------------------
# 15.2 Interquartile range of all biological markers
# ------------------------------------------------------------

p_marker_IQR = ggplot(
  marker_variability,
  aes(
    x = reorder(marker, IQR),
    y = IQR
  )
) +
  geom_col(fill = "#243B64") +
  coord_flip() +
  theme_bw() +
  labs(
    x = "Marker",
    y = "Interquartile range",
    title = "Marker expression dispersion"
  )

save_plot(
  p_marker_IQR,
  "20_marker_variability_IQR.png",
  width = 8,
  height = 9
)


# ------------------------------------------------------------
# 15.3 Variability of markers selected for clustering
# ------------------------------------------------------------

clustering_variability = marker_variability %>%
  dplyr::filter(used_for_clustering) %>%
  arrange(desc(SD))

View(clustering_variability)

write.csv(
  clustering_variability,
  file.path(results_dir, "clustering_marker_variability.csv"),
  row.names = FALSE
)

p_clustering_variability = ggplot(
  clustering_variability,
  aes(
    x = reorder(marker, SD),
    y = SD
  )
) +
  geom_col(fill = "#243B64") +
  coord_flip() +
  theme_bw() +
  labs(
    x = "Marker",
    y = "Standard deviation",
    title = "Marker variability before clustering"
  )

save_plot(
  p_clustering_variability,
  "21_clustering_marker_variability.png",
  width = 8,
  height = 8
)


# ------------------------------------------------------------
# 15.4 Identify constant markers
# ------------------------------------------------------------

constant_markers = marker_variability %>%
  dplyr::filter(is.finite(SD), SD == 0)

print(constant_markers)

write.csv(
  constant_markers,
  file.path(results_dir, "constant_markers.csv"),
  row.names = FALSE
)

# constant markers should not be used for clustering
# or Z-score scaling

clustering_markers = setdiff(
  clustering_markers,
  constant_markers$marker
)

clustering_markers

# Note:
# Zero variance here is assessed on the QC subsample.
# Recheck variance on the actual clustering matrix.


# ============================================================
# 16. ASSESSMENT OF MARKER SCALING
# ============================================================

# scaling is assessed here but is NOT applied
# to the complete preprocessed dataset

# expression matrix of clustering markers
x_clustering = as.matrix(
  data_qc[, clustering_markers, drop = FALSE]
)

# check marker variance
clustering_SD = apply(
  x_clustering, 2, sd
)

# retain non-constant markers
valid_markers = is.finite(clustering_SD) &
  clustering_SD > 0

x_clustering = x_clustering[
  , valid_markers, drop = FALSE
]

if (ncol(x_clustering) == 0) {
  stop("No variable clustering markers available.")
}

# create alternative standardized matrix
x_scaled = scale(x_clustering)

# compare variability before and after scaling
scaling_summary = data.frame(
  marker = colnames(x_clustering),
  Arcsinh = apply(x_clustering, 2, sd),
  Z_score = apply(x_scaled, 2, sd)
)

View(scaling_summary)

write.csv(
  scaling_summary,
  file.path(results_dir, "scaling_comparison.csv"),
  row.names = FALSE
)

# convert to long format
scaling_long = scaling_summary %>%
  pivot_longer(
    cols = c(Arcsinh, Z_score),
    names_to = "method",
    values_to = "SD"
  )

# order methods
scaling_long$method = factor(
  scaling_long$method,
  levels = c("Arcsinh", "Z_score")
)

# visualize effect of scaling
p_scaling = ggplot(
  scaling_long,
  aes(
    x = marker,
    y = SD,
    fill = method
  )
) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(
    values = c(
      "Arcsinh" = "#243B64",
      "Z_score" = "#D98BA5"
    ),
    labels = c(
      "Arcsinh",
      "Arcsinh + Z-score"
    )
  ) +
  theme_bw() +
  labs(
    x = "Marker",
    y = "Standard deviation",
    fill = "Transformation",
    title = "Effect of scaling on marker variability"
  )

save_plot(
  p_scaling,
  "22_scaling_comparison.png",
  width = 10,
  height = 9
)

# Important:
# x_scaled is for exploratory comparison only.
# data_trans retains arcsinh-transformed expression.
# Scaling for UMAP, t-SNE or SPADE should be calculated
# using the actual input matrix of each analysis.


# ============================================================
# 17. GLOBAL MARKER EXPRESSION HEATMAP
# ============================================================

# order samples chronologically
marker_summary = marker_summary %>%
  arrange(timepoint, macaque)

# create expression matrix
marker_matrix = as.matrix(
  marker_summary[, biological_markers, drop = FALSE]
)

# assign sample names
rownames(marker_matrix) = marker_summary$sample

# create sample annotations
annotation = data.frame(
  Macaque = marker_summary$macaque,
  Timepoint = marker_summary$timepoint,
  Phase = marker_summary$phase
)

rownames(annotation) = marker_summary$sample

# remove constant markers for scaled heatmap
heatmap_SD = apply(
  marker_matrix,
  2,
  sd,
  na.rm = TRUE
)

variable_markers = is.finite(heatmap_SD) &
  heatmap_SD > 0

# prepare heatmap matrix
heatmap_matrix = marker_matrix[
  , variable_markers, drop = FALSE
]

if (ncol(heatmap_matrix) == 0) {
  stop("No variable markers available for heatmap.")
}

# generate heatmap
p_heatmap = pheatmap(
  heatmap_matrix,
  scale = "column",
  cluster_rows = FALSE,
  cluster_cols = ncol(heatmap_matrix) > 1,
  annotation_row = annotation,
  color = colorRampPalette(
    c("#243B64", "white", "#D98BA5")
  )(100),
  fontsize_row = 6,
  fontsize_col = 8,
  main = "Global marker expression across samples"
)

# save heatmap
ggsave(
  filename = file.path(
    results_dir,
    "23_global_marker_heatmap.png"
  ),
  plot = p_heatmap$gtable,
  width = 12,
  height = 14,
  dpi = 300,
  bg = "white"
)


# ============================================================
# 18. SAVE PREPROCESSED DATA
# ============================================================

# complete arcsinh-transformed dataset
# NOT downsampled and NOT Z-score scaled

saveRDS(
  data_trans,
  file.path(results_dir, "data_preprocessed.rds")
)

# sample metadata
saveRDS(
  metadata,
  file.path(results_dir, "metadata.rds")
)

# biological markers
saveRDS(
  biological_markers,
  file.path(results_dir, "biological_markers.rds")
)

# project markers
saveRDS(
  project_markers,
  file.path(results_dir, "project_markers.rds")
)

# clustering markers
saveRDS(
  clustering_markers,
  file.path(results_dir, "clustering_markers.rds")
)

# technical markers
saveRDS(
  technical_markers,
  file.path(results_dir, "technical_markers.rds")
)

# additional markers
saveRDS(
  additional_markers,
  file.path(results_dir, "additional_markers.rds")
)

# marker variability
saveRDS(
  marker_variability,
  file.path(results_dir, "marker_variability.rds")
)

# sample-level marker expression
saveRDS(
  marker_summary,
  file.path(results_dir, "marker_summary.rds")
)

# export metadata as CSV
write.csv(
  metadata,
  file.path(results_dir, "metadata.csv"),
  row.names = FALSE
)

# save preprocessing settings
preprocessing_settings = list(
  transformation = "arcsinh",
  cofactor = cofactor,
  additional_filtering = apply_filtering,
  scaling = FALSE,
  QC_sampling = 1000,
  random_seed = 123
)

saveRDS(
  preprocessing_settings,
  file.path(results_dir, "preprocessing_settings.rds")
)

# save R session information
capture.output(
  sessionInfo(),
  file = file.path(results_dir, "sessionInfo.txt")
)


# ============================================================
# 19. FINAL QUALITY CONTROL SUMMARY
# ============================================================

cat("\n")
cat("========================================\n")
cat("QUALITY CONTROL COMPLETED\n")
cat("========================================\n")

cat("Number of FCS files:", length(files), "\n")
cat("Number of samples:", nrow(metadata), "\n")
cat("Number of macaques:", length(unique(metadata$macaque)), "\n")
cat("Number of cells before filtering:", nrow(data), "\n")
cat("Number of retained cells:", nrow(data_trans), "\n")
cat("Number of biological markers:", length(biological_markers), "\n")
cat("Number of project markers:", length(project_markers), "\n")
cat("Number of clustering markers:", length(clustering_markers), "\n")
cat("Number of technical channels:", length(technical_markers), "\n")
cat("Additional filtering applied:", apply_filtering, "\n")
cat("Transformation: arcsinh\n")
cat("Cofactor:", cofactor, "\n")
cat("Additional scaling applied: FALSE\n")
cat("Results directory:", normalizePath(results_dir), "\n")

cat("========================================\n")

# list saved results
list.files(results_dir)

# inspect final preprocessed data
dim(data_trans)
head(data_trans)

# final cell counts per sample
table(data_trans$sample)