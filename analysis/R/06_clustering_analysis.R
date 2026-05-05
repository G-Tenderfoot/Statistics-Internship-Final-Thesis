# Generate clustering analysis results for Chapter 7.
# Run from the project root with:
#   Rscript analysis/R/06_clustering_analysis.R

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) == 0) {
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }
  script_path <- sub("^--file=", "", file_arg[[1]])
  dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
}

safe_read_csv <- function(path) {
  tryCatch(
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8-BOM"),
    error = function(e) {
      read.csv(path, stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8")
    }
  )
}

write_table <- function(data, path) {
  write.csv(data, path, row.names = FALSE, fileEncoding = "UTF-8")
}

standardize_by_group <- function(value, group) {
  ave(
    value,
    group,
    FUN = function(x) {
      sx <- sd(x)
      if (is.na(sx) || sx == 0) {
        return(rep(0, length(x)))
      }
      (x - mean(x)) / sx
    }
  )
}

safe_sd <- function(x) {
  if (length(x) <= 1) {
    return(0)
  }
  sx <- sd(x)
  ifelse(is.na(sx), 0, sx)
}

merge_by_keys <- function(left, right, keys) {
  merge(left, right, by = keys, all = TRUE, sort = FALSE)
}

order_compound_columns <- function(data) {
  compound_columns <- intersect(
    c("SOFT", "MEDIUM", "HARD", "INTERMEDIATE", "WET"),
    names(data)
  )
  c(setdiff(names(data), compound_columns), compound_columns)
}

script_dir <- get_script_dir()
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

input_path <- file.path(project_root, "data", "processed", "f1_strategy_dataset_v4_clean.csv")
tables_dir <- file.path(project_root, "outputs", "tables")
output_figures_dir <- file.path(project_root, "outputs", "figures")
latex_figures_dir <- file.path(project_root, "TJUThesisLatexTemplate-master", "figures")

dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(latex_figures_dir, recursive = TRUE, showWarnings = FALSE)

df <- safe_read_csv(input_path)
df$race_id <- paste(df$year, df$race, sep = "--")
df$race_adjusted_lap_time <- standardize_by_group(df$lap_time_s, df$race_id)

keys <- c("year", "race", "driver", "stint", "compound")

stint_laps <- aggregate(source_line ~ year + race + driver + stint + compound, data = df, FUN = length)
names(stint_laps)[names(stint_laps) == "source_line"] <- "stint_laps"

mean_values <- aggregate(
  cbind(
    race_adjusted_lap_time,
    tyre_life,
    position,
    cumulative_degradation,
    race_progress
  ) ~ year + race + driver + stint + compound,
  data = df,
  FUN = mean
)
names(mean_values)[names(mean_values) == "race_adjusted_lap_time"] <- "mean_adjusted_lap_time"
names(mean_values)[names(mean_values) == "tyre_life"] <- "mean_tyre_life"
names(mean_values)[names(mean_values) == "position"] <- "mean_position"
names(mean_values)[names(mean_values) == "cumulative_degradation"] <- "mean_degradation"
names(mean_values)[names(mean_values) == "race_progress"] <- "mean_race_progress"

sd_values <- aggregate(
  race_adjusted_lap_time ~ year + race + driver + stint + compound,
  data = df,
  FUN = safe_sd
)
names(sd_values)[names(sd_values) == "race_adjusted_lap_time"] <- "sd_adjusted_lap_time"

max_tyre_life <- aggregate(
  tyre_life ~ year + race + driver + stint + compound,
  data = df,
  FUN = max
)
names(max_tyre_life)[names(max_tyre_life) == "tyre_life"] <- "max_tyre_life"

position_change <- aggregate(
  position_change ~ year + race + driver + stint + compound,
  data = df,
  FUN = sum
)
names(position_change)[names(position_change) == "position_change"] <- "total_position_change"

stint_data <- Reduce(
  function(left, right) merge_by_keys(left, right, keys),
  list(stint_laps, mean_values, sd_values, max_tyre_life, position_change)
)
stint_data <- stint_data[order(
  stint_data$year,
  stint_data$race,
  stint_data$driver,
  stint_data$stint
), ]

pca_variables <- c(
  "stint_laps",
  "mean_adjusted_lap_time",
  "sd_adjusted_lap_time",
  "mean_tyre_life",
  "mean_position",
  "total_position_change",
  "mean_degradation",
  "mean_race_progress"
)

analysis_data <- stint_data[complete.cases(stint_data[, pca_variables]), ]
analysis_matrix <- scale(analysis_data[, pca_variables])
colnames(analysis_matrix) <- pca_variables

pca <- prcomp(analysis_matrix, center = FALSE, scale. = FALSE)
n_components <- 3
pca_scores <- as.data.frame(pca$x[, seq_len(n_components), drop = FALSE])
names(pca_scores) <- paste0("PC", seq_len(n_components))

cluster_matrix <- scale(pca_scores)
colnames(cluster_matrix) <- paste0("ZPC", seq_len(n_components))

set.seed(20260505)
k_values <- 2:6
total_wss <- sum(scale(cluster_matrix, center = TRUE, scale = FALSE)^2)
dist_matrix <- dist(cluster_matrix)

k_selection <- data.frame()
km_by_k <- list()
for (k in k_values) {
  km <- kmeans(
    cluster_matrix,
    centers = k,
    nstart = 80,
    iter.max = 1000,
    algorithm = "Lloyd"
  )
  km_by_k[[as.character(k)]] <- km
  sil <- cluster::silhouette(km$cluster, dist_matrix)
  k_selection <- rbind(
    k_selection,
    data.frame(
      k = k,
      total_withinss = km$tot.withinss,
      between_totss_ratio = km$betweenss / total_wss,
      avg_silhouette = mean(sil[, "sil_width"]),
      stringsAsFactors = FALSE
    )
  )
}
write_table(k_selection, file.path(tables_dir, "ch7_k_selection.csv"))

selected_k <- 4
final_km <- km_by_k[[as.character(selected_k)]]

clustered_data <- cbind(
  analysis_data,
  pca_scores,
  cluster = factor(final_km$cluster, levels = seq_len(selected_k))
)

profile <- aggregate(
  cbind(
    stint_laps,
    mean_adjusted_lap_time,
    sd_adjusted_lap_time,
    mean_tyre_life,
    mean_position,
    total_position_change,
    mean_degradation,
    mean_race_progress,
    PC1,
    PC2,
    PC3
  ) ~ cluster,
  data = clustered_data,
  FUN = mean
)
cluster_counts <- as.data.frame(table(clustered_data$cluster), stringsAsFactors = FALSE)
names(cluster_counts) <- c("cluster", "n_stints")
cluster_counts$share <- cluster_counts$n_stints / sum(cluster_counts$n_stints)
profile <- merge(cluster_counts, profile, by = "cluster", sort = FALSE)

cluster_names <- data.frame(
  cluster = factor(seq_len(selected_k), levels = seq_len(selected_k)),
  strategy_type = c(
    "Long stable position-gain type",
    "Long hard-tyre position-loss type",
    "Short early slow-transition type",
    "Late-race volatile type"
  ),
  stringsAsFactors = FALSE
)
profile <- merge(cluster_names, profile, by = "cluster", sort = FALSE)
write_table(profile, file.path(tables_dir, "ch7_cluster_profile.csv"))

compound_distribution <- as.data.frame(
  prop.table(table(clustered_data$cluster, clustered_data$compound), margin = 1),
  stringsAsFactors = FALSE
)
names(compound_distribution) <- c("cluster", "compound", "share")
compound_wide <- reshape(
  compound_distribution,
  idvar = "cluster",
  timevar = "compound",
  direction = "wide"
)
names(compound_wide) <- sub("^share\\.", "", names(compound_wide))
compound_wide <- merge(cluster_names, compound_wide, by = "cluster", sort = FALSE)
compound_wide <- compound_wide[, order_compound_columns(compound_wide)]
write_table(compound_wide, file.path(tables_dir, "ch7_cluster_compound_distribution.csv"))

centers_z <- as.data.frame(final_km$centers)
centers_z$cluster <- factor(seq_len(selected_k), levels = seq_len(selected_k))
centers_z <- merge(cluster_names, centers_z, by = "cluster", sort = FALSE)
write_table(centers_z, file.path(tables_dir, "ch7_cluster_centers_pca.csv"))

scored_cluster_data <- clustered_data[, c(keys, "PC1", "PC2", "PC3", "cluster")]
write_table(scored_cluster_data, file.path(tables_dir, "ch7_cluster_assignments.csv"))

palette_values <- c("#4E79A7", "#F28E2B", "#59A14F", "#E15759")
names(palette_values) <- levels(clustered_data$cluster)

png(file.path(output_figures_dir, "ch7_cluster_results.png"), width = 1600, height = 900, res = 160)
par(mfrow = c(1, 2), mar = c(4.8, 4.8, 2.3, 0.8))
plot(
  k_selection$k,
  k_selection$total_withinss,
  type = "b",
  pch = 16,
  col = "#4E79A7",
  xlab = "Number of clusters (k)",
  ylab = "Total within-cluster sum of squares",
  main = "Elbow method"
)
axis(1, at = k_values)
abline(v = selected_k, lty = 2, col = "gray45")

plot(
  clustered_data$PC1,
  clustered_data$PC2,
  pch = 16,
  cex = 0.55,
  col = adjustcolor(palette_values[clustered_data$cluster], alpha.f = 0.52),
  xlab = "PC1",
  ylab = "PC2",
  main = "K-means clusters on PCA scores"
)
abline(h = 0, v = 0, lty = 2, col = "gray65")
legend(
  "topright",
  legend = paste("Cluster", levels(clustered_data$cluster)),
  col = palette_values,
  pch = 16,
  bty = "n",
  cex = 0.8
)
dev.off()

file.copy(
  from = file.path(output_figures_dir, "ch7_cluster_results.png"),
  to = file.path(latex_figures_dir, "ch7_cluster_results.png"),
  overwrite = TRUE
)

cat("Analysis rows: ", nrow(analysis_data), "\n", sep = "")
cat("Selected k: ", selected_k, "\n", sep = "")
cat("Average silhouette for selected k: ",
    k_selection$avg_silhouette[k_selection$k == selected_k], "\n", sep = "")
cat("Tables: ", tables_dir, "\n", sep = "")
cat("Figures: ", output_figures_dir, "\n", sep = "")
