# Generate PCA and factor analysis results for Chapter 6.
# Run from the project root with:
#   Rscript analysis/R/05_pca_factor_analysis.R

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

kmo_test <- function(cor_matrix) {
  inv_cor <- solve(cor_matrix)
  partial_cor <- -cov2cor(inv_cor)
  diag(partial_cor) <- 0
  cor_off <- cor_matrix
  diag(cor_off) <- 0

  cor_sq <- cor_off^2
  partial_sq <- partial_cor^2
  overall <- sum(cor_sq) / (sum(cor_sq) + sum(partial_sq))
  msa <- colSums(cor_sq) / (colSums(cor_sq) + colSums(partial_sq))

  list(overall = overall, msa = msa)
}

bartlett_sphericity <- function(cor_matrix, n_obs) {
  p <- ncol(cor_matrix)
  log_det <- as.numeric(determinant(cor_matrix, logarithm = TRUE)$modulus)
  statistic <- -(n_obs - 1 - (2 * p + 5) / 6) * log_det
  df <- p * (p - 1) / 2
  p_value <- pchisq(statistic, df = df, lower.tail = FALSE)

  data.frame(
    statistic = statistic,
    df = df,
    p_value = p_value,
    stringsAsFactors = FALSE
  )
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

compound_summary <- aggregate(
  cbind(
    stint_laps,
    mean_adjusted_lap_time,
    sd_adjusted_lap_time,
    mean_tyre_life,
    mean_position,
    total_position_change,
    mean_degradation,
    mean_race_progress
  ) ~ compound,
  data = analysis_data,
  FUN = mean
)
compound_counts <- as.data.frame(table(analysis_data$compound), stringsAsFactors = FALSE)
names(compound_counts) <- c("compound", "n_stints")
compound_summary <- merge(compound_counts, compound_summary, by = "compound", sort = FALSE)
compound_summary <- compound_summary[order(match(
  compound_summary$compound,
  c("SOFT", "MEDIUM", "HARD", "INTERMEDIATE", "WET")
)), ]
write_table(compound_summary, file.path(tables_dir, "ch6_stint_compound_summary.csv"))

cor_matrix <- cor(analysis_matrix)
cor_table <- data.frame(variable = row.names(cor_matrix), cor_matrix, check.names = FALSE)
write_table(cor_table, file.path(tables_dir, "ch6_stint_correlation_matrix.csv"))

kmo <- kmo_test(cor_matrix)
bartlett <- bartlett_sphericity(cor_matrix, nrow(analysis_matrix))
kmo_bartlett <- data.frame(
  metric = c("KMO", "Bartlett chi-square", "Bartlett df", "Bartlett p-value"),
  value = c(kmo$overall, bartlett$statistic, bartlett$df, bartlett$p_value),
  stringsAsFactors = FALSE
)
write_table(kmo_bartlett, file.path(tables_dir, "ch6_kmo_bartlett.csv"))

kmo_msa <- data.frame(
  variable = names(kmo$msa),
  msa = as.numeric(kmo$msa),
  stringsAsFactors = FALSE
)
write_table(kmo_msa, file.path(tables_dir, "ch6_kmo_msa.csv"))

pca <- prcomp(analysis_matrix, center = FALSE, scale. = FALSE)
eigenvalues <- pca$sdev^2
variance_share <- eigenvalues / sum(eigenvalues)
cumulative_share <- cumsum(variance_share)

pca_summary <- data.frame(
  component = paste0("PC", seq_along(eigenvalues)),
  eigenvalue = eigenvalues,
  variance_share = variance_share,
  cumulative_share = cumulative_share,
  stringsAsFactors = FALSE
)
write_table(pca_summary, file.path(tables_dir, "ch6_pca_variance.csv"))

n_components <- 3
pca_loadings <- pca$rotation[, seq_len(n_components), drop = FALSE] %*%
  diag(pca$sdev[seq_len(n_components)], nrow = n_components)
colnames(pca_loadings) <- paste0("PC", seq_len(n_components))
pca_loadings_table <- data.frame(
  variable = row.names(pca_loadings),
  pca_loadings,
  check.names = FALSE
)
write_table(pca_loadings_table, file.path(tables_dir, "ch6_pca_loadings.csv"))

pca_scores <- as.data.frame(pca$x[, seq_len(n_components), drop = FALSE])
names(pca_scores) <- paste0("PC", seq_len(n_components))
scored_data <- cbind(analysis_data[, keys], pca_scores)
write_table(scored_data, file.path(tables_dir, "ch6_pca_scores.csv"))

score_summary <- aggregate(
  cbind(PC1, PC2, PC3) ~ compound,
  data = scored_data,
  FUN = mean
)
score_summary <- merge(compound_counts, score_summary, by = "compound", sort = FALSE)
score_summary <- score_summary[order(match(
  score_summary$compound,
  c("SOFT", "MEDIUM", "HARD", "INTERMEDIATE", "WET")
)), ]
write_table(score_summary, file.path(tables_dir, "ch6_pca_score_by_compound.csv"))

factor_result <- factanal(analysis_matrix, factors = 3, rotation = "varimax")
factor_loadings <- as.matrix(unclass(factor_result$loadings))
factor_loadings_table <- data.frame(
  variable = row.names(factor_loadings),
  factor_loadings,
  uniqueness = factor_result$uniquenesses,
  check.names = FALSE
)
write_table(factor_loadings_table, file.path(tables_dir, "ch6_factor_loadings.csv"))

factor_stats <- data.frame(
  metric = c(
    "Factor analysis chi-square",
    "Factor analysis df",
    "Factor analysis p-value"
  ),
  value = c(factor_result$STATISTIC, factor_result$dof, factor_result$PVAL),
  stringsAsFactors = FALSE
)
write_table(factor_stats, file.path(tables_dir, "ch6_factor_fit.csv"))

palette_values <- c(
  SOFT = "#E15759",
  MEDIUM = "#F28E2B",
  HARD = "#59A14F",
  INTERMEDIATE = "#4E79A7",
  WET = "#76B7B2"
)

png(file.path(output_figures_dir, "ch6_pca_results.png"), width = 1600, height = 900, res = 160)
par(mfrow = c(1, 2), mar = c(4.8, 4.8, 2.2, 0.8))
plot(
  seq_along(eigenvalues),
  eigenvalues,
  type = "b",
  pch = 16,
  col = "#4E79A7",
  xlab = "Principal component",
  ylab = "Eigenvalue",
  main = "Scree plot"
)
abline(h = 1, lty = 2, col = "gray45")
axis(1, at = seq_along(eigenvalues))

plot(
  scored_data$PC1,
  scored_data$PC2,
  pch = 16,
  cex = 0.55,
  col = adjustcolor(palette_values[scored_data$compound], alpha.f = 0.48),
  xlab = sprintf("PC1 (%.1f%%)", variance_share[1] * 100),
  ylab = sprintf("PC2 (%.1f%%)", variance_share[2] * 100),
  main = "PCA scores by compound"
)
abline(h = 0, v = 0, lty = 2, col = "gray65")
legend(
  "topright",
  legend = names(palette_values),
  col = palette_values,
  pch = 16,
  bty = "n",
  cex = 0.8
)
dev.off()

file.copy(
  from = file.path(output_figures_dir, "ch6_pca_results.png"),
  to = file.path(latex_figures_dir, "ch6_pca_results.png"),
  overwrite = TRUE
)

cat("Stint rows: ", nrow(stint_data), "\n", sep = "")
cat("Analysis rows: ", nrow(analysis_data), "\n", sep = "")
cat("KMO: ", kmo$overall, "\n", sep = "")
cat("First three cumulative variance: ", cumulative_share[3], "\n", sep = "")
cat("Factor analysis p: ", factor_result$PVAL, "\n", sep = "")
cat("Tables: ", tables_dir, "\n", sep = "")
cat("Figures: ", output_figures_dir, "\n", sep = "")
