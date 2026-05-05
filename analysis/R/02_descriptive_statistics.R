# Generate descriptive statistics and figures for Chapter 3.
# Run from the project root with:
#   Rscript analysis/R/02_descriptive_statistics.R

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

summary_row <- function(data, variable, label) {
  x <- data[[variable]]
  data.frame(
    variable = variable,
    label = label,
    n = length(x),
    mean = mean(x),
    sd = sd(x),
    min = min(x),
    q1 = as.numeric(quantile(x, 0.25)),
    median = median(x),
    q3 = as.numeric(quantile(x, 0.75)),
    max = max(x),
    stringsAsFactors = FALSE
  )
}

compound_row <- function(data, compound) {
  x <- data[data$compound == compound, ]
  data.frame(
    compound = compound,
    n = nrow(x),
    share_pct = 100 * nrow(x) / nrow(data),
    mean_adjusted_lap_time = mean(x$race_adjusted_lap_time),
    sd_adjusted_lap_time = sd(x$race_adjusted_lap_time),
    median_adjusted_lap_time = median(x$race_adjusted_lap_time),
    mean_tyre_life = mean(x$tyre_life),
    median_tyre_life = median(x$tyre_life),
    mean_degradation = mean(x$cumulative_degradation),
    median_degradation = median(x$cumulative_degradation),
    mean_position_change = mean(x$position_change),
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
df$dry_tyre <- df$compound %in% c("SOFT", "MEDIUM", "HARD")
df$pure_pace_sample <- df$dry_tyre &
  df$pit_stop_derived == 0 &
  df$pit_next_lap_derived == 0

year_counts <- as.data.frame(table(df$year), stringsAsFactors = FALSE)
names(year_counts) <- c("year", "n")
year_counts$share_pct <- 100 * year_counts$n / sum(year_counts$n)
write_table(year_counts, file.path(tables_dir, "ch3_year_distribution.csv"))

race_year_counts <- aggregate(
  source_line ~ year + race,
  data = df,
  FUN = length
)
names(race_year_counts)[names(race_year_counts) == "source_line"] <- "n"
race_year_counts <- race_year_counts[order(race_year_counts$year, race_year_counts$race), ]
write_table(race_year_counts, file.path(tables_dir, "ch3_race_year_distribution.csv"))

compound_counts <- as.data.frame(table(df$compound), stringsAsFactors = FALSE)
names(compound_counts) <- c("compound", "n")
compound_counts$share_pct <- 100 * compound_counts$n / sum(compound_counts$n)
compound_counts <- compound_counts[order(match(
  compound_counts$compound,
  c("SOFT", "MEDIUM", "HARD", "INTERMEDIATE", "WET")
)), ]
write_table(compound_counts, file.path(tables_dir, "ch3_compound_distribution.csv"))

summary_stats <- do.call(
  rbind,
  list(
    summary_row(df, "lap_time_s", "原始圈速（秒）"),
    summary_row(df, "race_adjusted_lap_time", "标准化圈速"),
    summary_row(df, "tyre_life", "胎龄"),
    summary_row(df, "normalized_tyre_life", "标准化胎龄"),
    summary_row(df, "position", "当前名次"),
    summary_row(df, "lap_time_delta", "圈速变化"),
    summary_row(df, "cumulative_degradation", "累计退化"),
    summary_row(df, "position_change", "名次变化")
  )
)
write_table(summary_stats, file.path(tables_dir, "ch3_variable_summary.csv"))

compound_summary <- do.call(
  rbind,
  lapply(c("SOFT", "MEDIUM", "HARD", "INTERMEDIATE", "WET"), compound_row, data = df)
)
write_table(compound_summary, file.path(tables_dir, "ch3_compound_summary_all.csv"))

pure_dry <- df[df$pure_pace_sample, ]
pure_dry_summary <- do.call(
  rbind,
  lapply(c("SOFT", "MEDIUM", "HARD"), compound_row, data = pure_dry)
)
write_table(pure_dry_summary, file.path(tables_dir, "ch3_compound_summary_pure_dry.csv"))

png(file.path(output_figures_dir, "ch3_year_distribution.png"), width = 1400, height = 900, res = 160)
par(mar = c(4.5, 4.8, 1.2, 0.6))
barplot(
  year_counts$n,
  names.arg = year_counts$year,
  col = "#4E79A7",
  border = NA,
  xlab = "Year",
  ylab = "Lap records",
  ylim = c(0, max(year_counts$n) * 1.15)
)
text(seq_along(year_counts$n) * 1.2 - 0.5, year_counts$n, labels = year_counts$n, pos = 3, cex = 0.9)
dev.off()

png(file.path(output_figures_dir, "ch3_compound_distribution.png"), width = 1400, height = 900, res = 160)
par(mar = c(4.5, 4.8, 1.2, 0.6))
barplot(
  compound_counts$share_pct,
  names.arg = compound_counts$compound,
  col = c("#E15759", "#F28E2B", "#59A14F", "#76B7B2", "#4E79A7"),
  border = NA,
  xlab = "Compound",
  ylab = "Share (%)",
  ylim = c(0, max(compound_counts$share_pct) * 1.2)
)
text(seq_along(compound_counts$share_pct) * 1.2 - 0.5, compound_counts$share_pct, labels = sprintf("%.1f", compound_counts$share_pct), pos = 3, cex = 0.9)
dev.off()

png(file.path(output_figures_dir, "ch3_compound_adjusted_lap_time_boxplot.png"), width = 1400, height = 900, res = 160)
par(mar = c(4.5, 4.8, 1.2, 0.6))
boxplot(
  race_adjusted_lap_time ~ compound,
  data = pure_dry,
  subset = compound %in% c("SOFT", "MEDIUM", "HARD"),
  outline = FALSE,
  col = c("#59A14F", "#F28E2B", "#E15759"),
  xlab = "Compound",
  ylab = "Race-adjusted lap time",
  ylim = quantile(pure_dry$race_adjusted_lap_time, c(0.02, 0.98), na.rm = TRUE)
)
abline(h = 0, lty = 2, col = "gray45")
dev.off()

png(file.path(output_figures_dir, "ch3_tyre_life_adjusted_lap_time_trend.png"), width = 1400, height = 900, res = 160)
par(mar = c(4.5, 4.8, 1.2, 0.6))
plot(
  NA,
  xlim = c(0, 1),
  ylim = quantile(pure_dry$race_adjusted_lap_time, c(0.03, 0.97), na.rm = TRUE),
  xlab = "Normalized tyre life",
  ylab = "Race-adjusted lap time"
)
palette_values <- c(SOFT = "#E15759", MEDIUM = "#F28E2B", HARD = "#59A14F")
set.seed(20260505)
for (compound in names(palette_values)) {
  sub <- pure_dry[pure_dry$compound == compound, ]
  sample_n <- min(5000, nrow(sub))
  sub_sample <- sub[sample(seq_len(nrow(sub)), sample_n), ]
  points(
    sub_sample$normalized_tyre_life,
    sub_sample$race_adjusted_lap_time,
    pch = 16,
    cex = 0.35,
    col = adjustcolor(palette_values[[compound]], alpha.f = 0.16)
  )
  fit <- loess(race_adjusted_lap_time ~ normalized_tyre_life, data = sub, span = 0.65)
  grid_x <- seq(0, 1, length.out = 100)
  lines(grid_x, predict(fit, newdata = data.frame(normalized_tyre_life = grid_x)), col = palette_values[[compound]], lwd = 2.5)
}
legend("topleft", legend = names(palette_values), col = palette_values, lwd = 2.5, bty = "n")
abline(h = 0, lty = 2, col = "gray45")
dev.off()

figure_files <- c(
  "ch3_year_distribution.png",
  "ch3_compound_distribution.png",
  "ch3_compound_adjusted_lap_time_boxplot.png",
  "ch3_tyre_life_adjusted_lap_time_trend.png"
)

for (figure in figure_files) {
  file.copy(
    from = file.path(output_figures_dir, figure),
    to = file.path(latex_figures_dir, figure),
    overwrite = TRUE
  )
}

cat("Rows: ", nrow(df), "\n", sep = "")
cat("Race-year groups: ", length(unique(df$race_id)), "\n", sep = "")
cat("Race names: ", length(unique(df$race)), "\n", sep = "")
cat("Drivers: ", length(unique(df$driver)), "\n", sep = "")
cat("Dry tyre rows: ", sum(df$dry_tyre), "\n", sep = "")
cat("Pure dry rows: ", sum(df$pure_pace_sample), "\n", sep = "")
cat("Tables: ", tables_dir, "\n", sep = "")
cat("Figures: ", output_figures_dir, "\n", sep = "")
