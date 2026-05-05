# Generate parameter estimates and hypothesis tests for Chapter 4.
# Run from the project root with:
#   Rscript analysis/R/03_hypothesis_tests.R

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

estimate_row <- function(data, compound) {
  x <- data$race_adjusted_lap_time[data$compound == compound]
  n <- length(x)
  se <- sd(x) / sqrt(n)
  margin <- qt(0.975, df = n - 1) * se
  data.frame(
    compound = compound,
    n = n,
    mean = mean(x),
    sd = sd(x),
    se = se,
    ci_lower = mean(x) - margin,
    ci_upper = mean(x) + margin,
    median = median(x),
    stringsAsFactors = FALSE
  )
}

script_dir <- get_script_dir()
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

input_path <- file.path(project_root, "data", "processed", "f1_strategy_dataset_v4_clean.csv")
tables_dir <- file.path(project_root, "outputs", "tables")

dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

df <- safe_read_csv(input_path)
df$race_id <- paste(df$year, df$race, sep = "--")
df$race_adjusted_lap_time <- standardize_by_group(df$lap_time_s, df$race_id)
df$dry_tyre <- df$compound %in% c("SOFT", "MEDIUM", "HARD")
df$pure_pace_sample <- df$dry_tyre &
  df$pit_stop_derived == 0 &
  df$pit_next_lap_derived == 0

pure_dry <- df[df$pure_pace_sample, ]
pure_dry$compound <- factor(pure_dry$compound, levels = c("SOFT", "MEDIUM", "HARD"))

mean_ci <- do.call(
  rbind,
  lapply(c("SOFT", "MEDIUM", "HARD"), estimate_row, data = pure_dry)
)
write_table(mean_ci, file.path(tables_dir, "ch4_compound_mean_ci.csv"))

anova_model <- aov(race_adjusted_lap_time ~ compound, data = pure_dry)
anova_summary <- summary(anova_model)[[1]]
anova_table <- data.frame(
  term = trimws(row.names(anova_summary)),
  df = anova_summary[["Df"]],
  sum_sq = anova_summary[["Sum Sq"]],
  mean_sq = anova_summary[["Mean Sq"]],
  f_value = anova_summary[["F value"]],
  p_value = anova_summary[["Pr(>F)"]],
  stringsAsFactors = FALSE,
  row.names = NULL
)
anova_table$eta_squared <- NA_real_
anova_table$eta_squared[anova_table$term == "compound"] <-
  anova_table$sum_sq[anova_table$term == "compound"] / sum(anova_table$sum_sq)
write_table(anova_table, file.path(tables_dir, "ch4_anova_results.csv"))

welch_result <- oneway.test(race_adjusted_lap_time ~ compound, data = pure_dry, var.equal = FALSE)
welch_table <- data.frame(
  statistic = unname(welch_result$statistic),
  df_num = unname(welch_result$parameter[1]),
  df_den = unname(welch_result$parameter[2]),
  p_value = welch_result$p.value,
  method = welch_result$method,
  stringsAsFactors = FALSE
)
write_table(welch_table, file.path(tables_dir, "ch4_welch_anova.csv"))

bartlett_result <- bartlett.test(race_adjusted_lap_time ~ compound, data = pure_dry)
bartlett_table <- data.frame(
  statistic = unname(bartlett_result$statistic),
  parameter = unname(bartlett_result$parameter),
  p_value = bartlett_result$p.value,
  method = bartlett_result$method,
  stringsAsFactors = FALSE
)
write_table(bartlett_table, file.path(tables_dir, "ch4_bartlett_test.csv"))

kruskal_result <- kruskal.test(race_adjusted_lap_time ~ compound, data = pure_dry)
kruskal_table <- data.frame(
  statistic = unname(kruskal_result$statistic),
  parameter = unname(kruskal_result$parameter),
  p_value = kruskal_result$p.value,
  method = kruskal_result$method,
  stringsAsFactors = FALSE
)
write_table(kruskal_table, file.path(tables_dir, "ch4_kruskal_test.csv"))

tukey_result <- TukeyHSD(anova_model, "compound")$compound
tukey_table <- data.frame(
  comparison = row.names(tukey_result),
  diff = tukey_result[, "diff"],
  ci_lower = tukey_result[, "lwr"],
  ci_upper = tukey_result[, "upr"],
  p_adj = tukey_result[, "p adj"],
  row.names = NULL,
  stringsAsFactors = FALSE
)
write_table(tukey_table, file.path(tables_dir, "ch4_tukey_pairwise.csv"))

pairwise_welch <- pairwise.t.test(
  pure_dry$race_adjusted_lap_time,
  pure_dry$compound,
  p.adjust.method = "holm",
  pool.sd = FALSE
)
pairwise_welch_table <- as.data.frame(as.table(pairwise_welch$p.value), stringsAsFactors = FALSE)
names(pairwise_welch_table) <- c("compound_1", "compound_2", "p_adj")
pairwise_welch_table <- pairwise_welch_table[!is.na(pairwise_welch_table$p_adj), ]
write_table(pairwise_welch_table, file.path(tables_dir, "ch4_pairwise_welch.csv"))

pairwise_wilcox <- pairwise.wilcox.test(
  pure_dry$race_adjusted_lap_time,
  pure_dry$compound,
  p.adjust.method = "holm"
)
pairwise_wilcox_table <- as.data.frame(as.table(pairwise_wilcox$p.value), stringsAsFactors = FALSE)
names(pairwise_wilcox_table) <- c("compound_1", "compound_2", "p_adj")
pairwise_wilcox_table <- pairwise_wilcox_table[!is.na(pairwise_wilcox_table$p_adj), ]
write_table(pairwise_wilcox_table, file.path(tables_dir, "ch4_pairwise_wilcox.csv"))

cat("Pure dry rows: ", nrow(pure_dry), "\n", sep = "")
cat("ANOVA F: ", anova_table$f_value[anova_table$term == "compound"], "\n", sep = "")
cat("ANOVA p: ", anova_table$p_value[anova_table$term == "compound"], "\n", sep = "")
cat("Welch p: ", welch_table$p_value, "\n", sep = "")
cat("Kruskal p: ", kruskal_table$p_value, "\n", sep = "")
cat("Tables: ", tables_dir, "\n", sep = "")
