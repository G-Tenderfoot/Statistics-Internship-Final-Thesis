# Generate regression results and diagnostics for Chapter 5.
# Run from the project root with:
#   Rscript analysis/R/04_regression_analysis.R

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

format_p <- function(p_value) {
  ifelse(
    is.na(p_value),
    "",
    ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))
  )
}

stars <- function(p_value) {
  ifelse(
    is.na(p_value),
    "",
    ifelse(p_value < 0.001, "***",
      ifelse(p_value < 0.01, "**",
        ifelse(p_value < 0.05, "*", "")
      )
    )
  )
}

extract_term <- function(model, term, model_name) {
  coef_table <- summary(model)$coefficients
  if (!term %in% row.names(coef_table)) {
    return(data.frame(
      model = model_name,
      term = term,
      estimate = NA_real_,
      std_error = NA_real_,
      t_value = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  data.frame(
    model = model_name,
    term = term,
    estimate = coef_table[term, "Estimate"],
    std_error = coef_table[term, "Std. Error"],
    t_value = coef_table[term, "t value"],
    p_value = coef_table[term, "Pr(>|t|)"],
    stringsAsFactors = FALSE
  )
}

model_row <- function(model, model_name, has_controls, has_fixed_effects, has_interaction) {
  sm <- summary(model)
  data.frame(
    model = model_name,
    n = nobs(model),
    adj_r_squared = sm$adj.r.squared,
    residual_se = sm$sigma,
    df_residual = model$df.residual,
    controls = has_controls,
    fixed_effects = has_fixed_effects,
    interaction = has_interaction,
    stringsAsFactors = FALSE
  )
}

calc_vif <- function(data) {
  compact_formula <- ~ compound * tyre_life_c + race_progress + position + stint
  x <- model.matrix(compact_formula, data = data)
  x <- x[, colnames(x) != "(Intercept)", drop = FALSE]
  vif_values <- sapply(seq_len(ncol(x)), function(i) {
    fit <- lm(x[, i] ~ x[, -i, drop = FALSE])
    r2 <- summary(fit)$r.squared
    if (is.na(r2) || r2 >= 1) {
      return(Inf)
    }
    1 / (1 - r2)
  })
  names(vif_values) <- colnames(x)
  data.frame(
    term = names(vif_values),
    vif = as.numeric(vif_values),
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

pure_dry <- df[df$pure_pace_sample, ]
pure_dry$compound <- factor(pure_dry$compound, levels = c("SOFT", "MEDIUM", "HARD"))
pure_dry$race_id <- factor(pure_dry$race_id)
pure_dry$driver <- factor(pure_dry$driver)
pure_dry$tyre_life_c <- pure_dry$normalized_tyre_life - mean(pure_dry$normalized_tyre_life)

model_1 <- lm(
  race_adjusted_lap_time ~ compound + tyre_life_c,
  data = pure_dry
)

model_2 <- lm(
  race_adjusted_lap_time ~ compound + tyre_life_c +
    race_progress + position + stint + race_id + driver,
  data = pure_dry
)

model_3 <- lm(
  race_adjusted_lap_time ~ compound * tyre_life_c +
    race_progress + position + stint + race_id + driver,
  data = pure_dry
)

key_terms <- c(
  "compoundMEDIUM",
  "compoundHARD",
  "tyre_life_c",
  "race_progress",
  "position",
  "stint",
  "compoundMEDIUM:tyre_life_c",
  "compoundHARD:tyre_life_c"
)

coef_table <- do.call(
  rbind,
  c(
    lapply(key_terms, extract_term, model = model_1, model_name = "M1"),
    lapply(key_terms, extract_term, model = model_2, model_name = "M2"),
    lapply(key_terms, extract_term, model = model_3, model_name = "M3")
  )
)
coef_table$p_label <- format_p(coef_table$p_value)
coef_table$stars <- stars(coef_table$p_value)
write_table(coef_table, file.path(tables_dir, "ch5_regression_coefficients.csv"))

summary_table <- do.call(
  rbind,
  list(
    model_row(model_1, "M1", "No", "No", "No"),
    model_row(model_2, "M2", "Yes", "Race and driver", "No"),
    model_row(model_3, "M3", "Yes", "Race and driver", "Yes")
  )
)
write_table(summary_table, file.path(tables_dir, "ch5_model_summary.csv"))

vif_table <- calc_vif(pure_dry)
write_table(vif_table, file.path(tables_dir, "ch5_core_predictor_vif.csv"))

diag_table <- data.frame(
  metric = c(
    "RMSE",
    "MAE",
    "Residual mean",
    "Residual sd",
    "Residual q05",
    "Residual median",
    "Residual q95",
    "Max core VIF"
  ),
  value = c(
    sqrt(mean(resid(model_3)^2)),
    mean(abs(resid(model_3))),
    mean(resid(model_3)),
    sd(resid(model_3)),
    as.numeric(quantile(resid(model_3), 0.05)),
    median(resid(model_3)),
    as.numeric(quantile(resid(model_3), 0.95)),
    max(vif_table$vif[is.finite(vif_table$vif)])
  ),
  stringsAsFactors = FALSE
)
write_table(diag_table, file.path(tables_dir, "ch5_model_diagnostics.csv"))

set.seed(20260505)
sample_index <- sample(seq_len(nrow(pure_dry)), min(12000, nrow(pure_dry)))
fitted_sample <- fitted(model_3)[sample_index]
residual_sample <- resid(model_3)[sample_index]

png(file.path(output_figures_dir, "ch5_model_diagnostics.png"), width = 1600, height = 900, res = 160)
par(mfrow = c(1, 2), mar = c(4.5, 4.8, 2.0, 0.8))
plot(
  fitted_sample,
  residual_sample,
  pch = 16,
  cex = 0.35,
  col = adjustcolor("#4E79A7", alpha.f = 0.20),
  xlab = "Fitted value",
  ylab = "Residual",
  main = "Residuals vs fitted"
)
abline(h = 0, lty = 2, col = "gray45")
qqnorm(
  residual_sample,
  pch = 16,
  cex = 0.35,
  col = adjustcolor("#E15759", alpha.f = 0.22),
  main = "Normal Q-Q"
)
qqline(residual_sample, col = "gray45", lty = 2)
dev.off()

file.copy(
  from = file.path(output_figures_dir, "ch5_model_diagnostics.png"),
  to = file.path(latex_figures_dir, "ch5_model_diagnostics.png"),
  overwrite = TRUE
)

cat("Pure dry rows: ", nrow(pure_dry), "\n", sep = "")
cat("Model 3 adjusted R2: ", summary(model_3)$adj.r.squared, "\n", sep = "")
cat("Model 3 residual SE: ", summary(model_3)$sigma, "\n", sep = "")
cat("Tables: ", tables_dir, "\n", sep = "")
cat("Figures: ", output_figures_dir, "\n", sep = "")
