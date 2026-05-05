# Clean the downloaded F1 strategy dataset.
# Run from the project root with:
#   Rscript analysis/R/01_clean_f1_strategy_dataset.R

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- args[grepl("^--file=", args)]
  if (length(file_arg) == 0) {
    return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  }
  script_path <- sub("^--file=", "", file_arg[[1]])
  dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
}

append_step <- function(report, step, rows_removed, rows_remaining) {
  rbind(
    report,
    data.frame(
      step = step,
      rows_removed = as.integer(rows_removed),
      rows_remaining = as.integer(rows_remaining),
      stringsAsFactors = FALSE
    )
  )
}

safe_read_csv <- function(path) {
  tryCatch(
    read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) {
      read.csv(
        path,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        fileEncoding = "UTF-8"
      )
    }
  )
}

script_dir <- get_script_dir()
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = TRUE)

input_path <- file.path(project_root, "data", "raw", "f1_strategy_dataset_v4.csv")
processed_dir <- file.path(project_root, "data", "processed")
output_path <- file.path(processed_dir, "f1_strategy_dataset_v4_clean.csv")
exclusions_path <- file.path(processed_dir, "f1_strategy_dataset_v4_exclusions.csv")
report_path <- file.path(processed_dir, "f1_strategy_dataset_v4_cleaning_report.csv")

if (!file.exists(input_path)) {
  stop("Input file not found: ", input_path)
}

dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

raw_data <- safe_read_csv(input_path)

required_columns <- c(
  "Driver", "LapNumber", "Compound", "Stint", "TyreLife", "Position",
  "LapTime (s)", "Race", "Year", "LapTime_Delta", "Cumulative_Degradation",
  "PitStop", "PitNextLap", "RaceProgress", "Normalized_TyreLife",
  "Position_Change"
)

missing_columns <- setdiff(required_columns, names(raw_data))
if (length(missing_columns) > 0) {
  stop("Missing required columns: ", paste(missing_columns, collapse = ", "))
}

df <- raw_data[, required_columns]
names(df) <- c(
  "driver", "lap_number", "compound", "stint", "tyre_life", "position",
  "lap_time_s", "race", "year", "lap_time_delta", "cumulative_degradation",
  "pit_stop_raw", "pit_next_lap_raw", "race_progress",
  "normalized_tyre_life", "position_change"
)

df$source_line <- seq_len(nrow(df)) + 1L
df$driver <- toupper(trimws(as.character(df$driver)))
df$compound <- toupper(trimws(as.character(df$compound)))
df$race <- trimws(as.character(df$race))

numeric_columns <- c(
  "lap_number", "stint", "tyre_life", "position", "lap_time_s", "year",
  "lap_time_delta", "cumulative_degradation", "pit_stop_raw",
  "pit_next_lap_raw", "race_progress", "normalized_tyre_life",
  "position_change"
)

for (column in numeric_columns) {
  df[[column]] <- suppressWarnings(as.numeric(df[[column]]))
}

integer_columns <- c(
  "lap_number", "stint", "position", "year", "pit_stop_raw",
  "pit_next_lap_raw"
)

for (column in integer_columns) {
  df[[column]] <- as.integer(df[[column]])
}

# Preserve the downloaded pit fields, but add reproducible stint-change flags.
sort_index <- order(df$year, df$race, df$driver, df$lap_number, na.last = TRUE)
sorted <- df[sort_index, ]
same_prev_group <- c(
  FALSE,
  sorted$year[-1] == sorted$year[-nrow(sorted)] &
    sorted$race[-1] == sorted$race[-nrow(sorted)] &
    sorted$driver[-1] == sorted$driver[-nrow(sorted)]
)
same_next_group <- c(
  sorted$year[-1] == sorted$year[-nrow(sorted)] &
    sorted$race[-1] == sorted$race[-nrow(sorted)] &
    sorted$driver[-1] == sorted$driver[-nrow(sorted)],
  FALSE
)
prev_stint <- c(NA_integer_, sorted$stint[-nrow(sorted)])
next_stint <- c(sorted$stint[-1], NA_integer_)

sorted$pit_stop_derived <- as.integer(
  same_prev_group & !is.na(sorted$stint) & !is.na(prev_stint) &
    sorted$stint > prev_stint
)
sorted$pit_next_lap_derived <- as.integer(
  same_next_group & !is.na(sorted$stint) & !is.na(next_stint) &
    next_stint > sorted$stint
)

df$pit_stop_derived <- NA_integer_
df$pit_next_lap_derived <- NA_integer_
df$pit_stop_derived[sort_index] <- sorted$pit_stop_derived
df$pit_next_lap_derived[sort_index] <- sorted$pit_next_lap_derived

report <- data.frame(
  step = "raw_input",
  rows_removed = 0L,
  rows_remaining = nrow(df),
  stringsAsFactors = FALSE
)

df$exclude_reason <- NA_character_
mark_exclusion <- function(condition, reason) {
  condition[is.na(condition)] <- TRUE
  newly_excluded <- condition & is.na(df$exclude_reason)
  df$exclude_reason[newly_excluded] <<- reason
  report <<- append_step(
    report,
    reason,
    sum(newly_excluded),
    sum(is.na(df$exclude_reason))
  )
}

allowed_compounds <- c("SOFT", "MEDIUM", "HARD", "INTERMEDIATE", "WET")

mark_exclusion(
  !grepl("Grand Prix", df$race, fixed = TRUE) |
    grepl("Pre-Season|Testing|Test|Track Session", df$race, ignore.case = TRUE),
  "remove_non_grand_prix_or_testing"
)

mark_exclusion(
  is.na(df$compound) | df$compound == "" | !(df$compound %in% allowed_compounds),
  "remove_invalid_or_missing_compound"
)

required_numeric_missing <- Reduce(
  `|`,
  lapply(numeric_columns, function(column) is.na(df[[column]]))
)

invalid_ranges <- required_numeric_missing |
  df$lap_number < 1 |
  df$stint < 1 |
  df$tyre_life <= 0 |
  df$position < 1 |
  df$position > 20 |
  df$lap_time_s <= 0 |
  df$race_progress < 0 |
  df$race_progress > 1 |
  df$normalized_tyre_life < 0 |
  df$normalized_tyre_life > 1 |
  !(df$pit_stop_raw %in% c(0L, 1L)) |
  !(df$pit_next_lap_raw %in% c(0L, 1L))

mark_exclusion(invalid_ranges, "remove_invalid_numeric_or_range")

mark_exclusion(
  df$lap_time_s > 300,
  "remove_extreme_lap_time_over_300s"
)

clean_data <- df[is.na(df$exclude_reason), ]
excluded_data <- df[!is.na(df$exclude_reason), ]

output_columns <- c(
  "source_line", "year", "race", "driver", "lap_number", "compound", "stint",
  "tyre_life", "position", "lap_time_s", "lap_time_delta",
  "cumulative_degradation", "race_progress", "normalized_tyre_life",
  "position_change", "pit_stop_raw", "pit_next_lap_raw", "pit_stop_derived",
  "pit_next_lap_derived"
)

clean_data <- clean_data[, output_columns]
excluded_data <- excluded_data[, c(output_columns, "exclude_reason")]

write.csv(clean_data, output_path, row.names = FALSE, fileEncoding = "UTF-8")
write.csv(excluded_data, exclusions_path, row.names = FALSE, fileEncoding = "UTF-8")
write.csv(report, report_path, row.names = FALSE, fileEncoding = "UTF-8")

cat("Input rows: ", nrow(df), "\n", sep = "")
cat("Clean rows: ", nrow(clean_data), "\n", sep = "")
cat("Excluded rows: ", nrow(excluded_data), "\n", sep = "")
cat("Clean dataset: ", output_path, "\n", sep = "")
cat("Exclusions audit: ", exclusions_path, "\n", sep = "")
cat("Cleaning report: ", report_path, "\n", sep = "")
