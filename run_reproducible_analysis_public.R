# Reproducible analysis script for the first-day sodium model manuscript
#
# This script is written for public code sharing. It contains no patient-level
# data and does not require editing if the required database exports are placed
# in the private data folder described below.
#
# Local data folder:
#   03_private_data_not_for_upload
#   ../../03_private_data_not_for_upload when run from the original submission archive
#
# Required private files:
#   mimiciv_analysis_dataset_primary.csv
#   eicu_analysis_dataset_external_validation.csv
#   mimiciv_cohort_flow_counts.csv
#   eicu_cohort_flow_counts.csv
#
# Optional private files for monitoring-bias sensitivity analyses:
#   mimiciv_followup_sodium_monitoring_derived.csv
#   eicu_followup_sodium_monitoring_derived.csv
#
# Outputs:
#   04_submission_tables
#   05_submission_figures/PNG
#   05_submission_figures/TIFF
#   05_submission_figures/SVG
#   05_submission_figures/PDF
#   06_supplementary_materials

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pROC)
  library(glmnet)
  library(splines)
})

required_packages <- c("readr", "dplyr", "tidyr", "ggplot2", "pROC", "glmnet", "svglite", "ragg", "scales")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop(
    "Please install the following R packages before running this script: ",
    paste(missing_packages, collapse = ", ")
  )
}

get_script_path <- function() {
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    path <- rstudioapi::getSourceEditorContext()$path
    if (!is.null(path) && nzchar(path)) {
      return(normalizePath(path, winslash = "/", mustWork = TRUE))
    }
  }
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  hit <- grep(file_arg, args, value = TRUE)
  if (length(hit) > 0) {
    return(normalizePath(sub(file_arg, "", hit[1]), winslash = "/", mustWork = TRUE))
  }
  standalone_path <- file.path(getwd(), "run_reproducible_analysis_public.R")
  if (file.exists(standalone_path)) {
    return(normalizePath(standalone_path, winslash = "/", mustWork = TRUE))
  }
  normalizePath(file.path(getwd(), "02_public_code", "R", "run_reproducible_analysis_public.R"),
                winslash = "/", mustWork = FALSE)
}

script_path <- get_script_path()
script_dir <- dirname(script_path)
candidate_archive_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)
standalone_root <- normalizePath(script_dir, winslash = "/", mustWork = FALSE)

archive_root <- if (
  dir.exists(file.path(candidate_archive_root, "03_private_data_not_for_upload")) ||
    dir.exists(file.path(candidate_archive_root, "04_submission_tables"))
) {
  candidate_archive_root
} else {
  standalone_root
}
archive_root <- Sys.getenv("SSIAH_OUTPUT_DIR", unset = archive_root)

data_dir <- Sys.getenv(
  "SSIAH_DATA_DIR",
  unset = file.path(archive_root, "03_private_data_not_for_upload")
)
table_dir <- file.path(archive_root, "04_submission_tables")
png_dir <- file.path(archive_root, "05_submission_figures", "PNG")
tiff_dir <- file.path(archive_root, "05_submission_figures", "TIFF")
svg_dir <- file.path(archive_root, "05_submission_figures", "SVG")
pdf_dir <- file.path(archive_root, "05_submission_figures", "PDF")
supp_dir <- file.path(archive_root, "06_supplementary_materials")

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tiff_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(svg_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

# Keep previous files; only named outputs from this run are replaced.

message("Archive root: ", archive_root)
message("Private data folder: ", normalizePath(data_dir, winslash = "/", mustWork = FALSE))

read_private_csv <- function(filename, required = TRUE, fallback_dirs = character()) {
  candidates <- c(file.path(data_dir, filename), file.path(fallback_dirs, filename))
  path <- candidates[file.exists(candidates)][1]
  if (is.na(path)) {
    if (required) {
      stop("Missing required CSV: ", paste(candidates, collapse = " OR "))
    }
    message("Optional CSV not found; skipping: ", paste(candidates, collapse = " OR "))
    return(NULL)
  }
  headers <- names(readr::read_csv(path, n_max = 0, show_col_types = FALSE))
  ids <- intersect(c("person_id", "encounter_id", "icu_stay_id"), headers)
  id_types <- setNames(lapply(ids, function(x) col_character()), ids)
  specification <- do.call(cols, c(id_types, list(.default = col_guess())))
  readr::read_csv(path, show_col_types = FALSE, col_types = specification)
}

cohort_palette <- c(
  "MIMIC temporal model-selection" = "#4477AA",
  "MIMIC out-of-time validation" = "#EE7733",
  "eICU external validation" = "#228833"
)

strategy_palette <- c(
  "Model" = "#CC6677",
  "Treat all" = "#555555",
  "Treat none" = "#999999"
)

analysis_bootstrap_n <- 500
eicu_cluster_bootstrap_n <- 500

theme_submission_figure <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5, colour = "black"),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 0.7),
      legend.key.width = grid::unit(10, "pt"),
      legend.key.height = grid::unit(7, "pt"),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size - 0.2, face = "bold"),
      panel.spacing.x = grid::unit(18, "pt"),
      panel.grid = element_blank(),
      plot.margin = margin(6, 6, 6, 6)
    )
}

save_plot <- function(plot, filename, width, height, tiff_dpi = 600) {
  print(plot)
  ggsave(file.path(png_dir, paste0(filename, ".png")), plot, width = width, height = height, dpi = 300, bg = "white")
  svglite::svglite(file.path(svg_dir, paste0(filename, ".svg")), width = width, height = height, bg = "white")
  print(plot)
  grDevices::dev.off()
  grDevices::cairo_pdf(file.path(pdf_dir, paste0(filename, ".pdf")), width = width, height = height, family = "sans", bg = "white")
  print(plot)
  grDevices::dev.off()
  ggsave(
    file.path(tiff_dir, paste0(filename, ".tiff")),
    plot,
    width = width,
    height = height,
    dpi = tiff_dpi,
    bg = "white",
    compression = "lzw"
  )
}

show_table <- function(table_object, table_title) {
  message("\n", table_title)
  print(table_object, n = Inf, width = Inf)
  if (interactive() && requireNamespace("utils", quietly = TRUE)) {
    utils::View(table_object, title = table_title)
  }
}

# Figure 1 intentionally follows a conventional cohort-derivation layout used
# in database studies: retained cohort counts are shown in the main vertical
# flow, while excluded counts are shown in right-side boxes.

clip_prob <- function(x) pmin(pmax(x, 1e-6), 1 - 1e-6)

calc_auprc <- function(obs, prob) {
  if (length(obs) != length(prob) || anyNA(obs) || any(!is.finite(prob)) ||
      any(!obs %in% c(0, 1))) stop("Invalid observations or probabilities")
  if (sum(obs) == 0) return(NA_real_)
  # Average precision at distinct thresholds; ties enter the risk set together.
  ord <- order(prob, decreasing = TRUE)
  y <- obs[ord]
  ends <- cumsum(rle(prob[ord])$lengths)
  tp <- cumsum(y)[ends]
  precision <- tp / ends
  recall <- tp / sum(y)
  recall_prev <- c(0, recall[-length(recall)])
  sum((recall - recall_prev) * precision)
}

risk_roc <- function(obs, prob, ...) {
  pROC::roc(obs, prob, levels = c(0, 1), direction = "<", quiet = TRUE, ...)
}

calc_calibration <- function(obs, prob) {
  prob <- clip_prob(prob)
  logit_p <- qlogis(prob)
  intercept_fit <- glm(obs ~ 1 + offset(logit_p), family = binomial())
  slope_fit <- glm(obs ~ logit_p, family = binomial())
  intercept_est <- unname(coef(intercept_fit)[1])
  intercept_se <- unname(coef(summary(intercept_fit))[1, 2])
  slope_est <- unname(coef(slope_fit)[2])
  slope_se <- if (nrow(coef(summary(slope_fit))) >= 2) unname(coef(summary(slope_fit))[2, 2]) else NA_real_
  tibble(
    calibration_intercept = intercept_est,
    calibration_intercept_low = intercept_est - 1.96 * intercept_se,
    calibration_intercept_high = intercept_est + 1.96 * intercept_se,
    calibration_slope = slope_est,
    calibration_slope_low = slope_est - 1.96 * slope_se,
    calibration_slope_high = slope_est + 1.96 * slope_se
  )
}

bootstrap_ci <- function(obs, prob, fn, n_boot = analysis_bootstrap_n, seed = 20260430) {
  set.seed(seed)
  n <- length(obs)
  vals <- replicate(n_boot, {
    idx <- sample.int(n, n, replace = TRUE)
    if (length(unique(obs[idx])) < 2) {
      NA_real_
    } else {
      fn(obs[idx], prob[idx])
    }
  })
  quantile(vals, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)
}

cluster_bootstrap_ci <- function(df, obs_col, prob_col, cluster_col, fn, n_boot = eicu_cluster_bootstrap_n, seed = 20260716) {
  set.seed(seed)
  clusters <- unique(df[[cluster_col]])
  vals <- replicate(n_boot, {
    sampled_clusters <- sample(clusters, length(clusters), replace = TRUE)
    boot_df <- bind_rows(lapply(sampled_clusters, function(cluster_id) {
      df[df[[cluster_col]] == cluster_id, , drop = FALSE]
    }))
    if (length(unique(boot_df[[obs_col]])) < 2) {
      NA_real_
    } else {
      tryCatch(fn(boot_df[[obs_col]], boot_df[[prob_col]]), error = function(e) NA_real_)
    }
  })
  quantile(vals, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)
}

summarise_predictions <- function(obs, prob, model, cohort) {
  roc_obj <- risk_roc(obs, prob)
  roc_ci <- as.numeric(pROC::ci.auc(roc_obj))
  auprc <- calc_auprc(obs, prob)
  auprc_ci <- bootstrap_ci(obs, prob, calc_auprc, seed = 20260430 + nchar(model) + nchar(cohort))
  brier <- mean((prob - obs) ^ 2)
  brier_ci <- bootstrap_ci(obs, prob, function(y, p) mean((p - y) ^ 2), seed = 20260431 + nchar(model) + nchar(cohort))
  calib <- calc_calibration(obs, prob)
  tibble(
    model = model,
    cohort = cohort,
    n = length(obs),
    events = sum(obs),
    event_rate = mean(obs),
    mean_predicted_risk = mean(prob),
    observed_expected_ratio = mean(obs) / mean(prob),
    auroc = as.numeric(pROC::auc(roc_obj)),
    auroc_low = roc_ci[1],
    auroc_high = roc_ci[3],
    auprc = auprc,
    auprc_low = auprc_ci[1],
    auprc_high = auprc_ci[2],
    brier_score = brier,
    brier_low = brier_ci[1],
    brier_high = brier_ci[2]
  ) %>%
    bind_cols(calib)
}

threshold_metrics <- function(obs, prob, cohort, thresholds = c(0.05, 0.10, 0.15, 0.20)) {
  bind_rows(lapply(thresholds, function(th) {
    pred <- as.integer(prob >= th)
    tp <- sum(pred == 1 & obs == 1)
    tn <- sum(pred == 0 & obs == 0)
    fp <- sum(pred == 1 & obs == 0)
    fn <- sum(pred == 0 & obs == 1)
    tibble(
      cohort = cohort,
      threshold = th,
      sensitivity = tp / (tp + fn),
      specificity = tn / (tn + fp),
      ppv = ifelse(tp + fp == 0, NA_real_, tp / (tp + fp)),
      npv = ifelse(tn + fn == 0, NA_real_, tn / (tn + fn)),
      alerts_per_100_patients = 100 * mean(pred == 1),
      events_captured_n = tp,
      events_total_n = tp + fn,
      events_captured_percent = 100 * tp / (tp + fn)
    )
  }))
}

sodium_threshold_comparison <- function(df, coefficients, fixed_cutoffs = 140:145,
                                       risk_cutoffs = c(0.05, 0.10, 0.15, 0.20)) {
  # Descriptive cutoffs only: do not optimize them against evaluation outcomes.
  intercept <- unname(coefficients[1])
  slope <- unname(coefficients[2])
  stopifnot(is.finite(intercept), is.finite(slope), slope > 0,
            all(is.finite(df$sodium_last_24h)), all(df$observed %in% c(0, 1)))
  expected <- plogis(intercept + slope * df$sodium_last_24h)
  stopifnot(max(abs(expected - df$predicted_probability)) < 1e-12)
  alert_counts <- function(cutoff) {
    alert <- df$sodium_last_24h >= cutoff
    tp <- sum(alert & df$observed == 1)
    fp <- sum(alert & df$observed == 0)
    tn <- sum(!alert & df$observed == 0)
    fn <- sum(!alert & df$observed == 1)
    ratio <- function(a, b) if (b > 0) a / b else NA_real_
    tibble(n = nrow(df), events = sum(df$observed), tp = tp, fp = fp, tn = tn, fn = fn,
           sensitivity = ratio(tp, tp + fn), specificity = ratio(tn, tn + fp),
           ppv = ratio(tp, tp + fp), npv = ratio(tn, tn + fn),
           alerts_n = tp + fp, alerts_per_100 = 100 * mean(alert),
           events_captured_n = tp)
  }
  fixed <- bind_rows(lapply(fixed_cutoffs, function(cutoff) {
    bind_cols(tibble(sodium_cutoff_mmol_l = cutoff, comparison = ">=",
                     corresponding_original_model_risk = plogis(intercept + slope * cutoff)),
              alert_counts(cutoff))
  }))
  mapping <- bind_rows(lapply(risk_cutoffs, function(risk) {
    cutoff <- (qlogis(risk) - intercept) / slope
    discordant <- sum((df$predicted_probability >= risk) != (df$sodium_last_24h >= cutoff))
    stopifnot(discordant == 0L)
    bind_cols(tibble(risk_threshold = risk, equivalent_sodium_cutoff_mmol_l = cutoff,
                     discordant_alerts_n = discordant), alert_counts(cutoff))
  }))
  ranking <- tibble(n = nrow(df), events = sum(df$observed),
                    raw_sodium_auroc = as.numeric(pROC::auc(risk_roc(df$observed, df$sodium_last_24h))),
                    model_auroc = as.numeric(pROC::auc(risk_roc(df$observed, df$predicted_probability))),
                    raw_sodium_ap = calc_auprc(df$observed, df$sodium_last_24h),
                    model_ap = calc_auprc(df$observed, df$predicted_probability))
  stopifnot(abs(ranking$raw_sodium_auroc - ranking$model_auroc) < 1e-12,
            abs(ranking$raw_sodium_ap - ranking$model_ap) < 1e-12)
  list(fixed = fixed, mapping = mapping, ranking = ranking)
}

make_dca_df <- function(obs, prob, cohort_label, thresholds = seq(0.01, 0.30, by = 0.01)) {
  n <- length(obs)
  prevalence <- mean(obs)
  model_df <- bind_rows(lapply(thresholds, function(th) {
    pred <- as.integer(prob >= th)
    tp <- sum(pred == 1 & obs == 1)
    fp <- sum(pred == 1 & obs == 0)
    tibble(threshold = th, strategy = "Model", net_benefit = tp / n - fp / n * th / (1 - th))
  }))
  all_df <- tibble(
    threshold = thresholds,
    strategy = "Treat all",
    net_benefit = prevalence - (1 - prevalence) * thresholds / (1 - thresholds)
  )
  none_df <- tibble(threshold = thresholds, strategy = "Treat none", net_benefit = 0)
  bind_rows(model_df, all_df, none_df) %>% mutate(cohort = cohort_label)
}

make_calibration_bins <- function(obs, prob, n_bins = 10) {
  breaks <- unique(as.numeric(quantile(prob, seq(0, 1, length.out = n_bins + 1))))
  groups <- if (length(breaks) < 2) rep(1L, length(prob)) else
    cut(prob, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  tibble(observed = obs, predicted = prob) %>%
    mutate(bin = groups) %>%
    group_by(bin) %>%
    summarise(
      n = n(),
      mean_predicted = mean(predicted),
      mean_observed = mean(observed),
      .groups = "drop"
    )
}

impute_medians <- function(df, vars, medians) {
  out <- df
  for (v in vars) {
    idx <- is.na(out[[v]])
    if (any(idx)) {
      out[[v]][idx] <- medians[[v]]
    }
  }
  out
}

format_median_iqr <- function(x, digits = 2) {
  fmt <- paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]")
  sprintf(fmt, median(x, na.rm = TRUE), quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
}

format_n_percent <- function(x) {
  sprintf("%d (%.1f)", sum(x == 1, na.rm = TRUE), 100 * mean(x == 1, na.rm = TRUE))
}

predictor_vars <- c(
  "age", "sex_male", "admission_weight", "sofa_24h", "gcs_min_24h",
  "map_min_24h", "map_mean_24h", "heart_rate_max_24h", "resp_rate_mean_24h",
  "temp_max_24h", "spo2_min_24h", "urine_output_24h", "net_fluid_balance_24h",
  "crrt_any_24h", "diuretic_any_24h", "mechanical_ventilation_24h",
  "vasopressor_any_24h", "sodium_first_24h", "sodium_max_24h", "sodium_delta_24h",
  "chloride_first_24h", "potassium_first_24h", "bicarbonate_first_24h",
  "creatinine_first_24h", "creatinine_max_24h", "bun_first_24h",
  "lactate_first_24h", "lactate_max_24h", "platelet_min_24h", "bilirubin_max_24h",
  "glucose_max_24h", "wbc_max_24h", "albumin_first_24h"
)

outcome_var <- "iah_24_72h_flag"
sodium_vars <- c("sodium_first_24h", "sodium_max_24h", "sodium_delta_24h")
sodium_last_var <- "sodium_last_24h"
sodium_n_var <- "sodium_n_24h"
timing_vars <- c("sodium_last_time_24h_hour", "first_iah_time_24_72h_hour", "prediction_to_iah_hours")

mimic <- read_private_csv("mimiciv_analysis_dataset_primary.csv")
eicu <- read_private_csv("eicu_analysis_dataset_external_validation.csv")
mimic_flow <- read_private_csv("mimiciv_cohort_flow_counts.csv", fallback_dirs = table_dir)
eicu_flow <- read_private_csv("eicu_cohort_flow_counts.csv", fallback_dirs = table_dir)
mimic_monitor <- read_private_csv("mimiciv_followup_sodium_monitoring_derived.csv", required = FALSE)
eicu_monitor <- read_private_csv("eicu_followup_sodium_monitoring_derived.csv", required = FALSE)

check_required_columns <- function(df, cols, name) {
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0) {
    stop(name, " is missing required columns: ", paste(missing_cols, collapse = ", "))
  }
}

check_required_columns(mimic, c("source_db", "person_id", "encounter_id", "icu_stay_id", "time_split", outcome_var, predictor_vars, sodium_last_var, sodium_n_var, timing_vars, "full_followup_72h_flag"), "MIMIC dataset")
check_required_columns(eicu, c("source_db", "person_id", "encounter_id", "icu_stay_id", outcome_var, predictor_vars, sodium_last_var, sodium_n_var, timing_vars, "full_followup_72h_flag"), "eICU dataset")

mimic <- mimic %>%
  mutate(across(all_of(c(outcome_var, predictor_vars, sodium_last_var, sodium_n_var, timing_vars, "full_followup_72h_flag")), as.numeric),
         time_split = as.character(time_split))
eicu <- eicu %>%
  mutate(across(all_of(c(outcome_var, predictor_vars, sodium_last_var, sodium_n_var, timing_vars, "full_followup_72h_flag")), as.numeric))

add_sodium_tracking <- function(df) {
  out <- df
  if ("sodium_last_24h" %in% names(out)) {
    out$sodium_last_24h <- as.numeric(out$sodium_last_24h)
    out$sodium_last_24h_source <- "source_sql"
  } else {
    out$sodium_last_24h <- ifelse(
      is.na(out$sodium_delta_24h),
      out$sodium_first_24h,
      out$sodium_first_24h + out$sodium_delta_24h
    )
    out$sodium_last_24h_source <- "derived_from_first_plus_delta"
  }
  if ("sodium_n_24h" %in% names(out)) {
    out$sodium_n_24h <- as.numeric(out$sodium_n_24h)
    out$sodium_n_24h_source <- "source_sql"
  } else {
    out$sodium_n_24h <- ifelse(is.na(out$sodium_delta_24h), 1, 2)
    out$sodium_n_24h_source <- "inferred_minimum_from_delta_availability"
  }
  out$sodium_delta_missing_24h <- as.integer(is.na(out$sodium_delta_24h))
  out
}

mimic <- add_sodium_tracking(mimic)
eicu <- add_sodium_tracking(eicu)

validate_cohort <- function(df, label) {
  if (anyNA(df$icu_stay_id) || anyDuplicated(df$icu_stay_id)) stop(label, ": duplicate or missing ICU identifiers")
  if (anyNA(df[[outcome_var]]) || any(!df[[outcome_var]] %in% c(0, 1))) stop(label, ": invalid outcome")
  if (anyNA(df$sodium_last_24h) || any(df$sodium_last_24h <= 0 | df$sodium_last_24h > 145)) stop(label, ": invalid baseline sodium")
  if (anyNA(df$sodium_last_time_24h_hour) || any(df$sodium_last_time_24h_hour < 0 | df$sodium_last_time_24h_hour > 24)) stop(label, ": predictor outside landmark")
  event <- df[[outcome_var]] == 1
  if (anyNA(df$first_iah_time_24_72h_hour[event]) || any(df$first_iah_time_24_72h_hour[event] <= 24 | df$first_iah_time_24_72h_hour[event] > 72)) stop(label, ": event outside outcome window")
}
validate_cohort(mimic, "MIMIC")
validate_cohort(eicu, "eICU")
if (anyDuplicated(mimic$person_id)) stop("MIMIC patients must be unique across temporal cohorts")
if (anyNA(mimic$time_split) || any(!mimic$time_split %in% c("train", "internal_temporal_val", "out_of_time_val"))) stop("Unrecognized MIMIC temporal split")

train <- mimic %>% filter(time_split == "train")
internal <- mimic %>% filter(time_split == "internal_temporal_val")
oot <- mimic %>% filter(time_split == "out_of_time_val")
development <- bind_rows(train, internal)

zero_var <- predictor_vars[sapply(train[predictor_vars], function(x) length(unique(x[!is.na(x)])) <= 1)]
model_vars <- setdiff(predictor_vars, zero_var)
non_sodium_vars <- setdiff(model_vars, sodium_vars)

train_medians_all <- sapply(train[model_vars], median, na.rm = TRUE)
train_medians_sodium <- sapply(train[sodium_vars], median, na.rm = TRUE)
train_medians_last_sodium <- sapply(train[sodium_last_var], median, na.rm = TRUE)
train_medians_max_sodium <- sapply(train["sodium_max_24h"], median, na.rm = TRUE)
train_medians_first_last_sodium <- sapply(train[c("sodium_first_24h", sodium_last_var)], median, na.rm = TRUE)
train_medians_non_sodium <- sapply(train[non_sodium_vars], median, na.rm = TRUE)

train_all <- impute_medians(train, model_vars, train_medians_all)
train_sodium <- impute_medians(train, sodium_vars, train_medians_sodium)
train_last_sodium <- impute_medians(train, sodium_last_var, train_medians_last_sodium)
train_max_sodium <- impute_medians(train, "sodium_max_24h", train_medians_max_sodium)
train_first_last_sodium <- impute_medians(train, c("sodium_first_24h", sodium_last_var), train_medians_first_last_sodium)
train_non_sodium <- impute_medians(train, non_sodium_vars, train_medians_non_sodium)

development_medians_last_sodium <- sapply(development[sodium_last_var], median, na.rm = TRUE)
development_last_sodium <- impute_medians(development, sodium_last_var, development_medians_last_sodium)

set.seed(20260430)
sodium_fit <- glm(
  iah_24_72h_flag ~ sodium_first_24h + sodium_max_24h + sodium_delta_24h,
  data = train_sodium,
  family = binomial()
)

last_sodium_fit <- glm(
  iah_24_72h_flag ~ sodium_last_24h,
  data = train_last_sodium,
  family = binomial()
)

locked_last_sodium_fit <- glm(
  iah_24_72h_flag ~ sodium_last_24h,
  data = development_last_sodium,
  family = binomial()
)

max_sodium_fit <- glm(
  iah_24_72h_flag ~ sodium_max_24h,
  data = train_max_sodium,
  family = binomial()
)

first_last_sodium_fit <- glm(
  iah_24_72h_flag ~ sodium_first_24h + sodium_last_24h,
  data = train_first_last_sodium,
  family = binomial()
)

fit_fold_local_lasso <- function(df, vars, seed = 20260926) {
  set.seed(seed)
  folds <- integer(nrow(df))
  for (value in c(0, 1)) {
    idx <- which(df[[outcome_var]] == value)
    folds[idx] <- sample(rep(1:5, length.out = length(idx)))
  }
  lambda <- 10 ^ seq(0, -4, length.out = 100)
  fold_auc <- matrix(NA_real_, nrow = 5, ncol = length(lambda))
  for (k in 1:5) {
    analysis <- df[folds != k, , drop = FALSE]
    assessment <- df[folds == k, , drop = FALSE]
    medians <- sapply(analysis[vars], median, na.rm = TRUE)
    if (any(!is.finite(medians))) stop("All-missing predictor in a CV analysis fold")
    x <- as.matrix(impute_medians(analysis, vars, medians)[vars])
    x_val <- as.matrix(impute_medians(assessment, vars, medians)[vars])
    fit <- glmnet(x, analysis[[outcome_var]], family = "binomial", alpha = 1,
                  standardize = TRUE, lambda = lambda)
    pred <- predict(fit, newx = x_val, s = lambda, type = "response")
    fold_auc[k, ] <- apply(pred, 2, function(p) as.numeric(pROC::auc(risk_roc(assessment[[outcome_var]], p))))
  }
  means <- colMeans(fold_auc)
  se <- apply(fold_auc, 2, sd) / sqrt(5)
  best <- which.max(means)
  selected <- which(means >= means[best] - se[best])[1]
  medians <- sapply(df[vars], median, na.rm = TRUE)
  fit <- glmnet(as.matrix(impute_medians(df, vars, medians)[vars]), df[[outcome_var]],
                family = "binomial", alpha = 1, standardize = TRUE, lambda = lambda)
  list(fit = fit, lambda = lambda[selected], fold_id = folds,
       cv = tibble(lambda = lambda, mean_auc = means, se_auc = se))
}
expanded_lasso_fit <- fit_fold_local_lasso(train, model_vars)
non_sodium_fit <- fit_fold_local_lasso(train, non_sodium_vars)
write_csv(expanded_lasso_fit$cv, file.path(supp_dir, "supp_lasso_fold_local_cv.csv"))

predict_sodium <- function(df) {
  df_i <- impute_medians(df, sodium_vars, train_medians_sodium)
  as.numeric(predict(sodium_fit, newdata = df_i, type = "response"))
}

predict_last_sodium <- function(df) {
  df_i <- impute_medians(df, sodium_last_var, train_medians_last_sodium)
  as.numeric(predict(last_sodium_fit, newdata = df_i, type = "response"))
}

predict_locked_last_sodium <- function(df) {
  df_i <- impute_medians(df, sodium_last_var, development_medians_last_sodium)
  as.numeric(predict(locked_last_sodium_fit, newdata = df_i, type = "response"))
}

predict_max_sodium <- function(df) {
  df_i <- impute_medians(df, "sodium_max_24h", train_medians_max_sodium)
  as.numeric(predict(max_sodium_fit, newdata = df_i, type = "response"))
}

predict_first_last_sodium <- function(df) {
  df_i <- impute_medians(df, c("sodium_first_24h", sodium_last_var), train_medians_first_last_sodium)
  as.numeric(predict(first_last_sodium_fit, newdata = df_i, type = "response"))
}

predict_lasso <- function(df) {
  df_i <- impute_medians(df, model_vars, train_medians_all)
  as.numeric(predict(expanded_lasso_fit$fit, newx = as.matrix(df_i[model_vars]), s = expanded_lasso_fit$lambda, type = "response"))
}

predict_non_sodium <- function(df) {
  df_i <- impute_medians(df, non_sodium_vars, train_medians_non_sodium)
  as.numeric(predict(non_sodium_fit$fit, newx = as.matrix(df_i[non_sodium_vars]), s = non_sodium_fit$lambda, type = "response"))
}

cohorts <- list(
  "MIMIC temporal model-selection" = internal,
  "MIMIC out-of-time validation" = oot,
  "eICU external validation" = eicu
)

prediction_frames <- bind_rows(lapply(names(cohorts), function(cohort_name) {
  df <- cohorts[[cohort_name]]
  tibble(
    cohort = cohort_name,
    source_db = df$source_db,
    icu_stay_id = df$icu_stay_id,
    observed = df[[outcome_var]],
    hospital_id = if ("hospital_id" %in% names(df)) df$hospital_id else NA_real_,
    primary_first_day_sodium = predict_sodium(df),
    last_sodium_logistic = predict_last_sodium(df),
    maximum_sodium_logistic = predict_max_sodium(df),
    first_last_sodium_logistic = predict_first_last_sodium(df),
    expanded_lasso = predict_lasso(df),
    non_sodium_lasso = predict_non_sodium(df)
  ) %>%
    pivot_longer(
      cols = c(
        primary_first_day_sodium,
        last_sodium_logistic,
        maximum_sodium_logistic,
        first_last_sodium_logistic,
        expanded_lasso,
        non_sodium_lasso
      ),
      names_to = "model",
      values_to = "predicted_probability"
    )
}))

performance_table <- bind_rows(lapply(
  split(prediction_frames, list(prediction_frames$cohort, prediction_frames$model), drop = TRUE),
  function(df) summarise_predictions(df$observed, df$predicted_probability, unique(df$model), unique(df$cohort))
))

model_labels <- c(
  primary_first_day_sodium = "Three-variable first-day sodium model",
  last_sodium_logistic = "Primary last sodium model",
  maximum_sodium_logistic = "Maximum sodium alone",
  first_last_sodium_logistic = "First + last sodium",
  expanded_lasso = "Expanded lasso",
  non_sodium_lasso = "Non-sodium lasso"
)

performance_table_public <- performance_table %>%
  mutate(model_label = unname(model_labels[model])) %>%
  select(model_label, everything())
write_csv(performance_table_public, file.path(supp_dir, "supp_table7_sodium_incremental_model_performance.csv"))

locked_eval_cohorts <- list(
  "MIMIC out-of-time validation" = oot,
  "eICU external validation" = eicu
)

primary_pred <- bind_rows(lapply(names(locked_eval_cohorts), function(cohort_name) {
  df <- locked_eval_cohorts[[cohort_name]]
  tibble(
    cohort = cohort_name,
    source_db = df$source_db,
    person_id = as.character(df$person_id),
    encounter_id = as.character(df$encounter_id),
    icu_stay_id = df$icu_stay_id,
    observed = df[[outcome_var]],
    hospital_id = if ("hospital_id" %in% names(df)) df$hospital_id else NA_real_,
    sodium_last_24h = df$sodium_last_24h,
    sodium_last_time_24h_hour = df$sodium_last_time_24h_hour,
    first_iah_time_24_72h_hour = df$first_iah_time_24_72h_hour,
    prediction_to_iah_hours = df$prediction_to_iah_hours,
    predicted_probability = predict_locked_last_sodium(df)
  )
}))

locked_performance_table <- bind_rows(lapply(
  split(primary_pred, primary_pred$cohort),
  function(df) summarise_predictions(df$observed, df$predicted_probability, "locked_refitted_last_sodium", unique(df$cohort))
))

cohort_order <- c(
  "MIMIC temporal model-selection",
  "MIMIC out-of-time validation",
  "eICU external validation"
)
cohort_short_labels <- c(
  "MIMIC temporal model-selection" = "MIMIC model-selection",
  "MIMIC out-of-time validation" = "Later MIMIC evaluation",
  "eICU external validation" = "eICU cross-database evaluation"
)

table2 <- locked_performance_table %>%
  mutate(cohort = factor(cohort, levels = cohort_order)) %>%
  arrange(cohort) %>%
  transmute(
    Cohort = as.character(cohort),
    N = n,
    Events = events,
    `Event rate (%)` = sprintf("%.2f", event_rate * 100),
    `Mean predicted risk (%)` = sprintf("%.2f", mean_predicted_risk * 100),
    `O/E ratio` = sprintf("%.2f", observed_expected_ratio),
    `AUROC (95% CI)` = sprintf("%.3f (%.3f-%.3f)", auroc, auroc_low, auroc_high),
    `AUPRC (95% CI)` = sprintf("%.3f (%.3f-%.3f)", auprc, auprc_low, auprc_high),
    `Brier score (95% CI)` = sprintf("%.3f (%.3f-%.3f)", brier_score, brier_low, brier_high),
    `Calibration intercept (95% CI)` = sprintf("%.3f (%.3f-%.3f)", calibration_intercept, calibration_intercept_low, calibration_intercept_high),
    `Calibration slope (95% CI)` = sprintf("%.3f (%.3f-%.3f)", calibration_slope, calibration_slope_low, calibration_slope_high)
  )
write_csv(table2, file.path(table_dir, "table2_final_model_performance.csv"))
show_table(table2, "Table 2. Performance of the refitted last-sodium model in temporal and cross-database evaluation.")
threshold_table <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  threshold_metrics(df$observed, df$predicted_probability, unique(df$cohort))
})) %>%
  mutate(cohort = factor(cohort, levels = cohort_order)) %>%
  arrange(cohort, threshold)
write_csv(threshold_table, file.path(supp_dir, "supp_table8_clinical_threshold_metrics.csv"))

# The probability model preserves sodium ranking. These tables describe its
# relationship to simple sodium alerts, not an incremental-value hypothesis test.
sodium_comparisons <- lapply(split(primary_pred, primary_pred$cohort), function(df) {
  sodium_threshold_comparison(df, coef(locked_last_sodium_fit))
})
fixed_sodium_table <- bind_rows(lapply(sodium_comparisons, `[[`, "fixed"), .id = "cohort")
risk_to_sodium_table <- bind_rows(lapply(sodium_comparisons, `[[`, "mapping"), .id = "cohort")
sodium_ranking_table <- bind_rows(lapply(sodium_comparisons, `[[`, "ranking"), .id = "cohort")
write_csv(fixed_sodium_table, file.path(supp_dir, "supp_table22_fixed_sodium_thresholds.csv"))
write_csv(risk_to_sodium_table, file.path(supp_dir, "supp_table23_probability_to_sodium_thresholds.csv"))
write_csv(sodium_ranking_table, file.path(supp_dir, "supp_table24_raw_sodium_ranking_equivalence.csv"))
show_table(fixed_sodium_table, "Fixed last-sodium cutoffs (descriptive, not treatment thresholds)")
show_table(risk_to_sodium_table, "Exact probability-to-sodium cutoff mapping")
show_table(sodium_ranking_table, "Raw sodium and logistic model ranking equivalence")

sodium_availability <- bind_rows(lapply(list(
  `MIMIC train` = train,
  `MIMIC temporal model-selection` = internal,
  `MIMIC out-of-time validation` = oot,
  `eICU external validation` = eicu
), function(df) {
  tibble(
    n = nrow(df),
    events = sum(df[[outcome_var]], na.rm = TRUE),
    sodium_measurements_24h_median_iqr = format_median_iqr(df$sodium_n_24h, digits = 0),
    one_sodium_measurement_24h_n = sum(df$sodium_n_24h == 1, na.rm = TRUE),
    one_sodium_measurement_24h_percent = round(100 * mean(df$sodium_n_24h == 1, na.rm = TRUE), 1),
    sodium_delta_missing_n = sum(is.na(df$sodium_delta_24h)),
    sodium_delta_missing_percent = round(100 * mean(is.na(df$sodium_delta_24h)), 1),
    sodium_n_source = paste(unique(df$sodium_n_24h_source), collapse = "; "),
    sodium_last_source = paste(unique(df$sodium_last_24h_source), collapse = "; ")
  )
}), .id = "cohort") %>%
  mutate(training_median_sodium_delta_imputed = unname(train_medians_sodium["sodium_delta_24h"]))
write_csv(sodium_availability, file.path(supp_dir, "supp_table14_first_day_sodium_measurement_availability.csv"))

prediction_horizon_summary <- bind_rows(lapply(list(
  `MIMIC train` = train,
  `MIMIC temporal model-selection` = internal,
  `MIMIC out-of-time validation` = oot,
  `eICU external validation` = eicu
), function(df) {
  event_df <- df %>% filter(.data[[outcome_var]] == 1)
  tibble(
    n = nrow(df),
    events = sum(df[[outcome_var]], na.rm = TRUE),
    last_sodium_time_from_icu_admission_h_median_iqr = format_median_iqr(df$sodium_last_time_24h_hour),
    last_sodium_measured_18_24h_n = sum(df$sodium_last_time_24h_hour >= 18 & df$sodium_last_time_24h_hour <= 24, na.rm = TRUE),
    last_sodium_measured_18_24h_percent = round(100 * mean(df$sodium_last_time_24h_hour >= 18 & df$sodium_last_time_24h_hour <= 24, na.rm = TRUE), 1),
    first_hypernatremia_time_from_icu_admission_h_median_iqr = if (nrow(event_df) > 0) format_median_iqr(event_df$first_iah_time_24_72h_hour) else NA_character_,
    predictor_to_first_hypernatremia_h_median_iqr = if (nrow(event_df) > 0) format_median_iqr(event_df$prediction_to_iah_hours) else NA_character_,
    events_with_first_hypernatremia_within_6h_after_landmark_n = sum(event_df$first_iah_time_24_72h_hour <= 30, na.rm = TRUE),
    events_with_first_hypernatremia_within_6h_after_landmark_percent = if (nrow(event_df) > 0) round(100 * mean(event_df$first_iah_time_24_72h_hour <= 30, na.rm = TRUE), 1) else NA_real_,
    events_with_predictor_to_event_interval_lt_6h_n = sum(event_df$prediction_to_iah_hours < 6, na.rm = TRUE),
    events_with_predictor_to_event_interval_lt_6h_percent = if (nrow(event_df) > 0) round(100 * mean(event_df$prediction_to_iah_hours < 6, na.rm = TRUE), 1) else NA_real_
  )
}), .id = "cohort")
write_csv(prediction_horizon_summary, file.path(supp_dir, "supp_table17_prediction_horizon_summary.csv"))

make_interval_sensitivity <- function(df, analysis_label, filter_expr) {
  sens_df <- df %>% filter({{ filter_expr }})
  if (nrow(sens_df) == 0 || length(unique(sens_df$observed)) < 2) {
    return(tibble())
  }
  summarise_predictions(
    sens_df$observed,
    sens_df$predicted_probability,
    analysis_label,
    unique(sens_df$cohort)
  ) %>%
    mutate(
      excluded_events = sum(df$observed == 1) - sum(sens_df$observed == 1),
      retained_n = nrow(sens_df),
      retained_events = sum(sens_df$observed)
    )
}

minimum_interval_sensitivity <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  bind_rows(
    make_interval_sensitivity(
      df,
      "exclude_events_within_6h_after_landmark",
      !(observed == 1 & first_iah_time_24_72h_hour <= 30)
    ),
    make_interval_sensitivity(
      df,
      "require_predictor_to_event_interval_at_least_6h",
      !(observed == 1 & prediction_to_iah_hours < 6)
    )
  )
}))
write_csv(minimum_interval_sensitivity, file.path(supp_dir, "supp_table18_minimum_prediction_interval_sensitivity.csv"))

eicu_primary_pred <- primary_pred %>%
  filter(cohort == "eICU external validation", !is.na(hospital_id))

if (nrow(eicu_primary_pred) > 0 && length(unique(eicu_primary_pred$hospital_id)) > 1) {
  eicu_cluster_bootstrap <- tibble(
    metric = c("AUROC", "AUPRC", "Brier score", "Calibration intercept", "Calibration slope"),
    estimate = c(
      as.numeric(pROC::auc(risk_roc(eicu_primary_pred$observed, eicu_primary_pred$predicted_probability))),
      calc_auprc(eicu_primary_pred$observed, eicu_primary_pred$predicted_probability),
      mean((eicu_primary_pred$predicted_probability - eicu_primary_pred$observed) ^ 2),
      calc_calibration(eicu_primary_pred$observed, eicu_primary_pred$predicted_probability)$calibration_intercept,
      calc_calibration(eicu_primary_pred$observed, eicu_primary_pred$predicted_probability)$calibration_slope
    ),
    cluster_bootstrap_low = c(
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", function(y, p) as.numeric(pROC::auc(risk_roc(y, p))), seed = 2026071601)[1],
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", calc_auprc, seed = 2026071602)[1],
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", function(y, p) mean((p - y) ^ 2), seed = 2026071603)[1],
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", function(y, p) calc_calibration(y, p)$calibration_intercept, seed = 2026071604)[1],
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", function(y, p) calc_calibration(y, p)$calibration_slope, seed = 2026071605)[1]
    ),
    cluster_bootstrap_high = c(
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", function(y, p) as.numeric(pROC::auc(risk_roc(y, p))), seed = 2026071601)[2],
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", calc_auprc, seed = 2026071602)[2],
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", function(y, p) mean((p - y) ^ 2), seed = 2026071603)[2],
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", function(y, p) calc_calibration(y, p)$calibration_intercept, seed = 2026071604)[2],
      cluster_bootstrap_ci(eicu_primary_pred, "observed", "predicted_probability", "hospital_id", function(y, p) calc_calibration(y, p)$calibration_slope, seed = 2026071605)[2]
    ),
    bootstrap_unit = "hospital",
    n_hospitals = length(unique(eicu_primary_pred$hospital_id))
  )
  write_csv(eicu_cluster_bootstrap, file.path(supp_dir, "supp_table15_eicu_hospital_cluster_bootstrap_primary_model.csv"))
}

if (nrow(eicu_primary_pred) > 0 && "person_id" %in% names(eicu_primary_pred)) {
  eicu_patient_counts <- eicu_primary_pred %>%
    count(person_id, name = "encounter_n")
  eicu_patient_repetition <- tibble(
    encounters = nrow(eicu_primary_pred),
    unique_patients = n_distinct(eicu_primary_pred$person_id),
    patients_with_multiple_encounters = sum(eicu_patient_counts$encounter_n > 1),
    extra_encounters_from_repeated_patients = nrow(eicu_primary_pred) - n_distinct(eicu_primary_pred$person_id)
  )
  write_csv(eicu_patient_repetition, file.path(supp_dir, "supp_table19_eicu_repeated_patient_summary.csv"))

  eicu_first_patient_pred <- eicu_primary_pred %>%
    arrange(person_id, encounter_id, icu_stay_id) %>%
    group_by(person_id) %>%
    slice(1) %>%
    ungroup()
  if (length(unique(eicu_first_patient_pred$observed)) == 2) {
    eicu_first_patient_performance <- summarise_predictions(
      eicu_first_patient_pred$observed,
      eicu_first_patient_pred$predicted_probability,
      "eicu_one_encounter_per_patient_sensitivity",
      "eICU external validation"
    )
    write_csv(eicu_first_patient_performance, file.path(supp_dir, "supp_table20_eicu_one_encounter_per_patient_sensitivity.csv"))
  }
}

locked_spline_fit <- glm(
  iah_24_72h_flag ~ splines::ns(sodium_last_24h, df = 3),
  data = development_last_sodium,
  family = binomial()
)

linearity_prediction_frames <- bind_rows(lapply(names(locked_eval_cohorts), function(cohort_name) {
  df <- locked_eval_cohorts[[cohort_name]]
  df_i <- impute_medians(df, sodium_last_var, development_medians_last_sodium)
  tibble(
    cohort = cohort_name,
    observed = df_i[[outcome_var]],
    linear_last_sodium = predict_locked_last_sodium(df_i),
    spline_last_sodium_df3 = as.numeric(predict(locked_spline_fit, newdata = df_i, type = "response"))
  ) %>%
    pivot_longer(
      cols = c(linear_last_sodium, spline_last_sodium_df3),
      names_to = "model",
      values_to = "predicted_probability"
    )
}))

linearity_check <- bind_rows(lapply(
  split(linearity_prediction_frames, list(linearity_prediction_frames$cohort, linearity_prediction_frames$model), drop = TRUE),
  function(df) summarise_predictions(df$observed, df$predicted_probability, unique(df$model), unique(df$cohort))
)) %>%
  mutate(
    development_aic = case_when(
      model == "linear_last_sodium" ~ AIC(locked_last_sodium_fit),
      model == "spline_last_sodium_df3" ~ AIC(locked_spline_fit),
      TRUE ~ NA_real_
    )
  )
write_csv(linearity_check, file.path(supp_dir, "supp_table21_linearity_check_last_sodium.csv"))

make_table1_row <- function(label, var, type, digits = 2) {
  cohorts_table <- list(
    `MIMIC train` = train,
    `MIMIC temporal model-selection` = internal,
    `MIMIC out-of-time validation` = oot,
    `eICU external validation` = eicu
  )
  values <- lapply(cohorts_table, function(df) {
    if (type == "continuous") format_median_iqr(df[[var]], digits = digits) else format_n_percent(df[[var]])
  })
  tibble(
    Characteristic = label,
    `MIMIC train` = values$`MIMIC train`,
    `MIMIC temporal model-selection` = values$`MIMIC temporal model-selection`,
    `MIMIC out-of-time validation` = values$`MIMIC out-of-time validation`,
    `eICU external validation` = values$`eICU external validation`
  )
}

table1 <- bind_rows(
  tibble(
    Characteristic = "No. of patients/encounters",
    `MIMIC train` = as.character(nrow(train)),
    `MIMIC temporal model-selection` = as.character(nrow(internal)),
    `MIMIC out-of-time validation` = as.character(nrow(oot)),
    `eICU external validation` = as.character(nrow(eicu))
  ),
  make_table1_row("Age, years, median [IQR]", "age", "continuous", digits = 0),
  make_table1_row("Male sex, n (%)", "sex_male", "binary"),
  make_table1_row("SOFA score within 24 h, median [IQR]", "sofa_24h", "continuous", digits = 0),
  make_table1_row("Urine output within 24 h, mL, median [IQR]", "urine_output_24h", "continuous", digits = 0),
  make_table1_row("Documented intake minus urine within 24 h, mL, median [IQR]", "net_fluid_balance_24h", "continuous", digits = 0),
  make_table1_row("Diuretic exposure within 24 h, n (%)", "diuretic_any_24h", "binary"),
  make_table1_row("Last sodium within 24 h, mmol/L, median [IQR]", "sodium_last_24h", "continuous", digits = 1),
  make_table1_row("Maximum sodium within 24 h, mmol/L, median [IQR]", "sodium_max_24h", "continuous", digits = 1),
  make_table1_row("No. of sodium measurements within 24 h, median [IQR]", "sodium_n_24h", "continuous", digits = 0),
  make_table1_row("Maximum creatinine within 24 h, mg/dL, median [IQR]", "creatinine_max_24h", "continuous", digits = 2),
  make_table1_row("First blood urea nitrogen within 24 h, mg/dL, median [IQR]", "bun_first_24h", "continuous", digits = 1),
  make_table1_row("Maximum lactate within 24 h, mmol/L, median [IQR]", "lactate_max_24h", "continuous", digits = 1),
  make_table1_row("ICU-acquired hypernatremia, n (%)", outcome_var, "binary")
)
write_csv(table1, file.path(table_dir, "table1_baseline_characteristics.csv"))
show_table(table1, "Table 1. Baseline characteristics across derivation and validation cohorts.")

missingness_by_cohort <- bind_rows(lapply(list(
  `MIMIC train` = train,
  `MIMIC temporal model-selection` = internal,
  `MIMIC out-of-time validation` = oot,
  `eICU external validation` = eicu
), function(df) {
  bind_rows(lapply(c(model_vars, sodium_last_var, sodium_n_var), function(var_name) {
    tibble(
      variable = var_name,
      n = nrow(df),
      missing_n = sum(is.na(df[[var_name]])),
      missing_percent = round(100 * mean(is.na(df[[var_name]])), 1)
    )
  }))
}), .id = "cohort")
write_csv(missingness_by_cohort, file.path(supp_dir, "supp_table6_missingness_by_cohort.csv"))

fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
flow_n <- function(flow, step_name) flow$n[match(step_name, flow$step)]
flow_label <- function(title, n, events = NULL) {
  if (is.null(events)) {
    paste0(title, "\n", "n = ", fmt_n(n))
  } else {
    paste0(title, "\n", "n = ", fmt_n(n), "; events = ", fmt_n(events))
  }
}
excluded_label <- function(reason, n) paste0("Excluded\n", reason, "\n", "n = ", fmt_n(n))

mimic_events <- tibble(
  step = c("final_model_dataset", "train", "internal_temporal_validation", "out_of_time_validation"),
  events = c(
    sum(mimic[[outcome_var]]),
    sum(train[[outcome_var]]),
    sum(internal[[outcome_var]]),
    sum(oot[[outcome_var]])
  )
)
eicu_events <- tibble(
  step = "final_external_validation_dataset",
  events = sum(eicu[[outcome_var]])
)

m0 <- flow_n(mimic_flow, "adult_first_icu_los_ge_24h")
m1 <- flow_n(mimic_flow, "suspected_infection_24h")
m2 <- flow_n(mimic_flow, "suspected_infection_and_sofa_ge_2")
m3 <- flow_n(mimic_flow, "plus_vasopressor_24h")
m4 <- flow_n(mimic_flow, "plus_lactate_gt_2_24h")
m5 <- flow_n(mimic_flow, "baseline_nonhypernatremia")
m_ex_follow <- flow_n(mimic_flow, "excluded_no_followup_sodium_24_72h")
m6 <- m5 - m_ex_follow
m_ex_time <- flow_n(mimic_flow, "excluded_ambiguous_temporal_split_after_followup")
m7 <- flow_n(mimic_flow, "final_model_dataset")
m_train <- flow_n(mimic_flow, "train")
m_internal <- flow_n(mimic_flow, "internal_temporal_validation")
m_oot <- flow_n(mimic_flow, "out_of_time_validation")

e0 <- flow_n(eicu_flow, "adult_first_icu_within_hospitalization_los_ge_24h")
e1 <- flow_n(eicu_flow, "suspected_infection_proxy_24h")
e2 <- flow_n(eicu_flow, "suspected_infection_and_sofa_proxy_ge_2")
e3 <- flow_n(eicu_flow, "plus_vasopressor_24h")
e4 <- flow_n(eicu_flow, "plus_lactate_gt_2_24h")
e5 <- flow_n(eicu_flow, "baseline_nonhypernatremia")
e_ex_follow <- flow_n(eicu_flow, "excluded_no_followup_sodium_24_72h")
e6 <- flow_n(eicu_flow, "final_external_validation_dataset")

# Export counts for the bundled fixed-coordinate Figure 1 renderer.
# Run Figure1_cohort_flowchart/004_render_from_exports.py with this data folder.
write_csv(mimic_flow, file.path(table_dir, "mimiciv_cohort_flow_counts.csv"))
write_csv(eicu_flow, file.path(table_dir, "eicu_cohort_flow_counts.csv"))


roc_df <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  roc_obj <- risk_roc(df$observed, df$predicted_probability)
  ci <- as.numeric(pROC::ci.auc(roc_obj))
  cohort_name <- as.character(unique(df$cohort))
  tibble(
    false_positive_rate = 1 - roc_obj$specificities,
    true_positive_rate = roc_obj$sensitivities,
    cohort = unique(df$cohort),
    auc_label = sprintf("%s: AUC %.3f (95%% CI %.3f-%.3f)", cohort_short_labels[cohort_name], as.numeric(pROC::auc(roc_obj)), ci[1], ci[3])
  )
})) %>%
  mutate(cohort = factor(cohort, levels = cohort_order))
roc_labels <- roc_df %>% distinct(cohort, auc_label)
roc_plot <- ggplot(roc_df, aes(false_positive_rate, true_positive_rate, color = cohort)) +
  geom_line(linewidth = 0.65) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.35) +
  scale_color_manual(
    values = cohort_palette,
    labels = setNames(roc_labels$auc_label, roc_labels$cohort)
  ) +
  scale_x_continuous(breaks = seq(0, 1, by = 0.25), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.25), expand = expansion(mult = c(0.01, 0.01))) +
  coord_equal() +
  labs(x = "1 - Specificity", y = "Sensitivity", color = NULL) +
  theme_submission_figure(base_size = 8) +
  guides(color = guide_legend(nrow = 3, byrow = TRUE)) +
  theme(legend.position = "bottom", legend.text = element_text(size = 6.3))
save_plot(roc_plot, "figure2_roc_validation", width = 4.9, height = 4.8)

calibration_df <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  bins <- ifelse(unique(df$cohort) == "MIMIC out-of-time validation", 5, 10)
  make_calibration_bins(df$observed, df$predicted_probability, n_bins = bins) %>% mutate(cohort = unique(df$cohort))
})) %>%
  mutate(cohort = factor(cohort, levels = cohort_order))
calibration_limit <- max(c(calibration_df$mean_predicted, calibration_df$mean_observed), na.rm = TRUE)
write_csv(calibration_df, file.path(supp_dir, "supp_calibration_plot_data.csv"))
calibration_limit <- min(1, max(0.20, ceiling(calibration_limit * 22) / 20))
calibration_plot <- ggplot(calibration_df, aes(mean_predicted, mean_observed)) +
  geom_point(size = 1.6, color = "#4477AA") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.35) +
  facet_wrap(~cohort, nrow = 1, labeller = as_labeller(cohort_short_labels)) +
  coord_equal(xlim = c(0, calibration_limit), ylim = c(0, calibration_limit), expand = FALSE) +
  labs(x = "Mean predicted risk", y = "Observed event rate") +
  theme_submission_figure(base_size = 8)
save_plot(calibration_plot, "figure3_calibration_validation", width = 7.2, height = 2.7)

dca_df <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  make_dca_df(df$observed, df$predicted_probability, unique(df$cohort))
})) %>%
  mutate(
    cohort = factor(cohort, levels = cohort_order),
    strategy = factor(strategy, levels = names(strategy_palette))
  )
dca_summary <- dca_df %>%
  pivot_wider(names_from = strategy, values_from = net_benefit) %>%
  group_by(cohort) %>%
  summarise(
    threshold_range_evaluated = "0.01-0.30",
    thresholds_model_above_treat_none = paste(sprintf("%.2f", threshold[`Model` > `Treat none`]), collapse = ", "),
    thresholds_model_above_treat_all = paste(sprintf("%.2f", threshold[`Model` > `Treat all`]), collapse = ", "),
    .groups = "drop"
  )
write_csv(dca_summary, file.path(supp_dir, "supp_table16_decision_curve_threshold_summary.csv"))
dca_plot <- ggplot(dca_df, aes(threshold, net_benefit, color = strategy)) +
  geom_line(aes(linetype = strategy), linewidth = 0.55) +
  facet_wrap(~cohort, nrow = 1, labeller = as_labeller(cohort_short_labels)) +
  scale_color_manual(values = strategy_palette) +
  scale_linetype_manual(values = c("Model" = "solid", "Treat all" = "22", "Treat none" = "dotted")) +
  scale_x_continuous(breaks = seq(0, 0.30, by = 0.10), labels = scales::percent_format(accuracy = 1)) +
  coord_cartesian(xlim = c(0, 0.30)) +
  labs(x = "Threshold probability", y = "Net benefit", color = NULL, linetype = NULL) +
  theme_submission_figure(base_size = 8) +
  theme(legend.position = "bottom")
save_plot(dca_plot, "figure4_dca_validation", width = 7.2, height = 2.7)

coef_df <- as.data.frame(coef(summary(locked_last_sodium_fit))) %>%
  tibble::rownames_to_column("model_term") %>%
  transmute(
    variable = recode(
      model_term,
      `(Intercept)` = "Intercept",
      sodium_last_24h = "Last sodium within 24 h"
    ),
    model_term = model_term,
    unit = case_when(
      variable == "Intercept" ~ "not applicable",
      TRUE ~ "per 1 mmol/L increase"
    ),
    coefficient_log_odds = Estimate,
    odds_ratio = if_else(variable == "Intercept", NA_real_, exp(Estimate)),
    odds_ratio_low = if_else(variable == "Intercept", NA_real_, exp(Estimate - 1.96 * `Std. Error`)),
    odds_ratio_high = if_else(variable == "Intercept", NA_real_, exp(Estimate + 1.96 * `Std. Error`)),
    p_value = `Pr(>|z|)`
  )
write_csv(coef_df, file.path(supp_dir, "supp_table13_primary_last_sodium_coefficients.csv"))
saveRDS(list(coefficients = coef(locked_last_sodium_fit),
             predictor = sodium_last_var,
             missing_value_policy = "Sodium required; missing values are not eligible",
             development_n = nrow(development),
             development_events = sum(development[[outcome_var]])),
        file.path(supp_dir, "locked_last_sodium_model.rds"))
write_csv(locked_performance_table, file.path(supp_dir, "supp_locked_performance_numeric.csv"))

# Optimism for the fixed one-variable model, not for the historical model search.
set.seed(20260927)
optimism <- replicate(analysis_bootstrap_n, {
  boot <- development_last_sodium[sample.int(nrow(development_last_sodium), replace = TRUE), ]
  fit <- glm(iah_24_72h_flag ~ sodium_last_24h, data = boot, family = binomial())
  p_boot <- predict(fit, newdata = boot, type = "response")
  p_original <- predict(fit, newdata = development_last_sodium, type = "response")
  as.numeric(pROC::auc(risk_roc(boot[[outcome_var]], p_boot))) -
    as.numeric(pROC::auc(risk_roc(development_last_sodium[[outcome_var]], p_original)))
})
apparent_auc <- as.numeric(pROC::auc(risk_roc(development_last_sodium[[outcome_var]],
                                             fitted(locked_last_sodium_fit))))
write_csv(tibble(bootstrap_n = analysis_bootstrap_n, apparent_auc = apparent_auc,
                 mean_optimism = mean(optimism), corrected_auc = apparent_auc - mean(optimism),
                 scope = "Fixed last-sodium model only; excludes model-selection optimism"),
          file.path(supp_dir, "supp_fixed_model_bootstrap_optimism.csv"))

risk_curve_df <- tibble(
  sodium_last_24h = seq(
    floor(min(development$sodium_last_24h, oot$sodium_last_24h, eicu$sodium_last_24h, na.rm = TRUE)),
    145,
    by = 0.1
  )
) %>%
  mutate(predicted_probability = as.numeric(predict(locked_last_sodium_fit, newdata = ., type = "response")))

risk_curve_plot <- ggplot(risk_curve_df, aes(sodium_last_24h, predicted_probability)) +
  geom_line(color = "#4477AA", linewidth = 0.75) +
  geom_rug(
    data = development %>% filter(!is.na(sodium_last_24h)),
    aes(x = sodium_last_24h),
    inherit.aes = FALSE,
    sides = "b",
    alpha = 0.15,
    linewidth = 0.2
  ) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  coord_cartesian(xlim = c(130, 145)) +
  labs(
    x = "Last serum sodium within first 24 h, mmol/L",
    y = "Model-predicted risk"
  ) +
  theme_submission_figure(base_size = 8)
save_plot(risk_curve_plot, "figure5_predicted_risk_curve", width = 4.2, height = 3.0)

if (!is.null(mimic_monitor) && !is.null(eicu_monitor)) {
  monitor_all <- bind_rows(mimic_monitor, eicu_monitor) %>%
    mutate(
      cohort = case_when(
        source_db == "mimic" & time_split == "train" ~ "MIMIC train",
        source_db == "mimic" & time_split == "internal_temporal_val" ~ "MIMIC temporal model-selection",
        source_db == "mimic" & time_split == "out_of_time_val" ~ "MIMIC out-of-time validation",
        source_db == "eicu" ~ "eICU external validation",
        TRUE ~ "Other"
      ),
      outcome_group = if_else(iah_24_72h_flag == 1, "Event", "No event")
    )
  followup_summary <- monitor_all %>%
    group_by(cohort, outcome_group) %>%
    summarise(
      n = n(),
      sodium_followup_n_median_iqr = format_median_iqr(sodium_followup_n),
      sodium_24_48_n_median_iqr = format_median_iqr(sodium_24_48_n),
      sodium_48_72_n_median_iqr = format_median_iqr(sodium_48_72_n),
      daily_sodium_monitoring_n = sum(daily_sodium_monitoring_flag == 1),
      daily_sodium_monitoring_percent = round(100 * mean(daily_sodium_monitoring_flag == 1), 1),
      .groups = "drop"
    )
  write_csv(followup_summary, file.path(supp_dir, "supp_table10_followup_sodium_monitoring_summary.csv"))

  strict_ids <- monitor_all %>%
    filter(full_followup_72h_flag == 1, daily_sodium_monitoring_flag == 1) %>%
    distinct(source_db, icu_stay_id)

  strict_primary_pred <- primary_pred %>%
    semi_join(strict_ids, by = c("source_db", "icu_stay_id"))

  if (nrow(strict_primary_pred) > 0) {
    strict_performance <- bind_rows(lapply(
      split(strict_primary_pred, strict_primary_pred$cohort),
      function(df) summarise_predictions(
        df$observed,
        df$predicted_probability,
        "primary_last_sodium_strict_monitoring",
        unique(df$cohort)
      )
    )) %>%
      mutate(cohort = factor(cohort, levels = cohort_order)) %>%
      arrange(cohort)
    write_csv(strict_performance, file.path(supp_dir, "supp_table9_strict_followup_sodium_monitoring_sensitivity.csv"))
  }

  recalibrate_probabilities <- function(obs, prob, mode = c("intercept", "slope_intercept")) {
    mode <- match.arg(mode)
    logit_p <- qlogis(clip_prob(prob))
    if (mode == "intercept") {
      fit <- glm(obs ~ 1 + offset(logit_p), family = binomial())
      plogis(unname(coef(fit)[1]) + logit_p)
    } else {
      fit <- glm(obs ~ logit_p, family = binomial())
      plogis(unname(coef(fit)[1]) + unname(coef(fit)[2]) * logit_p)
    }
  }

  recalibration_sets <- list(
    `eICU full external validation` = primary_pred %>% filter(cohort == "eICU external validation"),
    `eICU strict monitoring subset` = strict_primary_pred %>% filter(cohort == "eICU external validation")
  )
  recalibration_table <- bind_rows(lapply(names(recalibration_sets), function(set_name) {
    df <- recalibration_sets[[set_name]]
    if (nrow(df) == 0) {
      return(NULL)
    }
    direct_prob <- df$predicted_probability
    intercept_prob <- recalibrate_probabilities(df$observed, direct_prob, mode = "intercept")
    slope_prob <- recalibrate_probabilities(df$observed, direct_prob, mode = "slope_intercept")
    tibble(
      analysis_set = set_name,
      n = nrow(df),
      events = sum(df$observed),
      direct_brier = mean((direct_prob - df$observed) ^ 2),
      intercept_only_brier = mean((intercept_prob - df$observed) ^ 2),
      intercept_slope_brier = mean((slope_prob - df$observed) ^ 2),
      direct_mean_predicted_risk = mean(direct_prob),
      observed_event_rate = mean(df$observed)
    )
  }))
  write_csv(recalibration_table, file.path(supp_dir, "supp_table12_eicu_recalibration_sensitivity.csv"))

  recalibration_curve_df <- bind_rows(lapply(names(recalibration_sets), function(set_name) {
    df <- recalibration_sets[[set_name]]
    if (nrow(df) == 0) {
      return(NULL)
    }
    direct_prob <- df$predicted_probability
    intercept_prob <- recalibrate_probabilities(df$observed, direct_prob, mode = "intercept")
    slope_prob <- recalibrate_probabilities(df$observed, direct_prob, mode = "slope_intercept")
    bind_rows(
      make_calibration_bins(df$observed, direct_prob, n_bins = 10) %>%
        mutate(model = "Original model"),
      make_calibration_bins(df$observed, intercept_prob, n_bins = 10) %>%
        mutate(model = "Intercept-only recalibration"),
      make_calibration_bins(df$observed, slope_prob, n_bins = 10) %>%
        mutate(model = "Intercept-and-slope recalibration")
    ) %>%
      mutate(
        analysis_set = recode(
          set_name,
          `eICU full external validation` = "Full eICU cohort",
          `eICU strict monitoring subset` = "Strict 72-hour monitoring subset"
        )
      )
  })) %>%
    mutate(
      model = factor(model, levels = c(
        "Original model",
        "Intercept-only recalibration",
        "Intercept-and-slope recalibration"
      )),
      analysis_set = factor(analysis_set, levels = c(
        "Full eICU cohort",
        "Strict 72-hour monitoring subset"
      ))
    )

  s1_recalibration_plot <- ggplot(
    recalibration_curve_df,
    aes(mean_predicted, mean_observed, color = model)
  ) +
    geom_line(linewidth = 0.55) +
    geom_point(size = 1.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.35) +
    facet_wrap(~analysis_set, nrow = 1) +
    coord_equal(xlim = c(0, 0.5), ylim = c(0, 0.5), expand = FALSE) +
    scale_color_manual(values = c(
      "Original model" = "#CC6677",
      "Intercept-only recalibration" = "#228833",
      "Intercept-and-slope recalibration" = "#4477AA"
    )) +
    labs(
      x = "Mean predicted risk",
      y = "Observed event rate",
      color = NULL
    ) +
    theme_submission_figure(base_size = 8) +
    theme(
      legend.position = "bottom",
      panel.spacing.x = grid::unit(18, "pt")
    )

  print(s1_recalibration_plot)
  ggsave(
    file.path(supp_dir, "S1_Fig_eicu_recalibration.png"),
    s1_recalibration_plot,
    width = 8.0,
    height = 3.4,
    dpi = 300,
    bg = "white"
  )
  ggsave(
    file.path(supp_dir, "S1_Fig_eicu_recalibration.tif"),
    s1_recalibration_plot,
    width = 8.0,
    height = 3.4,
    dpi = 600,
    bg = "white",
    compression = "lzw"
  )
}

capture.output(sessionInfo(), file = file.path(archive_root, "sessionInfo.txt"))

message("Public reproducible analysis completed.")
message("Tables saved to: ", table_dir)
message("Figures saved to: ", png_dir, " and ", tiff_dir)
