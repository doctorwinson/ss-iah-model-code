# Reproducible analysis script for the sodium-dynamics model manuscript
#
# This script is written for public code sharing. It contains no patient-level
# data and does not require editing if the required database exports are placed
# in the private data folder described below.
#
# Local data folder:
#   ../../03_private_data_not_for_upload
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
#   ../../04_submission_tables
#   ../../05_submission_figures/PNG
#   ../../05_submission_figures/TIFF
#   ../../06_supplementary_materials

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pROC)
  library(glmnet)
})

required_packages <- c("readr", "dplyr", "tidyr", "ggplot2", "pROC", "glmnet")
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
  normalizePath(file.path(getwd(), "02_public_code", "R", "run_reproducible_analysis_public.R"),
                winslash = "/", mustWork = FALSE)
}

script_path <- get_script_path()
script_dir <- dirname(script_path)
archive_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)

data_dir <- Sys.getenv(
  "SSIAH_DATA_DIR",
  unset = file.path(archive_root, "03_private_data_not_for_upload")
)
table_dir <- file.path(archive_root, "04_submission_tables")
png_dir <- file.path(archive_root, "05_submission_figures", "PNG")
tiff_dir <- file.path(archive_root, "05_submission_figures", "TIFF")
supp_dir <- file.path(archive_root, "06_supplementary_materials")

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tiff_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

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
  readr::read_csv(path, show_col_types = FALSE)
}

save_plot <- function(plot, filename, width, height) {
  print(plot)
  ggsave(file.path(png_dir, paste0(filename, ".png")), plot, width = width, height = height, dpi = 300, bg = "white")
  ggsave(file.path(tiff_dir, paste0(filename, ".tiff")), plot, width = width, height = height, dpi = 300, bg = "white", compression = "lzw")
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
  ord <- order(prob, decreasing = TRUE)
  y <- obs[ord]
  tp <- cumsum(y)
  fp <- cumsum(1 - y)
  precision <- tp / pmax(tp + fp, 1)
  recall <- tp / sum(y)
  recall_prev <- c(0, recall[-length(recall)])
  sum((recall - recall_prev) * precision)
}

calc_calibration <- function(obs, prob) {
  prob <- clip_prob(prob)
  logit_p <- qlogis(prob)
  intercept_fit <- glm(obs ~ 1 + offset(logit_p), family = binomial())
  slope_fit <- glm(obs ~ logit_p, family = binomial())
  intercept_est <- unname(coef(intercept_fit)[1])
  intercept_se <- unname(coef(summary(intercept_fit))[1, 2])
  slope_est <- unname(coef(slope_fit)[2])
  slope_se <- unname(coef(summary(slope_fit))[2, 2])
  tibble(
    calibration_intercept = intercept_est,
    calibration_intercept_low = intercept_est - 1.96 * intercept_se,
    calibration_intercept_high = intercept_est + 1.96 * intercept_se,
    calibration_slope = slope_est,
    calibration_slope_low = slope_est - 1.96 * slope_se,
    calibration_slope_high = slope_est + 1.96 * slope_se
  )
}

bootstrap_ci <- function(obs, prob, fn, n_boot = 500, seed = 20260430) {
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

summarise_predictions <- function(obs, prob, model, cohort) {
  roc_obj <- pROC::roc(obs, prob, quiet = TRUE)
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
  tibble(observed = obs, predicted = prob) %>%
    arrange(predicted) %>%
    mutate(bin = ntile(predicted, n_bins)) %>%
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

format_median_iqr <- function(x) {
  sprintf("%.2f [%.2f, %.2f]", median(x, na.rm = TRUE), quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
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

check_required_columns(mimic, c("source_db", "icu_stay_id", "time_split", outcome_var, predictor_vars, "full_followup_72h_flag"), "MIMIC dataset")
check_required_columns(eicu, c("source_db", "icu_stay_id", outcome_var, predictor_vars, "full_followup_72h_flag"), "eICU dataset")

mimic <- mimic %>%
  mutate(across(all_of(c(outcome_var, predictor_vars, "full_followup_72h_flag")), as.numeric),
         time_split = as.character(time_split))
eicu <- eicu %>%
  mutate(across(all_of(c(outcome_var, predictor_vars, "full_followup_72h_flag")), as.numeric))

train <- mimic %>% filter(time_split == "train")
internal <- mimic %>% filter(time_split == "internal_temporal_val")
oot <- mimic %>% filter(time_split == "out_of_time_val")

zero_var <- predictor_vars[sapply(train[predictor_vars], function(x) length(unique(x[!is.na(x)])) <= 1)]
model_vars <- setdiff(predictor_vars, zero_var)
non_sodium_vars <- setdiff(model_vars, sodium_vars)

train_medians_all <- sapply(train[model_vars], median, na.rm = TRUE)
train_medians_sodium <- sapply(train[sodium_vars], median, na.rm = TRUE)
train_medians_non_sodium <- sapply(train[non_sodium_vars], median, na.rm = TRUE)

train_all <- impute_medians(train, model_vars, train_medians_all)
train_sodium <- impute_medians(train, sodium_vars, train_medians_sodium)
train_non_sodium <- impute_medians(train, non_sodium_vars, train_medians_non_sodium)

set.seed(20260430)
sodium_fit <- glm(
  iah_24_72h_flag ~ sodium_first_24h + sodium_max_24h + sodium_delta_24h,
  data = train_sodium,
  family = binomial()
)

expanded_lasso_fit <- cv.glmnet(
  x = as.matrix(train_all[model_vars]),
  y = train_all[[outcome_var]],
  family = "binomial",
  alpha = 1,
  nfolds = 5,
  standardize = TRUE,
  type.measure = "auc"
)

non_sodium_fit <- cv.glmnet(
  x = as.matrix(train_non_sodium[non_sodium_vars]),
  y = train_non_sodium[[outcome_var]],
  family = "binomial",
  alpha = 1,
  nfolds = 5,
  standardize = TRUE,
  type.measure = "auc"
)

predict_sodium <- function(df) {
  df_i <- impute_medians(df, sodium_vars, train_medians_sodium)
  as.numeric(predict(sodium_fit, newdata = df_i, type = "response"))
}

predict_lasso <- function(df) {
  df_i <- impute_medians(df, model_vars, train_medians_all)
  as.numeric(predict(expanded_lasso_fit, newx = as.matrix(df_i[model_vars]), s = "lambda.1se", type = "response"))
}

predict_non_sodium <- function(df) {
  df_i <- impute_medians(df, non_sodium_vars, train_medians_non_sodium)
  as.numeric(predict(non_sodium_fit, newx = as.matrix(df_i[non_sodium_vars]), s = "lambda.1se", type = "response"))
}

cohorts <- list(
  "MIMIC internal temporal validation" = internal,
  "MIMIC out-of-time validation" = oot,
  "eICU external validation" = eicu
)

prediction_frames <- bind_rows(lapply(names(cohorts), function(cohort_name) {
  df <- cohorts[[cohort_name]]
  tibble(
    cohort = cohort_name,
    observed = df[[outcome_var]],
    sodium_only_logistic = predict_sodium(df),
    final_lasso = predict_lasso(df),
    non_sodium_lasso = predict_non_sodium(df)
  ) %>%
    pivot_longer(
      cols = c(sodium_only_logistic, final_lasso, non_sodium_lasso),
      names_to = "model",
      values_to = "predicted_probability"
    )
}))

performance_table <- bind_rows(lapply(
  split(prediction_frames, list(prediction_frames$cohort, prediction_frames$model), drop = TRUE),
  function(df) summarise_predictions(df$observed, df$predicted_probability, unique(df$model), unique(df$cohort))
))
write_csv(performance_table, file.path(supp_dir, "supp_table7_sodium_incremental_model_performance.csv"))

cohort_order <- c(
  "MIMIC internal temporal validation",
  "MIMIC out-of-time validation",
  "eICU external validation"
)

table2 <- performance_table %>%
  filter(model == "sodium_only_logistic") %>%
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
show_table(table2, "Table 2. Performance of the locked primary sodium-dynamics model across validation cohorts.")

primary_pred <- prediction_frames %>% filter(model == "sodium_only_logistic")
threshold_table <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  threshold_metrics(df$observed, df$predicted_probability, unique(df$cohort))
})) %>%
  mutate(cohort = factor(cohort, levels = cohort_order)) %>%
  arrange(cohort, threshold)
write_csv(threshold_table, file.path(supp_dir, "supp_table8_clinical_threshold_metrics.csv"))

make_table1_row <- function(label, var, type) {
  cohorts_table <- list(
    Overall = bind_rows(mimic, eicu),
    `MIMIC train` = train,
    `MIMIC internal temporal validation` = internal,
    `MIMIC out-of-time validation` = oot,
    `eICU external validation` = eicu
  )
  values <- lapply(cohorts_table, function(df) {
    if (type == "continuous") format_median_iqr(df[[var]]) else format_n_percent(df[[var]])
  })
  tibble(
    Characteristic = label,
    Overall = values$Overall,
    `MIMIC train` = values$`MIMIC train`,
    `MIMIC internal temporal validation` = values$`MIMIC internal temporal validation`,
    `MIMIC out-of-time validation` = values$`MIMIC out-of-time validation`,
    `eICU external validation` = values$`eICU external validation`
  )
}

table1 <- bind_rows(
  tibble(
    Characteristic = "N",
    Overall = as.character(nrow(bind_rows(mimic, eicu))),
    `MIMIC train` = as.character(nrow(train)),
    `MIMIC internal temporal validation` = as.character(nrow(internal)),
    `MIMIC out-of-time validation` = as.character(nrow(oot)),
    `eICU external validation` = as.character(nrow(eicu))
  ),
  make_table1_row("Age, median [IQR]", "age", "continuous"),
  make_table1_row("Male sex, n (%)", "sex_male", "binary"),
  make_table1_row("SOFA score within 24 h, median [IQR]", "sofa_24h", "continuous"),
  make_table1_row("Urine output within 24 h, median [IQR]", "urine_output_24h", "continuous"),
  make_table1_row("Net fluid balance within 24 h, median [IQR]", "net_fluid_balance_24h", "continuous"),
  make_table1_row("Diuretic exposure within 24 h, n (%)", "diuretic_any_24h", "binary"),
  make_table1_row("First sodium within 24 h, median [IQR]", "sodium_first_24h", "continuous"),
  make_table1_row("Maximum sodium within 24 h, median [IQR]", "sodium_max_24h", "continuous"),
  make_table1_row("Sodium change within 24 h, median [IQR]", "sodium_delta_24h", "continuous"),
  make_table1_row("Maximum creatinine within 24 h, median [IQR]", "creatinine_max_24h", "continuous"),
  make_table1_row("First blood urea nitrogen within 24 h, median [IQR]", "bun_first_24h", "continuous"),
  make_table1_row("Maximum lactate within 24 h, median [IQR]", "lactate_max_24h", "continuous"),
  make_table1_row("ICU-acquired hypernatremia, n (%)", outcome_var, "binary")
)
write_csv(table1, file.path(table_dir, "table1_baseline_characteristics.csv"))
show_table(table1, "Table 1. Baseline characteristics across derivation and validation cohorts.")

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

main_box_w <- 2.60
main_box_h <- 0.62
excl_box_w <- 2.55
bottom_box_w <- 1.75
bottom_box_h <- 0.60
step_y <- 1.02

m_main_x <- 0
m_excl_x <- 3.18
e_main_x <- 7.05
e_excl_x <- 10.23
m_y <- -seq(0, 7) * step_y
e_y <- -seq(0, 6) * (max(abs(m_y)) / 6)

mimic_main_boxes <- tibble(
  x = m_main_x,
  y = m_y,
  w = main_box_w,
  h = main_box_h,
  fill = c(rep("#ffffff", 7), "#eef3f7"),
  line = c(rep("main", 7), "final"),
  label = c(
    flow_label("Adult first ICU stay\nICU LOS >=24 h", m0),
    flow_label("Suspected infection\nwithin first 24 h", m1),
    flow_label("Suspected infection +\nSOFA >=2 within first 24 h", m2),
    flow_label("Vasopressor exposure\nwithin first 24 h", m3),
    flow_label("Lactate >2 mmol/L\nwithin first 24 h", m4),
    flow_label("No hypernatremia\nduring first 24 h", m5),
    flow_label("Follow-up sodium available\n>24 to <=72 h", m6),
    flow_label("Final MIMIC-IV analytic cohort", m7, mimic_events$events[mimic_events$step == "final_model_dataset"])
  )
)

mimic_excl_boxes <- tibble(
  x = m_excl_x,
  y = (m_y[-length(m_y)] + m_y[-1]) / 2,
  w = excl_box_w,
  h = main_box_h,
  label = c(
    excluded_label("no suspected infection\nwithin first 24 h", m0 - m1),
    excluded_label("SOFA <2 or unavailable\nwithin first 24 h", m1 - m2),
    excluded_label("no vasopressor exposure\nwithin first 24 h", m2 - m3),
    excluded_label("lactate <=2 mmol/L\nor unavailable", m3 - m4),
    excluded_label("hypernatremia during\nfirst 24 h", m4 - m5),
    excluded_label("no sodium measurement\n>24 to <=72 h", m_ex_follow),
    excluded_label("ambiguous temporal split", m_ex_time)
  )
)

mimic_split_boxes <- tibble(
  x = c(m_main_x - 1.82, m_main_x, m_main_x + 1.82),
  y = min(m_y) - 1.15,
  w = bottom_box_w,
  h = bottom_box_h,
  fill = "#f7f7f7",
  line = "split",
  label = c(
    flow_label("Training cohort", m_train, mimic_events$events[mimic_events$step == "train"]),
    flow_label("Internal temporal\nvalidation", m_internal, mimic_events$events[mimic_events$step == "internal_temporal_validation"]),
    flow_label("Out-of-time\nvalidation", m_oot, mimic_events$events[mimic_events$step == "out_of_time_validation"])
  )
)

eicu_main_boxes <- tibble(
  x = e_main_x,
  y = e_y,
  w = main_box_w,
  h = main_box_h,
  fill = c(rep("#ffffff", 6), "#eef3f7"),
  line = c(rep("main", 6), "final"),
  label = c(
    flow_label("Adult first ICU stay\nwithin hospitalization\nICU LOS >=24 h", e0),
    flow_label("Infection proxy\nwithin first 24 h", e1),
    flow_label("Infection proxy +\nSOFA proxy >=2 within first 24 h", e2),
    flow_label("Vasopressor exposure\nwithin first 24 h", e3),
    flow_label("Lactate >2 mmol/L\nwithin first 24 h", e4),
    flow_label("No hypernatremia\nduring first 24 h", e5),
    flow_label("Final eICU external\nvalidation cohort", e6, eicu_events$events)
  )
)

eicu_excl_boxes <- tibble(
  x = e_excl_x,
  y = (e_y[-length(e_y)] + e_y[-1]) / 2,
  w = excl_box_w,
  h = main_box_h,
  label = c(
    excluded_label("no infection proxy\nwithin first 24 h", e0 - e1),
    excluded_label("SOFA proxy <2\nor unavailable", e1 - e2),
    excluded_label("no vasopressor exposure\nwithin first 24 h", e2 - e3),
    excluded_label("lactate <=2 mmol/L\nor unavailable", e3 - e4),
    excluded_label("hypernatremia during\nfirst 24 h", e4 - e5),
    excluded_label("no sodium measurement\n>24 to <=72 h", e_ex_follow)
  )
)

main_boxes <- bind_rows(mimic_main_boxes, mimic_split_boxes, eicu_main_boxes)
excl_boxes <- bind_rows(mimic_excl_boxes, eicu_excl_boxes)
down_arrows <- bind_rows(
  tibble(x = m_main_x, xend = m_main_x, y = m_y[-length(m_y)] - main_box_h / 2, yend = m_y[-1] + main_box_h / 2),
  tibble(x = e_main_x, xend = e_main_x, y = e_y[-length(e_y)] - main_box_h / 2, yend = e_y[-1] + main_box_h / 2)
)
side_arrows <- bind_rows(
  tibble(x = m_main_x + main_box_w / 2, xend = m_excl_x - excl_box_w / 2, y = mimic_excl_boxes$y, yend = mimic_excl_boxes$y),
  tibble(x = e_main_x + main_box_w / 2, xend = e_excl_x - excl_box_w / 2, y = eicu_excl_boxes$y, yend = eicu_excl_boxes$y)
)
branch_y <- mimic_split_boxes$y[1] + 0.55
branch_segments <- tibble(
  x = c(m_main_x, min(mimic_split_boxes$x), mimic_split_boxes$x),
  xend = c(m_main_x, max(mimic_split_boxes$x), mimic_split_boxes$x),
  y = c(min(m_y) - main_box_h / 2, branch_y, rep(branch_y, 3)),
  yend = c(branch_y, branch_y, rep(mimic_split_boxes$y[1] + bottom_box_h / 2, 3))
)

flow_plot <- ggplot() +
  geom_rect(data = main_boxes, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2, fill = fill, linewidth = line), color = "black") +
  geom_rect(data = excl_boxes, aes(xmin = x - w / 2, xmax = x + w / 2, ymin = y - h / 2, ymax = y + h / 2), fill = "#f5f5f5", color = "black", linewidth = 0.35) +
  geom_segment(data = down_arrows, aes(x = x, xend = xend, y = y, yend = yend), arrow = grid::arrow(length = grid::unit(0.10, "inches"), type = "closed"), linewidth = 0.35) +
  geom_segment(data = side_arrows, aes(x = x, xend = xend, y = y, yend = yend), arrow = grid::arrow(length = grid::unit(0.08, "inches"), type = "closed"), linewidth = 0.30) +
  geom_segment(data = branch_segments, aes(x = x, xend = xend, y = y, yend = yend), arrow = grid::arrow(length = grid::unit(0.08, "inches"), type = "closed"), linewidth = 0.35) +
  geom_text(data = main_boxes, aes(x = x, y = y, label = label), size = 2.65, lineheight = 0.86) +
  geom_text(data = excl_boxes, aes(x = x, y = y, label = label), size = 2.35, lineheight = 0.86) +
  annotate("text", x = m_main_x, y = 0.72, label = "MIMIC-IV v3.1", fontface = "bold", size = 3.9) +
  annotate("text", x = e_main_x, y = 0.72, label = "eICU-CRD", fontface = "bold", size = 3.9) +
  scale_fill_identity() +
  scale_linewidth_manual(values = c(main = 0.42, final = 0.65, split = 0.42), guide = "none") +
  coord_cartesian(xlim = c(-2.85, 11.65), ylim = c(min(mimic_split_boxes$y) - 0.55, 1.05), clip = "off") +
  theme_void(base_size = 11) +
  theme(plot.background = element_rect(fill = "white", color = NA), plot.margin = margin(14, 14, 14, 14))
save_plot(flow_plot, "figure1_cohort_flowchart", width = 12.8, height = 8.2)

roc_df <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  roc_obj <- pROC::roc(df$observed, df$predicted_probability, quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(roc_obj))
  tibble(
    false_positive_rate = 1 - roc_obj$specificities,
    true_positive_rate = roc_obj$sensitivities,
    cohort = unique(df$cohort),
    auc_label = sprintf("%s\n(AUC %.3f, 95%% CI %.3f-%.3f)", unique(df$cohort), as.numeric(pROC::auc(roc_obj)), ci[1], ci[3])
  )
}))
roc_labels <- roc_df %>% distinct(cohort, auc_label)
roc_plot <- ggplot(roc_df, aes(false_positive_rate, true_positive_rate, color = cohort)) +
  geom_line(linewidth = 1.0) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(
    values = c(
      "eICU external validation" = "#1b9e77",
      "MIMIC internal temporal validation" = "#d95f02",
      "MIMIC out-of-time validation" = "#7570b3"
    ),
    labels = setNames(roc_labels$auc_label, roc_labels$cohort)
  ) +
  coord_equal() +
  labs(x = "1 - Specificity", y = "Sensitivity", color = NULL, title = "ROC curves of the primary sodium-dynamics model") +
  theme_bw() +
  guides(color = guide_legend(nrow = 3, byrow = TRUE)) +
  theme(legend.position = "bottom", legend.text = element_text(size = 8.5), plot.margin = margin(10, 14, 24, 10))
save_plot(roc_plot, "figure2_roc_validation", width = 8.5, height = 7.4)

calibration_df <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  make_calibration_bins(df$observed, df$predicted_probability) %>% mutate(cohort = unique(df$cohort))
}))
calibration_plot <- ggplot(calibration_df, aes(mean_predicted, mean_observed)) +
  geom_point(size = 2.2, color = "#1b6ca8") +
  geom_line(linewidth = 0.7, color = "#1b6ca8") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey45") +
  facet_wrap(~cohort) +
  labs(x = "Mean predicted risk", y = "Observed event rate", title = "Calibration of the primary sodium-dynamics model") +
  theme_bw()
save_plot(calibration_plot, "figure3_calibration_validation", width = 10, height = 6)

dca_df <- bind_rows(lapply(split(primary_pred, primary_pred$cohort), function(df) {
  make_dca_df(df$observed, df$predicted_probability, unique(df$cohort))
}))
dca_plot <- ggplot(dca_df, aes(threshold, net_benefit, color = strategy)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~cohort) +
  scale_color_manual(values = c("Model" = "#c0392b", "Treat all" = "#2c3e50", "Treat none" = "#7f8c8d")) +
  coord_cartesian(xlim = c(0, 0.30)) +
  labs(x = "Threshold probability", y = "Net benefit", color = NULL, title = "Decision curve analysis of the primary sodium-dynamics model") +
  theme_bw() +
  theme(legend.position = "bottom")
save_plot(dca_plot, "figure4_dca_validation", width = 10, height = 6)

coef_df <- as.data.frame(coef(summary(sodium_fit))) %>%
  tibble::rownames_to_column("model_term") %>%
  transmute(
    variable = recode(
      model_term,
      `(Intercept)` = "Intercept",
      sodium_first_24h = "First sodium within 24 h",
      sodium_max_24h = "Maximum sodium within 24 h",
      sodium_delta_24h = "Sodium change within 24 h"
    ),
    model_term = model_term,
    unit = case_when(
      variable == "Intercept" ~ "not applicable",
      variable == "Sodium change within 24 h" ~ "per 1 mmol/L increase in last-minus-first sodium",
      TRUE ~ "per 1 mmol/L increase"
    ),
    coefficient_log_odds = Estimate,
    odds_ratio = if_else(variable == "Intercept", NA_real_, exp(Estimate)),
    odds_ratio_low = if_else(variable == "Intercept", NA_real_, exp(Estimate - 1.96 * `Std. Error`)),
    odds_ratio_high = if_else(variable == "Intercept", NA_real_, exp(Estimate + 1.96 * `Std. Error`)),
    p_value = `Pr(>|z|)`
  )
write_csv(coef_df, file.path(supp_dir, "supp_table13_sodium_only_coefficients.csv"))

coef_plot <- coef_df %>%
  filter(variable != "Intercept") %>%
  mutate(variable = reorder(variable, odds_ratio)) %>%
  ggplot(aes(odds_ratio, variable)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55") +
  geom_errorbar(aes(xmin = odds_ratio_low, xmax = odds_ratio_high), width = 0.18, color = "#2c6f9e", orientation = "y") +
  geom_point(size = 3, color = "#c0392b") +
  scale_x_log10() +
  labs(x = "Odds ratio per unit increase", y = NULL, title = "Coefficients of the primary sodium-dynamics model") +
  theme_bw()
save_plot(coef_plot, "figure5_sodium_coefficients", width = 8, height = 4.8)

if (!is.null(mimic_monitor) && !is.null(eicu_monitor)) {
  monitor_all <- bind_rows(mimic_monitor, eicu_monitor) %>%
    mutate(
      cohort = case_when(
        source_db == "mimic" & time_split == "train" ~ "MIMIC train",
        source_db == "mimic" & time_split == "internal_temporal_val" ~ "MIMIC internal temporal validation",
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
}

message("Public reproducible analysis completed.")
message("Tables saved to: ", table_dir)
message("Figures saved to: ", png_dir, " and ", tiff_dir)
