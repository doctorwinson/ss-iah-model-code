# Regression checks for metric direction, tied predictions, and input integrity.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "run_reproducible_analysis_public.R"
code <- parse(path)
env <- new.env(parent = globalenv())
suppressPackageStartupMessages(library(dplyr))
for (expr in code) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function"))) {
    eval(expr, envir = env)
  }
}
ap <- env$calc_auprc
y <- c(1, 0, 1, 0, 0, 1)
p <- c(.8, .8, .4, .4, .4, .1)
expected <- (1 / 3) * (1 / 2) + (1 / 3) * (2 / 5) + (1 / 3) * (3 / 6)
stopifnot(abs(ap(y, p) - expected) < 1e-12)
set.seed(17)
for (i in 1:100) {
  idx <- sample(seq_along(y))
  stopifnot(abs(ap(y[idx], p[idx]) - expected) < 1e-12)
}
stopifnot(ap(c(0, 1, 0, 1), rep(.2, 4)) == .5)
stopifnot(as.numeric(pROC::auc(env$risk_roc(c(0, 0, 1, 1), c(.9, .8, .2, .1)))) == 0)
bin1 <- env$make_calibration_bins(y, p, 4)
bin2 <- env$make_calibration_bins(rev(y), rev(p), 4)
stopifnot(isTRUE(all.equal(bin1, bin2)))
stopifnot(nrow(env$make_calibration_bins(y, rep(.5, 6), 10)) == 1)
stopifnot(is.na(env$calc_calibration(y, rep(.5, 6))$calibration_slope))
test_na <- c(139, 140, 141, 142, 142, 145)
test_coef <- c(-72, .5)
test_df <- tibble(sodium_last_24h = test_na, observed = y,
                  predicted_probability = plogis(test_coef[1] + test_coef[2] * test_na))
comparison <- env$sodium_threshold_comparison(test_df, test_coef)
stopifnot(comparison$fixed$alerts_n[comparison$fixed$sodium_cutoff_mmol_l == 142] == 3,
          all(comparison$mapping$discordant_alerts_n == 0),
          all(comparison$fixed$tp + comparison$fixed$fp + comparison$fixed$tn + comparison$fixed$fn == 6))
cat("PASS: tied average precision, fixed ROC direction, invariant calibration bins, constant-score handling\n")
cat("PASS: fixed sodium cutoffs, exact probability mapping, raw sodium ranking equivalence\n")
