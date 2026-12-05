# ==============================================================================
# 02_nomogram_and_validation.R
# TRIPOD-compliant clinical prediction model development & validation:
#   - Univariable screening (P < 0.10) + Backward Elimination (P > 0.05) + VIF
#   - Discrimination (AUC, 95% DeLong CI, Youden cut-off, DeLong comparison)
#   - Calibration (Hosmer-Lemeshow test, Calibration slope & intercept, Brier)
#   - Internal validation: 500 bootstrap resamples (repeating full selection)
#     with optimism-corrected AUC, slope, Brier, & predictor selection stability
#   - Decision Curve Analysis (DCA) & ICU Mortality multivariable logistic model
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(car)
  library(pROC)
})

tables_dir <- file.path("output", "tables")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(file.path("data", "icuaw_sepsis_synthetic_n400.csv"), stringsAsFactors = FALSE) %>%
  mutate(Male = as.integer(Sex == "Male"))

dev <- df %>% filter(Set == "Derivation")
val <- df %>% filter(Set == "Validation")

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

# ------------------------------------------------------------------------------
# 1. Univariable Logistic Regression Screening in Derivation Cohort (P < 0.10)
# ------------------------------------------------------------------------------
candidates <- c(
  "Age", "Male", "BMI", "DM", "HTN", "HF", "CKD", "CLD", "Malignancy",
  "Septic_shock", "MV_D1", "APACHE_II", "SOFA_D1",
  "Albumin_D1", "CRP_D1", "PCT_D1", "Lactate_D1",
  "RF_MT_D1", "VITH_D1", "RF_CSA_D1",
  "RF_MT_red_pct", "VITH_red_pct", "RF_CSA_red_pct"
)

uni_tab <- bind_rows(lapply(candidates, function(v) {
  m  <- glm(reformulate(v, "ICUAW"), data = dev, family = binomial())
  s  <- summary(m)$coefficients[2, ]
  ci <- suppressMessages(confint.default(m)[2, ])
  tibble(
    Variable = v,
    B        = round(s[1], 3),
    SE       = round(s[2], 3),
    OR       = round(exp(s[1]), 3),
    CI_low   = round(exp(ci[1]), 3),
    CI_high  = round(exp(ci[2]), 3),
    p_raw    = s[4],
    p_value  = fmt_p(s[4])
  )
}))
write.csv(select(uni_tab, -p_raw), file.path(tables_dir, "Table4_univariable_logistic_derivation.csv"), row.names = FALSE)

screened_vars <- uni_tab %>% filter(p_raw < 0.10) %>% pull(Variable)

# ------------------------------------------------------------------------------
# 2. Full Multivariable Model (VIF) & Backward Elimination (P > 0.05)
# ------------------------------------------------------------------------------
backward_elim <- function(data, vars, p_cut = 0.05) {
  cur_vars <- vars
  steps <- list()
  step_i <- 1L
  repeat {
    if (length(cur_vars) <= 1) break
    m  <- glm(reformulate(cur_vars, "ICUAW"), data = data, family = binomial())
    cf <- summary(m)$coefficients[-1, , drop = FALSE]
    p_vals <- cf[, 4]
    max_idx <- which.max(p_vals)
    if (p_vals[max_idx] <= p_cut) break
    rem_var <- rownames(cf)[max_idx]
    steps[[step_i]] <- tibble(Step = step_i, Removed = rem_var, p_at_removal = round(p_vals[max_idx], 3))
    cur_vars <- setdiff(cur_vars, rem_var)
    step_i <- step_i + 1L
  }
  final_mod <- glm(reformulate(cur_vars, "ICUAW"), data = data, family = binomial())
  list(model = final_mod, vars = cur_vars, steps = bind_rows(steps))
}

full_mod <- glm(reformulate(screened_vars, "ICUAW"), data = dev, family = binomial())
full_cf  <- summary(full_mod)$coefficients[-1, , drop = FALSE]
full_ci  <- suppressMessages(confint.default(full_mod)[-1, , drop = FALSE])
full_vif <- car::vif(full_mod)

table_full <- tibble(
  Variable = rownames(full_cf),
  B        = round(full_cf[, 1], 3),
  SE       = round(full_cf[, 2], 3),
  aOR      = round(exp(full_cf[, 1]), 3),
  CI_low   = round(exp(full_ci[, 1]), 3),
  CI_high  = round(exp(full_ci[, 2]), 3),
  p_value  = fmt_p(full_cf[, 4]),
  VIF      = round(as.numeric(full_vif), 2)
)
write.csv(table_full, file.path(tables_dir, "Table5_full_multivariable_VIF.csv"), row.names = FALSE)

be <- backward_elim(dev, screened_vars, p_cut = 0.05)
final_mod  <- be$model
final_vars <- be$vars
write.csv(be$steps, file.path(tables_dir, "Table6_backward_elimination_steps.csv"), row.names = FALSE)

fin_cf  <- summary(final_mod)$coefficients
fin_ci  <- suppressMessages(confint.default(final_mod))
fin_vif <- if (length(final_vars) > 1) c(NA_real_, as.numeric(car::vif(final_mod))) else c(NA_real_, NA_real_)

table_final <- tibble(
  Variable = rownames(fin_cf),
  B        = round(fin_cf[, 1], 4),
  SE       = round(fin_cf[, 2], 4),
  Wald     = round((fin_cf[, 3])^2, 2),
  aOR      = c(NA_real_, round(exp(fin_cf[-1, 1]), 3)),
  CI_low   = c(NA_real_, round(exp(fin_ci[-1, 1]), 3)),
  CI_high  = c(NA_real_, round(exp(fin_ci[-1, 2]), 3)),
  p_value  = fmt_p(fin_cf[, 4]),
  VIF      = round(fin_vif, 2)
)
write.csv(table_final, file.path(tables_dir, "Table7_final_nomogram_model.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. Discrimination & Calibration (Derivation vs Validation)
# ------------------------------------------------------------------------------
hosmer_lemeshow <- function(y, p, g = 10) {
  brks <- unique(quantile(p, probs = seq(0, 1, length.out = g + 1)))
  grp  <- cut(p, breaks = brks, include.lowest = TRUE)
  tab  <- tibble(y = y, p = p, grp = grp) %>%
    group_by(grp) %>%
    summarise(
      n = n(), obs1 = sum(y), exp1 = sum(p),
      obs0 = sum(1 - y), exp0 = sum(1 - p), .groups = "drop"
    )
  chi2 <- sum((tab$obs1 - tab$exp1)^2 / pmax(1e-6, tab$exp1) +
              (tab$obs0 - tab$exp0)^2 / pmax(1e-6, tab$exp0))
  df_hl <- max(1, nrow(tab) - 2)
  list(chi2 = chi2, p = 1 - pchisq(chi2, df = df_hl), table = tab)
}

eval_model <- function(y, p, cutoff = NULL) {
  rc <- pROC::roc(y, p, direction = "<", quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(rc, method = "delong"))
  if (is.null(cutoff)) {
    cutoff <- pROC::coords(rc, "best", best.method = "youden", ret = "threshold", transpose = FALSE)[1, 1]
  }
  pred <- as.integer(p >= cutoff)
  tp <- sum(pred == 1 & y == 1); fp <- sum(pred == 1 & y == 0)
  tn <- sum(pred == 0 & y == 0); fn <- sum(pred == 0 & y == 1)

  lp <- qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  cal_slope_mod <- glm(y ~ lp, family = binomial())
  cal_int_mod   <- glm(y ~ offset(lp), family = binomial())
  hl <- hosmer_lemeshow(y, p, g = 10)

  list(
    auc = ci[2], auc_lo = ci[1], auc_hi = ci[3], cutoff = cutoff,
    sens = 100 * tp / (tp + fn), spec = 100 * tn / (tn + fp),
    ppv  = 100 * tp / (tp + fp), npv  = 100 * tn / (tn + fn),
    acc  = 100 * (tp + tn) / length(y),
    hl_chi2 = hl$chi2, hl_p = hl$p,
    cal_slope = unname(coef(cal_slope_mod)[2]),
    cal_intercept = unname(coef(cal_int_mod)[1]),
    brier = mean((y - p)^2),
    rc = rc
  )
}

p_dev <- predict(final_mod, newdata = dev, type = "response")
p_val <- predict(final_mod, newdata = val, type = "response")

ev_dev <- eval_model(dev$ICUAW, p_dev)
ev_val <- eval_model(val$ICUAW, p_val, cutoff = ev_dev$cutoff)

rc_val_rfcsa <- pROC::roc(val$ICUAW, val$RF_CSA_red_pct, direction = "<", quiet = TRUE)
delong_val   <- pROC::roc.test(ev_val$rc, rc_val_rfcsa, method = "delong", paired = TRUE)

table_perf <- tibble(
  Measure = c(
    "AUC (95% CI)", "Youden Cut-off", "Sensitivity (%)", "Specificity (%)",
    "PPV (%)", "NPV (%)", "Accuracy (%)",
    "Hosmer-Lemeshow chi2 (p)", "Calibration Slope", "Calibration Intercept", "Brier Score"
  ),
  Derivation = c(
    sprintf("%.3f (%.3f to %.3f)", ev_dev$auc, ev_dev$auc_lo, ev_dev$auc_hi),
    sprintf("%.3f", ev_dev$cutoff),
    sprintf("%.1f", ev_dev$sens), sprintf("%.1f", ev_dev$spec),
    sprintf("%.1f", ev_dev$ppv),  sprintf("%.1f", ev_dev$npv), sprintf("%.1f", ev_dev$acc),
    sprintf("%.2f (%s)", ev_dev$hl_chi2, fmt_p(ev_dev$hl_p)),
    sprintf("%.3f", ev_dev$cal_slope), sprintf("%.3f", ev_dev$cal_intercept), sprintf("%.3f", ev_dev$brier)
  ),
  Validation = c(
    sprintf("%.3f (%.3f to %.3f)", ev_val$auc, ev_val$auc_lo, ev_val$auc_hi),
    sprintf("%.3f", ev_val$cutoff),
    sprintf("%.1f", ev_val$sens), sprintf("%.1f", ev_val$spec),
    sprintf("%.1f", ev_val$ppv),  sprintf("%.1f", ev_val$npv), sprintf("%.1f", ev_val$acc),
    sprintf("%.2f (%s)", ev_val$hl_chi2, fmt_p(ev_val$hl_p)),
    sprintf("%.3f", ev_val$cal_slope), sprintf("%.3f", ev_val$cal_intercept), sprintf("%.3f", ev_val$brier)
  )
)
write.csv(table_perf, file.path(tables_dir, "Table8_model_performance_derivation_validation.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. Bootstrap Internal Validation (B = 500, Repeating Full Backward Selection)
# ------------------------------------------------------------------------------
set.seed(2026)
B <- 500
n_dev <- nrow(dev)
opt_auc   <- numeric(B)
opt_slope <- numeric(B)
opt_brier <- numeric(B)
sel_mat   <- matrix(0L, nrow = B, ncol = length(screened_vars), dimnames = list(NULL, screened_vars))

for (b in seq_len(B)) {
  idx <- sample.int(n_dev, n_dev, replace = TRUE)
  d_b <- dev[idx, ]
  be_b <- suppressWarnings(backward_elim(d_b, screened_vars, p_cut = 0.05))
  sel_mat[b, be_b$vars] <- 1L

  p_boot <- predict(be_b$model, newdata = d_b, type = "response")
  p_orig <- predict(be_b$model, newdata = dev, type = "response")

  auc_boot <- as.numeric(pROC::auc(pROC::roc(d_b$ICUAW, p_boot, direction = "<", quiet = TRUE)))
  auc_orig <- as.numeric(pROC::auc(pROC::roc(dev$ICUAW, p_orig, direction = "<", quiet = TRUE)))
  opt_auc[b] <- auc_boot - auc_orig

  lp_orig <- qlogis(pmin(pmax(p_orig, 1e-6), 1 - 1e-6))
  sl_orig <- unname(coef(suppressWarnings(glm(dev$ICUAW ~ lp_orig, family = binomial())))[2])
  opt_slope[b] <- 1.0 - sl_orig

  opt_brier[b] <- mean((d_b$ICUAW - p_boot)^2) - mean((dev$ICUAW - p_orig)^2)
}

table_boot <- tibble(
  Measure             = c("AUC", "Calibration Slope", "Brier Score"),
  Apparent            = round(c(ev_dev$auc, 1.0, ev_dev$brier), 3),
  Optimism            = round(c(mean(opt_auc), mean(opt_slope), mean(opt_brier)), 3),
  Optimism_Corrected  = round(c(ev_dev$auc - mean(opt_auc), 1.0 - mean(opt_slope), ev_dev$brier - mean(opt_brier)), 3)
)
write.csv(table_boot, file.path(tables_dir, "Table9_bootstrap_internal_validation.csv"), row.names = FALSE)

table_sel_freq <- tibble(
  Variable = colnames(sel_mat),
  Selection_Frequency_Pct = round(100 * colMeans(sel_mat), 1)
) %>%
  arrange(desc(Selection_Frequency_Pct))
write.csv(table_sel_freq, file.path(tables_dir, "Table10_bootstrap_selection_frequencies.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5. Secondary Outcome: Multivariable Logistic Regression for ICU Mortality
# ------------------------------------------------------------------------------
m_mort <- glm(ICU_mortality ~ RF_CSA_red_pct + SOFA_D1 + Age, data = df, family = binomial())
mc <- summary(m_mort)$coefficients[-1, , drop = FALSE]
mci <- suppressMessages(confint.default(m_mort)[-1, , drop = FALSE])
table_mort <- tibble(
  Variable = rownames(mc),
  B        = round(mc[, 1], 3),
  SE       = round(mc[, 2], 3),
  aOR      = round(exp(mc[, 1]), 3),
  CI_low   = round(exp(mci[, 1]), 3),
  CI_high  = round(exp(mci[, 2]), 3),
  p_value  = fmt_p(mc[, 4])
)
write.csv(table_mort, file.path(tables_dir, "Table11_multivariable_ICU_mortality.csv"), row.names = FALSE)

# Save model objects for figure script
saveRDS(list(final_mod = final_mod, final_vars = final_vars, ev_dev = ev_dev, ev_val = ev_val,
             p_dev = p_dev, p_val = p_val, delong_val = delong_val),
        file = file.path("output", "nomogram_model_objects.rds"))

cat(sprintf("Nomogram modeling complete! Final predictors: %s\n", paste(final_vars, collapse = ", ")))
cat(sprintf("Derivation AUC = %.3f | Validation AUC = %.3f | Optimism-corrected AUC = %.3f\n",
            ev_dev$auc, ev_val$auc, ev_dev$auc - mean(opt_auc)))
cat(sprintf("Validation DeLong vs RF-CSA alone: Z = %.2f, p = %s\n",
            delong_val$statistic, fmt_p(delong_val$p.value)))
