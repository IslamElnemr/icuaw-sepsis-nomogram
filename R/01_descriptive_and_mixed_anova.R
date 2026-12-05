# ==============================================================================
# 01_descriptive_and_mixed_anova.R
# Baseline tables, Day 1 vs Day 7 paired analyses, Two-way Mixed ANOVA
# (Time x Group with partial eta-squared), and Spearman correlations.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
})

tables_dir <- file.path("output", "tables")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(file.path("data", "icuaw_sepsis_synthetic_n400.csv"), stringsAsFactors = FALSE) %>%
  mutate(
    ICUAW_grp = factor(ICUAW, levels = c(1, 0), labels = c("ICUAW", "Non-ICUAW")),
    Male      = as.integer(Sex == "Male")
  )

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

compare_cont <- function(data, var, label, group_col = "ICUAW", g1 = 1, g0 = 0, digits = 1) {
  xa <- na.omit(data[[var]])
  x1 <- na.omit(data[[var]][data[[group_col]] == g1])
  x0 <- na.omit(data[[var]][data[[group_col]] == g0])
  is_norm <- (shapiro.test(x1)$p.value >= 0.05) && (shapiro.test(x0)$p.value >= 0.05)
  f <- paste0("%.", digits, "f")

  if (is_norm) {
    tt <- t.test(x1, x0, var.equal = TRUE)
    tibble(
      Variable = label,
      Total    = sprintf(paste0(f, " \u00b1 ", f), mean(xa), sd(xa)),
      Group1   = sprintf(paste0(f, " \u00b1 ", f), mean(x1), sd(x1)),
      Group0   = sprintf(paste0(f, " \u00b1 ", f), mean(x0), sd(x0)),
      Test     = sprintf("t = %.2f", tt$statistic),
      p_value  = fmt_p(tt$p.value)
    )
  } else {
    wt <- suppressWarnings(wilcox.test(x1, x0))
    tibble(
      Variable = label,
      Total    = sprintf(paste0(f, " (", f, "\u2013", f, ")"), median(xa), quantile(xa, 0.25), quantile(xa, 0.75)),
      Group1   = sprintf(paste0(f, " (", f, "\u2013", f, ")"), median(x1), quantile(x1, 0.25), quantile(x1, 0.75)),
      Group0   = sprintf(paste0(f, " (", f, "\u2013", f, ")"), median(x0), quantile(x0, 0.25), quantile(x0, 0.75)),
      Test     = sprintf("U = %.1f", unname(wt$statistic)),
      p_value  = fmt_p(wt$p.value)
    )
  }
}

compare_bin <- function(data, var, label, group_col = "ICUAW", g1 = 1, g0 = 0) {
  x1 <- data[[var]][data[[group_col]] == g1]
  x0 <- data[[var]][data[[group_col]] == g0]
  e1 <- sum(x1, na.rm = TRUE); n1 <- sum(!is.na(x1))
  e0 <- sum(x0, na.rm = TRUE); n0 <- sum(!is.na(x0))
  tab <- matrix(c(e1, n1 - e1, e0, n0 - e0), nrow = 2, byrow = TRUE)
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  use_chi <- all(chi$expected >= 5)
  p <- if (use_chi) chi$p.value else fisher.test(tab)$p.value
  tibble(
    Variable = label,
    Total    = sprintf("%d (%.1f%%)", e1 + e0, 100 * (e1 + e0) / (n1 + n0)),
    Group1   = sprintf("%d (%.1f%%)", e1, 100 * e1 / n1),
    Group0   = sprintf("%d (%.1f%%)", e0, 100 * e0 / n0),
    Test     = if (use_chi) sprintf("chi2 = %.2f", chi$statistic) else "Fisher's exact",
    p_value  = fmt_p(p)
  )
}

# Table 1: Baseline, Severity, Biomarkers, Ultrasound & Outcomes by ICUAW
table_main <- bind_rows(
  compare_cont(df, "Age",            "Age, years"),
  compare_bin(df,  "Male",           "Male sex, n (%)"),
  compare_cont(df, "BMI",            "BMI, kg/m2"),
  compare_bin(df,  "DM",             "Diabetes mellitus, n (%)"),
  compare_bin(df,  "Septic_shock",   "Septic shock (Day 1), n (%)"),
  compare_bin(df,  "MV_D1",          "Mechanical ventilation (Day 1), n (%)"),
  compare_cont(df, "APACHE_II",      "APACHE II score"),
  compare_cont(df, "SOFA_D1",        "SOFA score (Day 1)"),
  compare_cont(df, "SOFA_D7",        "SOFA score (Day 7)"),
  compare_cont(df, "Albumin_D1",     "Albumin Day 1, g/dL", digits = 2),
  compare_cont(df, "CRP_D1",         "CRP Day 1, mg/L"),
  compare_cont(df, "PCT_D1",         "Procalcitonin Day 1, ng/mL", digits = 2),
  compare_cont(df, "RF_MT_D1",       "RF-MT Day 1, mm", digits = 2),
  compare_cont(df, "VITH_D1",        "VITH Day 1, mm", digits = 2),
  compare_cont(df, "RF_CSA_D1",      "RF-CSA Day 1, cm2", digits = 2),
  compare_cont(df, "RF_MT_red_pct",  "Relative reduction in RF-MT, %"),
  compare_cont(df, "VITH_red_pct",   "Relative reduction in VITH, %"),
  compare_cont(df, "RF_CSA_red_pct", "Relative reduction in RF-CSA, %"),
  compare_cont(df, "MRC_sum",        "MRC sum score (defines ICUAW)"),
  compare_bin(df,  "MV_any",         "Need for MV, n (%)"),
  compare_cont(filter(df, MV_any == 1), "MV_duration_days", "MV duration (ventilated only), days"),
  compare_cont(df, "ICU_LOS_days",   "ICU length of stay, days"),
  compare_bin(df,  "ICU_mortality",  "ICU mortality, n (%)")
) %>%
  rename(ICUAW = Group1, Non_ICUAW = Group0)

write.csv(table_main, file.path(tables_dir, "Table1_baseline_and_outcomes_by_ICUAW.csv"), row.names = FALSE)

# Table 2: Two-way Mixed ANOVA (Time x Group) for Muscle Ultrasound & Albumin
run_mixed_anova <- function(data, col_d1, col_d7, label) {
  long <- data %>%
    select(ID, ICUAW_grp, all_of(c(col_d1, col_d7))) %>%
    pivot_longer(cols = all_of(c(col_d1, col_d7)), names_to = "Time", values_to = "Val") %>%
    mutate(Time = factor(Time, levels = c(col_d1, col_d7), labels = c("Day 1", "Day 7")),
           ID   = factor(ID))

  fit <- summary(aov(Val ~ ICUAW_grp * Time + Error(ID / Time), data = long))
  b_tab <- fit[["Error: ID"]][[1]]
  w_tab <- fit[["Error: ID:Time"]][[1]]

  extract_eff <- function(tab, row_name, eff_label) {
    ss_e <- tab[row_name, "Sum Sq"]
    ss_r <- tab["Residuals", "Sum Sq"]
    eta2 <- ss_e / (ss_e + ss_r)
    tibble(
      Variable = label,
      Effect   = eff_label,
      F_stat   = sprintf("F(%d, %d) = %.2f", tab[row_name, "Df"], tab["Residuals", "Df"], tab[row_name, "F value"]),
      p_value  = fmt_p(tab[row_name, "Pr(>F)"]),
      eta_p2   = round(eta2, 3)
    )
  }

  bind_rows(
    extract_eff(w_tab, "Time",           "Time (Day 1 vs Day 7)"),
    extract_eff(b_tab, "ICUAW_grp",      "Group (ICUAW vs Non-ICUAW)"),
    extract_eff(w_tab, "ICUAW_grp:Time", "Time x Group Interaction")
  )
}

table_anova <- bind_rows(
  run_mixed_anova(df, "RF_MT_D1",   "RF_MT_D7",   "RF-MT (mm)"),
  run_mixed_anova(df, "VITH_D1",    "VITH_D7",    "VITH (mm)"),
  run_mixed_anova(df, "RF_CSA_D1",  "RF_CSA_D7",  "RF-CSA (cm2)"),
  run_mixed_anova(df, "Albumin_D1", "Albumin_D7", "Albumin (g/dL)")
)
write.csv(table_anova, file.path(tables_dir, "Table2_two_way_mixed_ANOVA.csv"), row.names = FALSE)

# Table 3: Spearman correlations of relative muscle reductions with outcomes
corr_targets <- list(
  list(var = "SOFA_D1",          label = "SOFA score (Day 1)",       sub = NULL),
  list(var = "SOFA_D7",          label = "SOFA score (Day 7)",       sub = NULL),
  list(var = "APACHE_II",        label = "APACHE II score",          sub = NULL),
  list(var = "MRC_sum",          label = "MRC sum score",            sub = NULL),
  list(var = "MV_duration_days", label = "MV duration (MV_any = 1)", sub = "MV_any"),
  list(var = "ICU_LOS_days",     label = "ICU length of stay",       sub = NULL),
  list(var = "Albumin_D1",       label = "Albumin (Day 1)",          sub = NULL),
  list(var = "CRP_D1",           label = "CRP (Day 1)",              sub = NULL),
  list(var = "PCT_D1",           label = "Procalcitonin (Day 1)",    sub = NULL)
)

table_corr <- bind_rows(lapply(corr_targets, function(t) {
  d <- if (is.null(t$sub)) df else filter(df, .data[[t$sub]] == 1)
  c1 <- suppressWarnings(cor.test(d$RF_MT_red_pct,  d[[t$var]], method = "spearman"))
  c2 <- suppressWarnings(cor.test(d$VITH_red_pct,   d[[t$var]], method = "spearman"))
  c3 <- suppressWarnings(cor.test(d$RF_CSA_red_pct, d[[t$var]], method = "spearman"))
  tibble(
    Variable  = t$label,
    RF_MT_rs  = round(unname(c1$estimate), 3), RF_MT_p  = fmt_p(c1$p.value),
    VITH_rs   = round(unname(c2$estimate), 3), VITH_p   = fmt_p(c2$p.value),
    RF_CSA_rs = round(unname(c3$estimate), 3), RF_CSA_p = fmt_p(c3$p.value)
  )
}))
write.csv(table_corr, file.path(tables_dir, "Table3_spearman_correlations.csv"), row.names = FALSE)

cat("Descriptive & Mixed ANOVA tables saved to:", normalizePath(tables_dir), "\n")
