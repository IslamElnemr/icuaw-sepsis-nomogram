# ==============================================================================
# 03_generate_figures.R
# Generates publication-ready 300-dpi Figures 1-7:
#   Figure 1: Relative reduction (Day 1 -> Day 7) in muscle ultrasound parameters
#   Figure 2: Mixed ANOVA interaction plots (Day 1 vs Day 7 by ICUAW group)
#   Figure 3: ROC curves in Derivation (n = 280) and Validation (n = 120) cohorts
#   Figure 4: Calibration plots (LOWESS + deciles with 95% CIs)
#   Figure 5: Decision Curve Analysis (DCA) in Validation cohort
#   Figure 6: Clinical Prediction Nomogram (pure ggplot2, 300 dpi)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(pROC)
  library(scales)
})

fig_dir <- file.path("output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

df <- read.csv(file.path("data", "icuaw_sepsis_synthetic_n400.csv"), stringsAsFactors = FALSE) %>%
  mutate(ICUAW_grp = factor(ICUAW, levels = c(1, 0), labels = c("ICUAW", "Non-ICUAW")))
dev <- df %>% filter(Set == "Derivation")
val <- df %>% filter(Set == "Validation")

objs      <- readRDS(file.path("output", "nomogram_model_objects.rds"))
final_mod <- objs$final_mod
ev_dev    <- objs$ev_dev
ev_val    <- objs$ev_val
p_dev     <- objs$p_dev
p_val     <- objs$p_val

cols_grp <- c("ICUAW" = "#C0392B", "Non-ICUAW" = "#2980B9")
base_thm <- theme_classic(base_size = 11.5) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 11.5))

# ------------------------------------------------------------------------------
# Figure 1: Muscle Ultrasound Relative Reductions (Box + Jitter)
# ------------------------------------------------------------------------------
us_red <- df %>%
  select(ICUAW_grp, RF_MT_red_pct, VITH_red_pct, RF_CSA_red_pct) %>%
  pivot_longer(-ICUAW_grp, names_to = "Metric", values_to = "Red_pct") %>%
  mutate(Metric = factor(Metric,
                         levels = c("RF_MT_red_pct", "VITH_red_pct", "RF_CSA_red_pct"),
                         labels = c("RF-MT (%)", "VITH (%)", "RF-CSA (%)")))

set.seed(42)
fig1 <- ggplot(us_red, aes(x = ICUAW_grp, y = Red_pct, fill = ICUAW_grp)) +
  geom_boxplot(width = 0.52, alpha = 0.35, outlier.shape = NA) +
  geom_jitter(aes(color = ICUAW_grp), width = 0.14, size = 1.4, alpha = 0.75) +
  scale_fill_manual(values = cols_grp, guide = "none") +
  scale_color_manual(values = cols_grp, guide = "none") +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = "Relative Muscle Reduction, Day 1 to Day 7 (%)") +
  base_thm

ggsave(file.path(fig_dir, "Figure1_muscle_reduction_boxplots.png"), fig1, width = 10.8, height = 4.3, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 2: Mixed ANOVA Interaction Plots (Mean +/- 95% CI)
# ------------------------------------------------------------------------------
make_int_panel <- function(d1, d7, title_txt) {
  long <- df %>%
    select(ICUAW_grp, all_of(c(d1, d7))) %>%
    pivot_longer(-ICUAW_grp, names_to = "Day", values_to = "Val") %>%
    mutate(Day = factor(Day, levels = c(d1, d7), labels = c("Day 1", "Day 7"))) %>%
    group_by(ICUAW_grp, Day) %>%
    summarise(
      n_obs = sum(!is.na(Val)),
      m     = mean(Val, na.rm = TRUE),
      ci    = qt(0.975, df = pmax(1, n_obs - 1)) * sd(Val, na.rm = TRUE) / sqrt(n_obs),
      .groups = "drop"
    )
  ggplot(long, aes(x = Day, y = m, color = ICUAW_grp, group = ICUAW_grp)) +
    geom_line(linewidth = 1.15) +
    geom_errorbar(aes(ymin = m - ci, ymax = m + ci), width = 0.08, linewidth = 0.85) +
    geom_point(size = 2.8) +
    scale_color_manual(values = cols_grp, name = NULL) +
    labs(x = NULL, y = NULL, title = title_txt) +
    base_thm +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 11.5))
}

fig2 <- (make_int_panel("RF_MT_D1", "RF_MT_D7", "RF-MT (mm)") |
         make_int_panel("VITH_D1",  "VITH_D7",  "VITH (mm)") |
         make_int_panel("RF_CSA_D1","RF_CSA_D7","RF-CSA (cm2)")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Figure2_mixed_ANOVA_interactions.png"), fig2, width = 11.0, height = 4.4, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 3: ROC Curves (Derivation vs Validation Cohorts)
# ------------------------------------------------------------------------------
roc_panel <- function(data, p_mod, title_txt) {
  mk <- function(y, x, nm, dir = "<") {
    rc <- pROC::roc(y, x, direction = dir, quiet = TRUE)
    a  <- as.numeric(pROC::auc(rc))
    tibble(fpr = 1 - rc$specificities, tpr = rc$sensitivities,
           curve = sprintf("%s (AUC %.3f)", nm, a)) %>% arrange(fpr, tpr)
  }
  d <- bind_rows(
    mk(data$ICUAW, p_mod,                "Nomogram model", "<"),
    mk(data$ICUAW, data$RF_CSA_red_pct,  "Delta RF-CSA%",  "<"),
    mk(data$ICUAW, data$CRP_D1,          "CRP Day 1",      "<"),
    mk(data$ICUAW, data$APACHE_II,       "APACHE II",      "<"),
    mk(data$ICUAW, data$Albumin_D1,      "Albumin Day 1",  ">")
  )
  lv <- unique(d$curve)
  d$curve <- factor(d$curve, levels = lv)
  cols <- setNames(c("#1B365D", "#8E44AD", "#C0392B", "#16A085", "#2980B9"), lv)
  lw   <- setNames(c(1.4, 0.9, 0.85, 0.85, 0.85), lv)
  lt   <- setNames(c("solid", "dashed", "dotdash", "longdash", "dotted"), lv)

  ggplot(d, aes(x = fpr, y = tpr, color = curve, linewidth = curve, linetype = curve)) +
    geom_abline(slope = 1, intercept = 0, color = "grey65", linetype = "dotted") +
    geom_path() +
    scale_color_manual(values = cols, name = NULL) +
    scale_linewidth_manual(values = lw, guide = "none") +
    scale_linetype_manual(values = lt, name = NULL) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "1 - Specificity", y = "Sensitivity", title = title_txt) +
    base_thm +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = c(0.62, 0.22),
      legend.background = element_rect(fill = scales::alpha("white", 0.88), color = NA),
      legend.text = element_text(size = 8.8)
    )
}

fig3 <- roc_panel(dev, p_dev, sprintf("Derivation Cohort (n = %d)", nrow(dev))) |
        roc_panel(val, p_val, sprintf("Validation Cohort (n = %d)", nrow(val)))
ggsave(file.path(fig_dir, "Figure3_ROC_derivation_validation.png"), fig3, width = 11.4, height = 5.4, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 4: Calibration Plots (LOWESS + Decile Points with 95% Wilson CI)
# ------------------------------------------------------------------------------
cal_panel <- function(y, p, ev, title_txt) {
  brks <- unique(quantile(p, probs = seq(0, 1, length.out = 11)))
  dec <- tibble(y = y, p = p, bin = cut(p, breaks = brks, include.lowest = TRUE)) %>%
    group_by(bin) %>%
    summarise(
      pred = mean(p), obs = mean(y), n = n(), e = sum(y), .groups = "drop"
    ) %>%
    rowwise() %>%
    mutate(
      lo = binom.test(e, n)$conf.int[1],
      hi = binom.test(e, n)$conf.int[2]
    ) %>% ungroup()

  lo_fit <- lowess(p, y, f = 0.65)
  lo_df  <- tibble(x = lo_fit$x, y = pmin(1, pmax(0, lo_fit$y)))

  annot <- sprintf("H-L chi2 = %.2f, p = %.3f\nSlope = %.2f, Intercept = %.2f\nBrier = %.3f",
                   ev$hl_chi2, ev$hl_p, ev$cal_slope, ev$cal_intercept, ev$brier)

  ggplot() +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.8) +
    geom_line(data = lo_df, aes(x = x, y = y), color = "#C0392B", linewidth = 1.1) +
    geom_errorbar(data = dec, aes(x = pred, ymin = lo, ymax = hi), width = 0.02, color = "#1B365D", linewidth = 0.65) +
    geom_point(data = dec, aes(x = pred, y = obs), color = "#1B365D", size = 2.6) +
    annotate("text", x = 0.52, y = 0.14, label = annot, hjust = 0, vjust = 0, size = 3.4, color = "#1E293B") +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Predicted Probability of ICUAW", y = "Observed Proportion", title = title_txt) +
    base_thm +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

fig4 <- cal_panel(dev$ICUAW, p_dev, ev_dev, "Calibration — Derivation Cohort") |
        cal_panel(val$ICUAW, p_val, ev_val, "Calibration — Validation Cohort")
ggsave(file.path(fig_dir, "Figure4_calibration_plots.png"), fig4, width = 11.0, height = 5.2, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 5: Decision Curve Analysis (DCA) in Validation Cohort
# ------------------------------------------------------------------------------
calc_nb <- function(y, p, thresholds) {
  n <- length(y)
  sapply(thresholds, function(pt) {
    tp <- sum(p >= pt & y == 1)
    fp <- sum(p >= pt & y == 0)
    (tp / n) - (fp / n) * (pt / (1 - pt))
  })
}

pts <- seq(0.01, 0.88, by = 0.01)
m_rf_only <- glm(ICUAW ~ RF_CSA_red_pct, data = dev, family = binomial())
p_val_rf  <- predict(m_rf_only, newdata = val, type = "response")

prev_val <- mean(val$ICUAW)
dca_df <- tibble(
  Threshold  = rep(pts, 4),
  NetBenefit = c(
    calc_nb(val$ICUAW, p_val, pts),
    calc_nb(val$ICUAW, p_val_rf, pts),
    prev_val - (1 - prev_val) * (pts / (1 - pts)),
    rep(0, length(pts))
  ),
  Strategy = factor(
    rep(c("Nomogram Model", "Delta RF-CSA% Alone", "Treat All", "Treat None"), each = length(pts)),
    levels = c("Nomogram Model", "Delta RF-CSA% Alone", "Treat All", "Treat None")
  )
)

fig5 <- ggplot(dca_df, aes(x = Threshold, y = NetBenefit, color = Strategy, linetype = Strategy, linewidth = Strategy)) +
  geom_line() +
  scale_color_manual(values = c("#1B365D", "#8E44AD", "grey50", "black"), name = NULL) +
  scale_linetype_manual(values = c("solid", "dashed", "solid", "solid"), name = NULL) +
  scale_linewidth_manual(values = c(1.3, 0.95, 0.85, 0.85), guide = "none") +
  coord_cartesian(ylim = c(-0.08, max(prev_val + 0.05, 0.50))) +
  labs(x = "Threshold Probability", y = "Net Benefit",
       title = "Decision Curve Analysis — Validation Cohort") +
  base_thm +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = c(0.78, 0.82),
    legend.background = element_rect(fill = scales::alpha("white", 0.9), color = NA)
  )

ggsave(file.path(fig_dir, "Figure5_decision_curve_analysis.png"), fig5, width = 7.6, height = 5.2, dpi = 300)

# ------------------------------------------------------------------------------
# Figure 6: Publication-Ready Clinical Nomogram (Pure ggplot2)
# ------------------------------------------------------------------------------
cf <- coef(final_mod)
b0 <- unname(cf["(Intercept)"])
pred_names <- setdiff(names(cf), "(Intercept)")

# Pretty labels and sensible clinical tick ranges
label_map <- c(
  APACHE_II      = "APACHE II Score",
  Albumin_D1     = "Albumin D1 (g/dL)",
  CRP_D1         = "CRP D1 (mg/L)",
  RF_CSA_red_pct = "Delta RF-CSA (%)",
  SOFA_D1        = "SOFA Score D1",
  Age            = "Age (years)",
  Septic_shock   = "Septic Shock (0/1)"
)

ranges <- lapply(pred_names, function(v) {
  rng <- range(dev[[v]], na.rm = TRUE)
  pretty(rng, n = 6)
})
names(ranges) <- pred_names

# Linear predictor contributions & 0-100 points scaling
contrib_ranges <- sapply(pred_names, function(v) {
  b <- unname(cf[v])
  vals <- ranges[[v]]
  abs(b) * (max(vals) - min(vals))
})
max_span <- max(contrib_ranges)
pt_scale <- 100 / max_span

# Build axis segments and ticks for ggplot2 nomogram
y_levels <- rev(c("Points", pred_names, "Total Points", "Risk of ICUAW"))
y_pos <- setNames(seq_along(y_levels), y_levels)

seg_rows  <- list()
tick_rows <- list()

# 1) Points axis (0 to 100)
seg_rows[[1]] <- tibble(axis = "Points", x0 = 0, x1 = 100, y = y_pos["Points"])
pts_ticks <- seq(0, 100, by = 10)
tick_rows[[1]] <- tibble(axis = "Points", x = pts_ticks, y = y_pos["Points"], lab = as.character(pts_ticks))

min_lp_sum <- b0
max_pts_sum <- 0

for (v in pred_names) {
  b <- unname(cf[v])
  vals <- ranges[[v]]
  c_vals <- b * vals
  c_min  <- min(c_vals)
  min_lp_sum <- min_lp_sum + c_min
  x_pts  <- (c_vals - c_min) * pt_scale
  max_pts_sum <- max_pts_sum + max(x_pts)

  seg_rows[[length(seg_rows) + 1]] <- tibble(axis = v, x0 = min(x_pts), x1 = max(x_pts), y = y_pos[v])
  tick_rows[[length(tick_rows) + 1]] <- tibble(axis = v, x = x_pts, y = y_pos[v], lab = as.character(vals))
}

# Total Points axis (mapped linearly to 0..100 visual width)
tot_max_nice <- ceiling(max_pts_sum / 40) * 40
tot_ticks <- seq(0, tot_max_nice, by = max(20, round(tot_max_nice / 7, -1)))
seg_rows[[length(seg_rows) + 1]] <- tibble(axis = "Total Points", x0 = 0, x1 = 100, y = y_pos["Total Points"])
tick_rows[[length(tick_rows) + 1]] <- tibble(
  axis = "Total Points",
  x    = 100 * tot_ticks / tot_max_nice,
  y    = y_pos["Total Points"],
  lab  = as.character(tot_ticks)
)

# Risk probability axis (mapped to same Total Points visual coordinates)
risk_probs <- c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99)
risk_lp    <- qlogis(risk_probs)
risk_pts   <- (risk_lp - min_lp_sum) * pt_scale
keep_r     <- risk_pts >= 0 & risk_pts <= tot_max_nice
risk_x     <- 100 * risk_pts[keep_r] / tot_max_nice

seg_rows[[length(seg_rows) + 1]] <- tibble(axis = "Risk of ICUAW", x0 = min(risk_x), x1 = max(risk_x), y = y_pos["Risk of ICUAW"])
tick_rows[[length(tick_rows) + 1]] <- tibble(
  axis = "Risk of ICUAW", x = risk_x, y = y_pos["Risk of ICUAW"],
  lab = as.character(risk_probs[keep_r])
)

seg_df  <- bind_rows(seg_rows)
tick_df <- bind_rows(tick_rows)
axis_labels <- tibble(
  y = y_pos,
  lab = ifelse(names(y_pos) %in% names(label_map), label_map[names(y_pos)], names(y_pos))
)

fig6 <- ggplot() +
  geom_segment(data = seg_df, aes(x = x0, xend = x1, y = y, yend = y), linewidth = 0.8, color = "#1B365D") +
  geom_segment(data = tick_df, aes(x = x, xend = x, y = y, yend = y + 0.14), linewidth = 0.6, color = "#1B365D") +
  geom_text(data = tick_df, aes(x = x, y = y + 0.26, label = lab), size = 3.0, color = "#1E293B") +
  geom_text(data = axis_labels, aes(x = -4, y = y, label = lab), hjust = 1, fontface = "bold", size = 3.6, color = "#1B365D") +
  coord_cartesian(xlim = c(-32, 104), ylim = c(0.4, length(y_levels) + 0.7), clip = "off") +
  labs(title = "Clinical Prediction Nomogram for ICU-Acquired Weakness (ICUAW) in Sepsis") +
  theme_void(base_size = 11) +
  theme(
    plot.title  = element_text(hjust = 0.5, face = "bold", size = 13, color = "#1B365D", margin = margin(b = 10)),
    plot.margin = margin(14, 18, 12, 18)
  )

ggsave(file.path(fig_dir, "Figure6_ICUAW_nomogram.png"), fig6, width = 10.5, height = 6.2, dpi = 300)

cat("Figures 1-6 saved to:", normalizePath(fig_dir), "\n")
