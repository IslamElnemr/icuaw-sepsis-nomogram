# ==============================================================================
# 00_generate_synthetic_data.R
# Generates a 100% synthetic teaching dataset (n = 400 adult septic ICU patients)
# for TRIPOD-compliant clinical prediction nomogram development (n = 280) and
# validation (n = 120) of ICU-Acquired Weakness (ICUAW).
# ==============================================================================

set.seed(2026)

n <- 400
dir.create("data", recursive = TRUE, showWarnings = FALSE)

# Demographics & anthropometrics
ID        <- sprintf("P%03d", seq_len(n))
Age       <- round(pmin(88, pmax(19, rnorm(n, 57.5, 14.4))), 0)
Sex       <- sample(c("Male", "Female"), n, replace = TRUE, prob = c(0.60, 0.40))
Height_cm <- round(ifelse(Sex == "Male", rnorm(n, 171, 6.8), rnorm(n, 159, 6.2)), 0)
Weight_kg <- round(pmax(43, ifelse(Sex == "Male", rnorm(n, 81, 14.5), rnorm(n, 69, 13.5))), 0)
BMI       <- round(Weight_kg / ((Height_cm / 100)^2), 1)
BSA_m2    <- round(sqrt(Height_cm * Weight_kg / 3600), 2)

# Comorbidities
DM         <- rbinom(n, 1, 0.32)
HTN        <- rbinom(n, 1, 0.45)
HF         <- rbinom(n, 1, 0.10)
CKD        <- rbinom(n, 1, 0.10)
CLD        <- rbinom(n, 1, 0.07)
Malignancy <- rbinom(n, 1, 0.13)
Thyroid    <- rbinom(n, 1, 0.08)

# Sepsis characteristics & severity
Sepsis_source <- sample(
  c("Pneumonia", "Intra-abdominal", "Urinary", "Skin/soft tissue", "Other"),
  n, replace = TRUE, prob = c(0.48, 0.21, 0.19, 0.065, 0.055)
)

severity_z   <- rnorm(n, 0, 1)
APACHE_II    <- round(pmin(39, pmax(6, 18.5 + 5.8 * severity_z + 0.08 * (Age - 57) + rnorm(n, 0, 2.2))), 0)
SOFA_D1      <- round(pmin(18, pmax(0, 6.8 + 3.4 * severity_z + rnorm(n, 0, 1.4))), 0)
Septic_shock <- rbinom(n, 1, plogis(-0.3 + 1.4 * severity_z))
MV_D1        <- rbinom(n, 1, plogis(0.1 + 1.1 * severity_z))

# Day-1 biomarkers (independent inflammatory/nutritional axes + severity)
Albumin_D1 <- round(pmin(4.3, pmax(1.8, 2.95 - 0.18 * severity_z + rnorm(n, 0, 0.42))), 1)
CRP_D1     <- round(pmin(420, pmax(25, exp(4.95 + 0.25 * severity_z + rnorm(n, 0, 0.52)))), 1)
PCT_D1     <- round(pmin(85, pmax(0.2, exp(1.30 + 0.75 * severity_z + rnorm(n, 0, 0.95)))), 2)
Lactate_D1 <- round(pmin(11.5, pmax(0.5, exp(0.85 + 0.38 * severity_z + rnorm(n, 0, 0.30)))), 1)

# Baseline muscle ultrasound (Day 1) — intentionally uncorrelated with ICUAW
RF_MT_D1  <- round(pmin(22, pmax(4.0, ifelse(Sex == "Male", 10.6, 8.6) + 0.08 * (BMI - 27) + rnorm(n, 0, 2.6))), 2)
VITH_D1   <- round(pmin(20, pmax(3.5, 0.85 * RF_MT_D1 + rnorm(n, 0, 1.4))), 2)
RF_CSA_D1 <- round(pmin(7.8, pmax(0.8, 0.30 * RF_MT_D1 + 0.04 * (BMI - 27) + rnorm(n, 0, 0.65))), 2)

# Day-1 to Day-7 relative muscle loss (%) — collinear across the 3 ultrasound metrics
catabolic_z    <- 0.45 * severity_z + rnorm(n, 0, 1)
RF_CSA_red_pct <- round(pmin(37, pmax(-3.0, 13.0 + 6.5 * catabolic_z + rnorm(n, 0, 2.8))), 1)
RF_MT_red_pct  <- round(pmin(27, pmax(-2.5, 0.62 * RF_CSA_red_pct + rnorm(n, 0, 2.8))), 1)
VITH_red_pct   <- round(pmin(27, pmax(-3.0, 0.65 * RF_CSA_red_pct + rnorm(n, 0, 3.6))), 1)

RF_MT_D7  <- round(RF_MT_D1  * (1 - RF_MT_red_pct  / 100), 2)
VITH_D7   <- round(VITH_D1   * (1 - VITH_red_pct   / 100), 2)
RF_CSA_D7 <- round(RF_CSA_D1 * (1 - RF_CSA_red_pct / 100), 2)

# Day-7 biomarkers & SOFA
Albumin_D7 <- round(pmin(4.2, pmax(1.4, Albumin_D1 - 0.18 - 0.015 * RF_CSA_red_pct + rnorm(n, 0, 0.22))), 1)
CRP_D7     <- round(pmin(400, pmax(6, CRP_D1 * exp(-0.70 + 0.25 * severity_z + rnorm(n, 0, 0.40)))), 1)
PCT_D7     <- round(pmin(60,  pmax(0.05, PCT_D1 * exp(-1.10 + 0.30 * severity_z + rnorm(n, 0, 0.50)))), 2)
SOFA_D7    <- round(pmin(21, pmax(0, 0.55 * SOFA_D1 + 0.16 * RF_CSA_red_pct + rnorm(n, 0, 2.2))), 0)

# True data-generating logit for ICUAW (4 independent predictors: APACHE_II, Albumin_D1, CRP_D1, RF_CSA_red_pct)
lin_pred <- 0.55 + 0.085 * APACHE_II - 2.10 * Albumin_D1 + 0.0095 * CRP_D1 + 0.165 * RF_CSA_red_pct
# Center intercept to achieve ~46% prevalence
lin_pred <- lin_pred - mean(lin_pred) - 0.15
prob_icuaw <- plogis(lin_pred)
ICUAW <- rbinom(n, 1, prob_icuaw)

# MRC sum score consistent with ICUAW (<48)
MRC_sum <- ifelse(
  ICUAW == 1,
  round(pmin(47, pmax(24, 42 - 0.25 * (RF_CSA_red_pct - 15) + rnorm(n, 0, 4.0))), 0),
  round(pmin(60, pmax(48, 54 - 0.15 * (RF_CSA_red_pct - 8)  + rnorm(n, 0, 3.5))), 0)
)

# Secondary clinical outcomes
MV_any <- ifelse(MV_D1 == 1, 1L, rbinom(n, 1, plogis(-1.8 + 0.9 * ICUAW + 0.05 * RF_CSA_red_pct)))
MV_duration_days <- ifelse(
  MV_any == 0, 0,
  round(pmax(2, 4.5 + 0.35 * RF_CSA_red_pct + 4.0 * ICUAW + rgamma(n, 2, 0.45)), 0)
)
ICU_LOS_days <- round(pmax(8, MV_duration_days + 4.5 + 4.5 * ICUAW + 0.15 * RF_CSA_red_pct + rgamma(n, 2, 0.45)), 0)
ICU_mortality <- rbinom(n, 1, plogis(-4.1 + 0.17 * SOFA_D1 + 0.02 * Age + 0.025 * RF_CSA_red_pct))

# Stratified 70/30 Derivation / Validation split by ICUAW
idx_pos <- which(ICUAW == 1)
idx_neg <- which(ICUAW == 0)
dev_pos <- sample(idx_pos, round(0.70 * length(idx_pos)))
dev_neg <- sample(idx_neg, round(0.70 * length(idx_neg)))
Set <- rep("Validation", n)
Set[c(dev_pos, dev_neg)] <- "Derivation"

df_out <- data.frame(
  ID, Age, Sex, Height_cm, Weight_kg, BMI, BSA_m2,
  DM, HTN, HF, CKD, CLD, Malignancy, Thyroid,
  Sepsis_source, Septic_shock, MV_D1, APACHE_II, SOFA_D1, SOFA_D7,
  Lactate_D1, Albumin_D1, CRP_D1, PCT_D1,
  Albumin_D7, CRP_D7, PCT_D7,
  RF_MT_D1, VITH_D1, RF_CSA_D1, RF_MT_D7, VITH_D7, RF_CSA_D7,
  RF_MT_red_pct, VITH_red_pct, RF_CSA_red_pct,
  MRC_sum, ICUAW, MV_any, MV_duration_days, ICU_LOS_days, ICU_mortality, Set,
  stringsAsFactors = FALSE
)

out_path <- file.path("data", "icuaw_sepsis_synthetic_n400.csv")
write.csv(df_out, out_path, row.names = FALSE)
cat(sprintf("Synthetic ICUAW cohort (n = %d; ICUAW = %d [%.1f%%]; Derivation = %d, Validation = %d) saved to: %s\n",
            n, sum(ICUAW), 100 * mean(ICUAW), sum(Set == "Derivation"), sum(Set == "Validation"), out_path))
