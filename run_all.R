# ==============================================================================
# run_all.R
# One-click reproducible execution of the ICUAW Sepsis Nomogram pipeline.
# ==============================================================================

message("Step 1/4: Generating synthetic n = 400 sepsis ICUAW dataset (70/30 split)...")
source(file.path("R", "00_generate_synthetic_data.R"))

message("Step 2/4: Running descriptive tables, two-way mixed ANOVA & correlations...")
source(file.path("R", "01_descriptive_and_mixed_anova.R"))

message("Step 3/4: Building clinical prediction model, calibration & 500-bootstrap internal validation...")
source(file.path("R", "02_nomogram_and_validation.R"))

message("Step 4/4: Generating publication-ready 300-dpi figures (ROC, Calibration, DCA, Nomogram)...")
source(file.path("R", "03_generate_figures.R"))

message("ICUAW Nomogram pipeline completed successfully!")
