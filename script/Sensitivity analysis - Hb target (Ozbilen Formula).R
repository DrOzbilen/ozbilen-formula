# ============================================================================
# Sensitivity analysis — Haemoglobin target (Özbilen Formula)
# ----------------------------------------------------------------------------
# Tests how the Standard Version vs Ganzoni dose comparison changes when
# Ganzoni is simulated at its original 1972 haemoglobin target of 15 g/dL
# (both sexes) instead of the modern 13 g/dL (women) / 14 g/dL (men) used
# throughout the main analysis.
#
# The modern targets are what current guidelines recommend; Ganzoni's
# original paper specified 15 g/dL. Setting all formulas to the same target
# (13/14 g/dL) is the fair primary comparison, but reviewers may ask: how
# much of the observed gap would close if Ganzoni were given its historical
# target? This analysis quantifies that.
#
# Outputs the between-formula gap at each target choice and the
# decomposition reported in the "Sensitivity to the ferritin target"
# Results subsection.
#
# Input:   data/Dataset (Ozbilen Formula).parquet
# Author:  Muhammet Özbilen
# License: see LICENSE / DATA_LICENSE.md
# ============================================================================

suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(tibble)
})

# ---- Load dataset -----------------------------------------------------------
data_path <- "data/Dataset (Ozbilen Formula).parquet"
if (!file.exists(data_path)) {
  stop("Dataset not found. Expected at: ", data_path,
       "\nRun 'Dataset generation codes (Ozbilen Formula).R' first.")
}
dataset <- read_parquet(data_path)

# ---- Helper formulas --------------------------------------------------------
# Ganzoni with user-specified Hb target
ganzoni_dose <- function(weight, actual_Hb, target_Hb, storage_mg = 500) {
  (target_Hb - actual_Hb) * 2.4 * weight + storage_mg
}

# Standard Version Hb-correction component
standard_hb_correction <- function(actual_Hb, target_Hb, eBV) {
  (target_Hb - actual_Hb) * eBV * 3.46 * 10
}

# Standard Version storage component (BSA-scaled)
standard_storage <- function(actual_SF, target_SF, BSA) {
  (target_SF - actual_SF) * 5.78 * BSA
}

# ---- Analysis parameters ----------------------------------------------------
actual_SF  <- 5
target_SF  <- 100
hb_targets <- list(
  Female = list(modern = 13, historical = 15),
  Male   = list(modern = 14, historical = 15)
)

cat("== Ganzoni Hb-target sensitivity analysis ==\n\n")

# ============================================================================
# For each sex, compute Standard and Ganzoni at each Hb target, then the gap
# ============================================================================
results <- list()

for (sex in c("Female", "Male")) {
  sex_data <- dataset %>% filter(Sex == sex)
  modern_T <- hb_targets[[sex]]$modern
  histor_T <- hb_targets[[sex]]$historical

  # Standard Version at modern target (fixed throughout)
  std_hb_correction <- standard_hb_correction(sex_data$Hb, modern_T, sex_data$eBV)
  std_storage       <- standard_storage(actual_SF, target_SF, sex_data$BSA)
  std_total         <- std_hb_correction + std_storage

  # Ganzoni at modern vs historical Hb target
  gz_modern <- ganzoni_dose(sex_data$Weight, sex_data$Hb, modern_T)
  gz_hist   <- ganzoni_dose(sex_data$Weight, sex_data$Hb, histor_T)

  # Gaps
  gap_vs_gz_modern <- median(std_total - gz_modern)
  gap_vs_gz_hist   <- median(std_total - gz_hist)

  # Decomposition: how much of the modern-vs-historical gap is due to Ganzoni
  # getting a higher Hb target vs the Standard Version's different structure?
  ganzoni_target_effect <- median(gz_hist - gz_modern)
  gap_narrowing         <- gap_vs_gz_modern - gap_vs_gz_hist

  results[[sex]] <- tibble(
    Sex = sex,
    Standard_target_g_dL      = modern_T,
    Ganzoni_target_g_dL       = c(modern_T, histor_T),
    Scenario                  = c("Both at modern target",
                                  "Ganzoni at historical 15 g/dL"),
    Median_Standard_mg        = median(std_total),
    Median_Ganzoni_mg         = c(median(gz_modern), median(gz_hist)),
    Median_gap_Standard_minus_Ganzoni_mg = c(gap_vs_gz_modern, gap_vs_gz_hist)
  )

  cat(sprintf("--- %s profiles ---\n", sex))
  cat(sprintf("  Standard Version (target %d g/dL): median %.0f mg\n",
              modern_T, median(std_total)))
  cat(sprintf("  Ganzoni (target %d g/dL):         median %.0f mg\n",
              modern_T, median(gz_modern)))
  cat(sprintf("  Ganzoni (target %d g/dL):         median %.0f mg\n",
              histor_T, median(gz_hist)))
  cat(sprintf("\n  Gap vs Ganzoni at %d g/dL: %+.0f mg\n",
              modern_T, gap_vs_gz_modern))
  cat(sprintf("  Gap vs Ganzoni at %d g/dL: %+.0f mg\n",
              histor_T, gap_vs_gz_hist))
  cat(sprintf("  → gap narrowed by %.0f mg (%.0f%%) when Ganzoni uses its historical target\n",
              gap_narrowing,
              100 * gap_narrowing / gap_vs_gz_modern))
  cat("\n")
}

# ---- Combined summary table -------------------------------------------------
cat("== Combined summary ==\n")
summary_table <- bind_rows(results)
print(summary_table)

cat("\nThis supports Supplementary Table S6.\n")
cat("Conclusion: a substantial portion of the Standard−Ganzoni dose gap\n")
cat("observed in the main analysis would narrow if Ganzoni were simulated\n")
cat("at its original 15 g/dL haemoglobin target. The main analysis uses\n")
cat("13/14 g/dL for both formulas because this is the comparison that\n")
cat("isolates between-formula structural differences from target choice.\n")
