##############################################################################
# 00_setup.R
# Shared set-up for the analysis scripts 04-09. Run each script from the ROOT of
# this repository (the folder that contains data/ and scripts/), e.g.
#   source("scripts/04_descriptive_table_and_figS1.R")
#
# Inputs
#   data/vitd_analysis_dataset.csv           de-identified phenotypes (from the data repository; not in GitHub)
#   data_controlled/rs2979356_T_dosage.csv   OPTIONAL, controlled access:
#                                            columns participant_id, T_dosage
#                                            (T = 25(OH)D-raising allele, dosage 0-2)
# Scripts 04 and 07 run on the deposited data alone. Scripts 05, 06 and 09 need the
# genotype file; they stop with a message if it is not present.
##############################################################################
suppressPackageStartupMessages(library(dplyr))

DATA_FILE <- "data/vitd_analysis_dataset.csv"
GENO_FILE <- "data_controlled/rs2979356_T_dosage.csv"
OUT_DIR   <- "output"
FEMALE_CODE <- 2      # sex coding: 1 = male, 2 = female
dir.create(OUT_DIR, showWarnings = FALSE)

mydata <- read.csv(DATA_FILE, stringsAsFactors = FALSE)
mydata$Country <- factor(mydata$cohort,
  levels = c("Kenya", "Uganda", "Burkina Faso", "South Africa", "The Gambia"))

HAS_GENOTYPE <- file.exists(GENO_FILE)
if (HAS_GENOTYPE) {
  g <- read.csv(GENO_FILE)
  stopifnot(all(c("participant_id", "T_dosage") %in% names(g)))
  mydata <- left_join(mydata, g, by = "participant_id")
  cat("Genotyped children:", sum(!is.na(mydata$T_dosage)),
      "| T-allele frequency:", round(mean(mydata$T_dosage, na.rm = TRUE) / 2, 3), "\n")
} else {
  mydata$T_dosage <- NA_real_
  message("No genotype file found (", GENO_FILE, "): only scripts that do not need genotypes will run.")
}
require_genotype <- function() {
  if (!HAS_GENOTYPE) stop("This script needs the controlled-access genotype file: ", GENO_FILE)
}

# Model coefficient helper (base R): estimate, SE and P for one term
coef_row <- function(model, term) {
  cf <- summary(model)$coefficients
  if (!term %in% rownames(cf)) return(c(beta = NA, se = NA, p = NA))
  c(beta = cf[term, 1], se = cf[term, 2], p = cf[term, 4])
}
cat("Set-up complete:", nrow(mydata), "children loaded.\n")
