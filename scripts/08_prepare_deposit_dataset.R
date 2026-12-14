##############################################################################
# 08_prepare_deposit_dataset.R
# Build the de-identified analysis dataset for deposit from combined_pheno_vitd4.csv.
#
# What it does
#   1. Keeps only the variables used in the paper's analyses.
#   2. Keeps every child with a 25(OH)D value (used for Fig. S1 and for the rank
#      transformation) and flags the children included in the discovery GWAS
#      (25(OH)D + genotype available): in_gwas = 1 (n should be 3,670).
#   3. Replaces study IDs with new sequential IDs; the key is written to a SEPARATE
#      file that must NOT be deposited.
#   4. Removes dates, locations, genotype and every other variable.
#   5. Writes a summary of every kept variable to help complete the data dictionary.
#
# Genotype data (including the rs2979356 dosage) are NOT included in the dataset.
##############################################################################
library(dplyr)

PHENO_FILE   <- "combined_pheno_vitd4.csv"
GENO_ID_FILE <- "allids.txt"   # IDs of genotyped children (one column, no header)
OUT_DIR      <- "deposit"
# 25(OH)D after rank-based inverse-normal transformation (RINT). Ties were broken at random,
# so recomputing gives slightly different values. To match the GWAS input exactly, give the
# phenotype files used for the GWAS (columns FID IID vitd_int, no header); leave empty to recompute.
GWAS_PHENO_FILES <- c()   # e.g. c("ke_pheno_vitd.txt","ug_pheno_vitd.txt","bf_pheno_vitd.txt","ga_pheno_vitd.txt","sa_pheno_vitd.txt")
dir.create(OUT_DIR, showWarnings = FALSE)

d <- read.csv(PHENO_FILE)
d <- d[!is.na(d$vitd), ]

# --- genotype availability flag (Gambian IDs need "C" -> "-C" to match genotype IDs)
d$id_geno <- d$IID
g <- d$country == 5 & !grepl("-C", d$IID)
d$id_geno[g] <- gsub("C", "-C", d$IID[g])
if (file.exists(GENO_ID_FILE)) {
  geno_ids <- read.table(GENO_ID_FILE, header = FALSE, fill = TRUE)$V1
  d$in_gwas <- as.integer(d$id_geno %in% geno_ids)
} else if ("dosages2" %in% names(d)) {
  # fallback: this file already carries the extracted dosage, so a non-missing dosage = genotyped
  # (the dosage itself is NOT written to the deposit file)
  message("allids.txt not found: using non-missing dosages2 as the genotype flag")
  d$in_gwas <- as.integer(!is.na(d$dosages2))
} else {
  stop("Cannot flag genotyped children: GENO_ID_FILE not found (", GENO_ID_FILE,
       ") and there is no dosages2 column. Set GENO_ID_FILE to the full path of allids.txt.")
}

# --- transformed 25(OH)D
if (length(GWAS_PHENO_FILES) > 0) {
  p <- do.call(rbind, lapply(GWAS_PHENO_FILES, function(f) {
    x <- read.table(f, header = FALSE); setNames(x[, 2:3], c("id_geno", "vitd_int")) }))
  d <- left_join(d, p, by = "id_geno")
} else {
  set.seed(1)
  d$vitd_int <- qnorm((rank(d$vitd, ties.method = "random") - 0.5) / sum(!is.na(d$vitd)))
}

# --- readable cohort name
d$cohort <- c("Kenya", "Uganda", "Burkina Faso", "South Africa", "The Gambia")[d$country]

# --- new IDs; key file kept separately
set.seed(2026)
d$participant_id <- sprintf("VD%04d", sample(nrow(d)))
key <- d[, c("participant_id", "IID")]
write.csv(key, file.path(OUT_DIR, "DO_NOT_DEPOSIT_id_key.csv"), row.names = FALSE)

keep <- c("participant_id", "cohort", "sex", "age_months", "age_years", "quarter",
          "vitd", "vitd_int", "bmi", "infla", "mal_iron", "in_gwas")
missing_cols <- setdiff(keep, names(d))
if (length(missing_cols) > 0)
  stop("These columns are not in the data: ", paste(missing_cols, collapse = ", "),
       "\nColumns available: ", paste(names(d), collapse = ", "))
out <- d[order(d$participant_id), keep]
# Round to sensible precision
out$age_months <- round(out$age_months, 2)
out$age_years  <- round(out$age_years, 2)
out$bmi        <- round(out$bmi, 2)
out$vitd_int   <- round(out$vitd_int, 6)
write.csv(out, file.path(OUT_DIR, "vitd_analysis_dataset.csv"), row.names = FALSE, na = "")

# --- checks against the manuscript
cat("Children with 25(OH)D:", nrow(out), "\n"); print(table(out$cohort))
cat("In GWAS (expect 3670):", sum(out$in_gwas), "\n"); print(table(out$cohort[out$in_gwas == 1]))

# --- summary of each variable for the data dictionary
summ <- do.call(rbind, lapply(keep, function(v) {
  x <- out[[v]]
  data.frame(variable = v, n_nonmissing = sum(!is.na(x)), n_missing = sum(is.na(x)),
             min = if (is.numeric(x)) round(min(x, na.rm = TRUE), 2) else NA,
             max = if (is.numeric(x)) round(max(x, na.rm = TRUE), 2) else NA,
             values = if (length(unique(x)) <= 6)
                        paste(sort(unique(na.omit(x))), collapse = "; ") else NA)
}))
print(summ, row.names = FALSE)
write.csv(summ, file.path(OUT_DIR, "variable_summary_for_dictionary.csv"), row.names = FALSE)
