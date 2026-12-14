##############################################################################
# 01_prepare_phenotypes.R
# Prepare the phenotype and covariate files for the per-cohort GWAS.
# Generic template: one input table with one row per participant.
#
# Input columns expected (rename to match your file):
#   IID, cohort, vitd (25(OH)D, nmol/L), sex, age_years, quarter (season, 1-4)
# Output (one set per cohort, tab-separated, no header, as GCTA expects):
#   <cohort>_pheno.txt   FID IID vitd_int
#   <cohort>_covar.txt   FID IID sex age_years quarter
##############################################################################

INPUT   <- "phenotypes.csv"
OUT_DIR <- "gwas_input"
RINT_WITHIN_COHORT <- FALSE   # see note below
dir.create(OUT_DIR, showWarnings = FALSE)

d <- read.csv(INPUT)
d$FID <- d$IID

# Rank-based inverse-normal transformation (RINT) of 25(OH)D.
# NOTE: the original analysis transformed 25(OH)D on the pooled phenotype file
# (all cohorts together) and then split it by cohort. Set RINT_WITHIN_COHORT <- TRUE
# to transform inside each cohort instead.
rint <- function(x) qnorm((rank(x, na.last = "keep", ties.method = "random") - 0.5) /
                            sum(!is.na(x)))
set.seed(1)   # ties are broken at random, so fix the seed for reproducibility
if (RINT_WITHIN_COHORT) {
  d$vitd_int <- ave(d$vitd, d$cohort, FUN = rint)
} else {
  d$vitd_int <- rint(d$vitd)
}

for (co in unique(d$cohort)) {
  x <- d[d$cohort == co & !is.na(d$vitd_int), ]
  write.table(x[, c("FID", "IID", "vitd_int")], file.path(OUT_DIR, paste0(co, "_pheno.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  # Covariates: age, sex and season, as in the manuscript Methods.
  # GCTA --covar takes categorical covariates (sex, season) and --qcovar continuous ones;
  # the original runs passed age (rounded to years), sex and season together in one --covar file.
  write.table(x[, c("FID", "IID", "sex", "age_years", "quarter")],
              file.path(OUT_DIR, paste0(co, "_covar.txt")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  cat(co, ": n =", nrow(x), "\n")
}
