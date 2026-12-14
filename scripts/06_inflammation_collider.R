##############################################################################
# 06_inflammation_collider.R   (needs the controlled-access genotype file)
# Inflammation, malaria and possible collider bias. Every model is adjusted for
# age_years + sex + factor(quarter), and run within each cohort.
#   A. 25(OH)D (vitd_int) ~ inflammation / malaria
#   B. inflammation / malaria ~ rs2979356 T dosage (linear and logistic)
#   C. rs2979356 effect on 25(OH)D, unadjusted vs adjusted for inflammation
#      (same children in both models)
# Output: Supplementary Dataset 6.
##############################################################################
source("scripts/00_setup.R"); require_genotype()
cohorts <- levels(droplevels(mydata$Country))
base <- "age_years + sex + factor(quarter)"

keepcc <- function(d, vars) d[complete.cases(d[, vars]), ]

# A. outcome vitd_int, exposure = covariate (infla or mal_iron)
panelA <- do.call(rbind, lapply(c("infla", "mal_iron"), function(v) do.call(rbind, lapply(cohorts, function(co) {
  d <- keepcc(mydata %>% filter(Country == co), c(v, "vitd_int", "age_years", "sex", "quarter"))
  if (nrow(d) < 20 || length(unique(d[[v]])) < 2) return(data.frame(exposure = v, cohort = co, n = nrow(d), beta = NA, se = NA, p = NA))
  cr <- coef_row(lm(as.formula(paste("vitd_int ~", v, "+", base)), data = d), v)
  data.frame(exposure = v, cohort = co, n = nrow(d), beta = cr["beta"], se = cr["se"], p = cr["p"])
}))))

# B. outcome = infla or mal_iron, exposure = T_dosage
panelB <- do.call(rbind, lapply(c("infla", "mal_iron"), function(v) do.call(rbind, lapply(cohorts, function(co) {
  d <- keepcc(mydata %>% filter(Country == co), c(v, "T_dosage", "age_years", "sex", "quarter"))
  if (nrow(d) < 20 || length(unique(d[[v]])) < 2) return(data.frame(outcome = v, cohort = co, n = nrow(d), beta = NA, se = NA, p = NA, OR = NA, p_logit = NA))
  f <- as.formula(paste(v, "~ T_dosage +", base))
  lin <- coef_row(lm(f, data = d), "T_dosage")
  lg  <- coef_row(glm(f, data = d, family = binomial), "T_dosage")
  data.frame(outcome = v, cohort = co, n = nrow(d), beta = lin["beta"], se = lin["se"], p = lin["p"],
             OR = exp(lg["beta"]), p_logit = lg["p"])
}))))

# C. genotype effect on vitd_int with and without adjustment for inflammation
panelC <- do.call(rbind, lapply(cohorts, function(co) {
  d <- keepcc(mydata %>% filter(Country == co), c("vitd_int", "T_dosage", "infla", "age_years", "sex", "quarter"))
  if (nrow(d) < 20) return(data.frame(cohort = co, n = nrow(d), beta_unadj = NA, se_unadj = NA, p_unadj = NA, beta_adj = NA, se_adj = NA, p_adj = NA, pct_change = NA))
  u <- coef_row(lm(vitd_int ~ T_dosage + age_years + sex + factor(quarter), data = d), "T_dosage")
  a <- coef_row(lm(vitd_int ~ T_dosage + infla + age_years + sex + factor(quarter), data = d), "T_dosage")
  data.frame(cohort = co, n = nrow(d), beta_unadj = u["beta"], se_unadj = u["se"], p_unadj = u["p"],
             beta_adj = a["beta"], se_adj = a["se"], p_adj = a["p"],
             pct_change = 100 * (a["beta"] - u["beta"]) / u["beta"])
}))

for (nm in c("A", "B", "C")) { cat("\n=== Panel", nm, "===\n"); print(get(paste0("panel", nm)), row.names = FALSE, digits = 3) }
write.csv(panelA, file.path(OUT_DIR, "Dataset6_panelA.csv"), row.names = FALSE)
write.csv(panelB, file.path(OUT_DIR, "Dataset6_panelB.csv"), row.names = FALSE)
write.csv(panelC, file.path(OUT_DIR, "Dataset6_panelC.csv"), row.names = FALSE)
cat("\nNote: percent change is unstable where the unadjusted beta is close to zero.\n")
