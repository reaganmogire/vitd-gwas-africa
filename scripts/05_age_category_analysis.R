##############################################################################
# 05_age_category_analysis.R   (needs the controlled-access genotype file)
# Does the effect of rs2979356 (T allele) on 25(OH)D differ by age category?
# Within each cohort and age category: vitd_int ~ T_dosage + sex + factor(quarter).
# Output: Supplementary Dataset 5 and Supplementary Fig. S7.
##############################################################################
source("scripts/00_setup.R"); require_genotype()
library(ggplot2)

dat <- mydata %>% filter(!is.na(vitd_int), !is.na(T_dosage), !is.na(sex), !is.na(age_months), !is.na(quarter))
dat$age_cat <- cut(dat$age_months, breaks = c(-Inf, 12, 24, 36, 48, Inf),
                   labels = c("<12m", "12-<24m", "24-<36m", "36-<48m", "48+m"), right = FALSE)
MIN_N <- 20                                   # smaller strata are not analysed

cells <- expand.grid(cohort = levels(droplevels(dat$Country)), age_cat = levels(dat$age_cat), stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
  d <- dat %>% filter(Country == cells$cohort[i], age_cat == cells$age_cat[i])
  if (nrow(d) < MIN_N) return(data.frame(cells[i, ], n = nrow(d), beta = NA, se = NA, p = NA, note = "underpowered (n<20)"))
  m <- lm(vitd_int ~ T_dosage + sex + factor(quarter), data = d)
  cr <- coef_row(m, "T_dosage")
  data.frame(cells[i, ], n = nrow(d), beta = cr["beta"], se = cr["se"], p = cr["p"], note = "ok")
}))
res <- res[order(res$cohort, res$age_cat), ]
print(res, row.names = FALSE, digits = 3)
write.csv(res, file.path(OUT_DIR, "Dataset5_age_category.csv"), row.names = FALSE)

pl <- res %>% filter(note == "ok") %>%
  mutate(lo = beta - 1.96 * se, hi = beta + 1.96 * se, age_cat = factor(age_cat, levels = levels(dat$age_cat)))
p <- ggplot(pl, aes(age_cat, beta, colour = cohort, group = cohort)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_line(position = position_dodge(0.5)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, position = position_dodge(0.5)) +
  geom_point(position = position_dodge(0.5), size = 2.5) +
  labs(x = "Age category", y = "Effect of T allele on 25(OH)D (beta, 95% CI)", colour = "Cohort") +
  theme_minimal() + theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "SuppFigS7_age_category.pdf"), p, width = 8, height = 6)
