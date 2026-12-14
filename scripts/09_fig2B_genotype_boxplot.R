##############################################################################
# 09_fig2B_genotype_boxplot.R   (needs the controlled-access genotype file)
# Fig. 2B: 25(OH)D by rs2979356 genotype in the West African cohorts, with
# unadjusted pairwise Wilcoxon tests (as shown on the figure) and trend tests.
##############################################################################
source("scripts/00_setup.R"); require_genotype()
library(ggplot2)

dat <- mydata %>% filter(Country %in% c("Burkina Faso", "The Gambia"), !is.na(vitd), !is.na(T_dosage)) %>%
  mutate(Genotype = factor(round(T_dosage), levels = 2:0, labels = c("TT", "TC", "CC")))
print(table(dat$Country, dat$Genotype))
cat("\nMedian 25(OH)D by genotype:\n"); print(dat %>% group_by(Genotype) %>% summarise(n = n(), median = median(vitd)))

kw <- kruskal.test(vitd ~ Genotype, data = dat)
pw <- pairwise.wilcox.test(dat$vitd, dat$Genotype, p.adjust.method = "none", exact = FALSE)
cat("Kruskal-Wallis P =", signif(kw$p.value, 3), "\nPairwise Wilcoxon (unadjusted):\n"); print(signif(pw$p.value, 3))

# Adjusted trend per T allele in each cohort, combined by fixed-effect inverse-variance weighting
fit <- do.call(rbind, lapply(split(dat, droplevels(dat$Country)), function(d) {
  cr <- coef_row(lm(vitd_int ~ T_dosage + sex + age_months + factor(quarter), data = d), "T_dosage")
  data.frame(n = nrow(d), beta = cr["beta"], se = cr["se"])
}))
wts <- 1 / fit$se^2
comb <- c(beta = sum(wts * fit$beta) / sum(wts), se = sqrt(1 / sum(wts)))
cat(sprintf("Adjusted trend per T allele (fixed-effect): beta = %.3f, SE = %.3f, P = %.3g\n",
            comb["beta"], comb["se"], 2 * pnorm(-abs(comb["beta"] / comb["se"]))))

cols <- c(TT = "#F2E52B", TC = "#3CB44B", CC = "#4F7DC8")
p <- ggplot(dat, aes(Genotype, vitd, fill = Genotype)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, alpha = 0.35, colour = "grey20") +
  geom_jitter(shape = 21, colour = "black", stroke = 0.3, width = 0.15, size = 1.6, alpha = 0.9) +
  scale_fill_manual(values = cols, guide = "none") +
  labs(x = "rs2979356 genotype", y = "25(OH)D (nmol/L)") + theme_classic()
ggsave(file.path(OUT_DIR, "Fig2B_genotype_boxplot.pdf"), p, width = 4.5, height = 4.5)
