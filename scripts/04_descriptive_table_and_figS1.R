##############################################################################
# 04_descriptive_table_and_figS1.R
# Participant characteristics of the discovery cohorts (Supplementary Table 1) and
# the 25(OH)D distribution (Supplementary Fig. S1). Runs on the deposited data only.
##############################################################################
source("scripts/00_setup.R")
library(ggplot2)

order_c <- c("Kenya", "Uganda", "Burkina Faso", "The Gambia", "South Africa")
gw <- mydata %>% filter(in_gwas == 1)       # 3,670 children in the discovery GWAS
cat("Discovery GWAS children:", nrow(gw), "(expected 3,670)\n")

fmt_med <- function(x, d = 1) {
  x <- x[!is.na(x)]; if (length(x) == 0) return("n/a")
  q <- quantile(x, c(0.25, 0.5, 0.75))
  sprintf(paste0("%.", d, "f (%.", d, "f, %.", d, "f)"), q[2], q[1], q[3])
}
fmt_n <- function(k, n) if (n == 0) "n/a" else sprintf("%d/%d (%.1f%%)", k, n, 100 * k / n)

make_col <- function(d) {
  out <- character(0)
  out["No. of participants"]         <- as.character(nrow(d))
  out["Median 25(OH)D nmol/L (IQR)"]  <- fmt_med(d$vitd)
  out["Median age, months (IQR)"]     <- fmt_med(d$age_months)
  out["Age range, months"]            <- sprintf("%.1f-%.1f", min(d$age_months, na.rm = TRUE), max(d$age_months, na.rm = TRUE))
  out["Sex: females"]                 <- fmt_n(sum(d$sex == FEMALE_CODE, na.rm = TRUE), sum(!is.na(d$sex)))
  nq <- sum(!is.na(d$quarter))
  for (s in 1:4) out[paste0(c("1st", "2nd", "3rd", "4th")[s], " season")] <-
    if (nq == 0) "n/a" else fmt_n(sum(d$quarter == s, na.rm = TRUE), nq)
  out["BMI median (IQR)"]             <- fmt_med(d$bmi)
  nm <- sum(d$mal_iron == 1, na.rm = TRUE)
  out["Malaria (parasitaemia)"]       <- if (nm == 0) "No malaria" else fmt_n(nm, sum(!is.na(d$mal_iron)))
  out["Inflammation"]                 <- fmt_n(sum(d$infla == 1, na.rm = TRUE), sum(!is.na(d$infla)))
  out
}
cols <- lapply(order_c, function(cn) make_col(gw %>% filter(Country == cn)))
names(cols) <- order_c
cols[["All discovery"]] <- make_col(gw)
supp1 <- data.frame(Variable = names(cols[[1]]), do.call(cbind, cols), check.names = FALSE, row.names = NULL)
print(supp1, row.names = FALSE)
write.csv(supp1, file.path(OUT_DIR, "SuppTable1_discovery_cohorts.csv"), row.names = FALSE)

# Supplementary Fig. S1: all children with a 25(OH)D value (n = 4,509)
sw <- shapiro.test(mydata$vitd)       # valid for n <= 5000
cat(sprintf("Shapiro-Wilk on 25(OH)D (n = %d): W = %.2f, P = %.3g\n", nrow(mydata), sw$statistic, sw$p.value))
p <- ggplot(mydata, aes(x = vitd)) +
  geom_histogram(aes(y = after_stat(density)), colour = "black", fill = "white", bins = 40) +
  geom_density(fill = "#FF6666", alpha = 0.2) +
  facet_wrap(~Country, ncol = 1, scales = "free_y") +
  labs(x = "25(OH)D (nmol/L)", y = "Density") + theme_classic()
ggsave(file.path(OUT_DIR, "SuppFigS1_25OHD_distribution.pdf"), p, width = 6, height = 9)
