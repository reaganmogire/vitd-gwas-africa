##############################################################################
# 07_mr_single_variant.R   (runs on public summary statistics; no genotype needed)
# (1) Association of rs2979356 with severe malaria in West African MalariaGEN studies
#     (fixed-effect inverse-variance meta-analysis).
# (2) Single-variant Mendelian randomisation (Wald ratio): genetically predicted
#     25(OH)D -> severe malaria.
#
# MalariaGEN per-population estimates for rs2979356 (log odds ratio per copy of the
# C allele; C is the allele opposite to the 25(OH)D-raising T allele). Values were taken
# from the MalariaGEN per-population case-control summary file.
##############################################################################
mg <- data.frame(
  population = c("Gambia", "Mali", "Burkina Faso", "Ghana", "Nigeria", "Cameroon"),
  beta_perC  = c(-0.00716, 0.27923, -0.15797, -0.01147, 0.27448, -0.02890),
  se         = c( 0.06364, 0.22490,  0.15935,  0.16726, 0.51882,  0.12592))

# Fixed-effect inverse-variance meta-analysis
w <- 1 / mg$se^2
b <- sum(w * mg$beta_perC) / sum(w); se_b <- sqrt(1 / sum(w))
Q <- sum(w * (mg$beta_perC - b)^2); df <- nrow(mg) - 1
I2 <- max(0, 100 * (Q - df) / Q)
beta_T <- -b                                  # express per T allele (exposure convention)
z <- beta_T / se_b
cat(sprintf("Association with severe malaria, per T allele: OR = %.3f (95%% CI %.3f-%.3f), P = %.3g, I2 = %.0f%%\n",
            exp(beta_T), exp(beta_T - 1.96 * se_b), exp(beta_T + 1.96 * se_b), 2 * pnorm(-abs(z)), I2))

# Wald ratio
bx <- 0.391; sx <- 0.0678                     # rs2979356 on rank-normalised 25(OH)D per T allele, West Africa (Table 1)
beta_mr <- beta_T / bx
se_mr <- sqrt((se_b / bx)^2 + (beta_T^2 * sx^2) / bx^4)   # delta method
cat(sprintf("MR (per 1-SD genetically predicted 25(OH)D): OR = %.3f (95%% CI %.3f-%.3f), P = %.3g\n",
            exp(beta_mr), exp(beta_mr - 1.96 * se_mr), exp(beta_mr + 1.96 * se_mr), 2 * pnorm(-abs(beta_mr / se_mr))))
# A single instrument does not allow tests of horizontal pleiotropy.
