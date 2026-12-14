##############################################################################
# 10_docking_figure_3E.R   (runs on the deposited source data)
# Fig. 3E: docking scores of oxysterols and vitamin D metabolites for the OSBPL11
# AlphaFold model. Three docking runs per ligand, six best-scoring poses per run
# (18 poses per ligand). Scores are shown as -kcal/mol (higher = stronger predicted binding).
# Input: data/SourceData.xlsx, sheet "Source Data 5" (columns <ligand>_<run>, 6 rows = pose ranks;
# the first two rows of the sheet hold the title and a blank line).
# The docking itself was run in UCSF Chimera (AutoDock Vina plugin); see the Methods.
##############################################################################
suppressPackageStartupMessages({ library(readxl); library(dplyr); library(tidyr); library(ggplot2) })
SRC <- "data/SourceData.xlsx"; OUT_DIR <- "output"; dir.create(OUT_DIR, showWarnings = FALSE)

x <- read_excel(SRC, sheet = "Source Data 5", skip = 2)
labels <- c("25-OH CHL" = "25-OH Cholesterol", "24-OH CHL" = "24-OH Cholesterol", "27-OH CHL" = "27-OH Cholesterol",
            "1,25-OH Vit D3" = "Calcitriol", "25-OH Vit D3" = "Calcifediol", "Vitamin D2" = "Vitamin D2", "Vitamin D3" = "Vitamin D3")
long <- x %>% mutate(rank = row_number()) %>% pivot_longer(-rank, names_to = "col", values_to = "score") %>%
  mutate(run = as.integer(sub(".*_([123])$", "\\1", col)),
         compound = factor(unname(labels[sub("_[123]$", "", col)]), levels = unname(labels)))
stopifnot(!any(is.na(long$compound)))
print(long %>% group_by(compound) %>% summarise(n = n(), median = median(score), min = min(score), max = max(score)))

cols <- c("25-OH Cholesterol" = "red", "24-OH Cholesterol" = "magenta", "27-OH Cholesterol" = "purple",
          "Calcitriol" = "blue", "Calcifediol" = "darkgreen", "Vitamin D2" = "lightgreen", "Vitamin D3" = "green")
set.seed(1)
p <- ggplot(long, aes(compound, score)) +
  geom_boxplot(fill = NA, colour = "black", linewidth = 0.6, outlier.shape = NA, fatten = 3, width = 0.7) +
  geom_jitter(aes(colour = compound, shape = factor(run)), width = 0.2, size = 2.2) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_shape_manual(values = c(16, 17, 15), name = "Docking run") +
  scale_y_continuous(limits = c(6, 10), breaks = 6:10) +
  labs(x = NULL, y = "Binding energy (-kcal/mol)") +
  theme_minimal(base_size = 12) + theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
ggsave(file.path(OUT_DIR, "Fig3E_docking_all_runs.pdf"), p, width = 5.5, height = 6)
