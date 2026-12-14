##############################################################################
# 11_alphafold_supp_fig.R
# Supplementary Figure panels for the AlphaFold model (editor's request):
#   - PAE (predicted aligned error) plot
#   - per-residue pLDDT plot, with the docked region (residues 333-747) marked
# The two 3D views coloured by pLDDT are made in UCSF ChimeraX (commands at the
# bottom of this file).
#
# Inputs:
#   MODEL_PDB : the AlphaFold DB model for Q9BXB4 used for docking (v4), in input/
#   PAE_JSON  : the matching PAE file for the SAME version, downloaded from
#               https://alphafold.ebi.ac.uk/entry/Q9BXB4  (Download > PAE as JSON)
#               file name like AF-Q9BXB4-F1-predicted_aligned_error_v4.json
##############################################################################

library(ggplot2)
library(jsonlite)


MODEL_PDB <- "input/AF-Q9BXB4-F1-model_v4.pdb"   # AlphaFold DB model for UniProt Q9BXB4 (version used for docking)
PAE_JSON  <- "input/AF-Q9BXB4-F1-predicted_aligned_error_v6.json"   # PAE from AlphaFold DB (v6); see the Supplementary Fig. legend
OUT_DIR   <- "output"; dir.create(OUT_DIR, showWarnings = FALSE)
DOCK_START <- 333; DOCK_END <- 747

# ---- pLDDT per residue (stored in the B-factor column of the CA atoms) -------
lines <- readLines(MODEL_PDB)
ca <- lines[startsWith(lines, "ATOM") & trimws(substr(lines, 13, 16)) == "CA"]
plddt <- data.frame(residue = as.integer(substr(ca, 23, 26)),
                    plddt   = as.numeric(substr(ca, 61, 66)))
cat("Residues:", nrow(plddt), " mean pLDDT:", round(mean(plddt$plddt), 1), "\n")

# AlphaFold confidence colours
af_cols <- c("Very high (>90)" = "#0053D6", "Confident (70-90)" = "#65CBF3",
             "Low (50-70)" = "#FFDB13", "Very low (<50)" = "#FF7D45")
plddt$band <- cut(plddt$plddt, c(-Inf, 50, 70, 90, Inf), right = FALSE,
                  labels = rev(names(af_cols)))

p_plddt <- ggplot(plddt, aes(residue, plddt)) +
  annotate("rect", xmin = DOCK_START, xmax = DOCK_END, ymin = 0, ymax = 100, fill = "grey90") +
  geom_col(aes(fill = band), width = 1) +
  scale_fill_manual(values = af_cols, name = "pLDDT") +
  annotate("text", x = (DOCK_START + DOCK_END) / 2, y = 4, size = 3,
           label = "Docked region (333-747)") +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  labs(x = "Residue", y = "pLDDT") + theme_classic(base_size = 12)
ggsave(file.path(OUT_DIR, "SuppFig_AlphaFold_pLDDT.pdf"), p_plddt, width = 7, height = 3)

# ---- PAE heat map ------------------------------------------------------------
j <- fromJSON(PAE_JSON, simplifyVector = FALSE)
if (is.null(names(j))) j <- j[[1]]            # older files: a list holding one object
key <- intersect(c("predicted_aligned_error", "pae"), names(j))[1]
if (is.na(key)) stop("PAE key not found. Keys in the file: ", paste(names(j), collapse = ", "))
pae <- do.call(rbind, lapply(j[[key]], unlist))   # rows of the PAE matrix
MAX_PAE <- if (!is.null(j$max_predicted_aligned_error)) j$max_predicted_aligned_error else 31.75
cat("PAE matrix:", nrow(pae), "x", ncol(pae), "; max PAE", MAX_PAE, "\n")
stopifnot(nrow(pae) == nrow(plddt))
long <- data.frame(x = rep(seq_len(ncol(pae)), each = nrow(pae)),
                   y = rep(seq_len(nrow(pae)), times = ncol(pae)),
                   pae = as.vector(pae))
p_pae <- ggplot(long, aes(x, y, fill = pae)) + geom_raster() +
  scale_fill_gradient(low = "#0B6623", high = "white", limits = c(0, MAX_PAE),
                      name = "Expected position\nerror (A)") +
  scale_y_reverse(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
  coord_fixed() + labs(x = "Scored residue", y = "Aligned residue") + theme_classic(base_size = 12)
# red box marks the docked region
p_pae <- p_pae + annotate("rect", xmin = DOCK_START, xmax = DOCK_END, ymin = DOCK_START, ymax = DOCK_END,
                          colour = "red", fill = NA)
ggsave(file.path(OUT_DIR, "SuppFig_AlphaFold_PAE.pdf"), p_pae, width = 5.5, height = 4.8)

# ---- PAE for the docked domain only (residues 333-747) ------------------------
# Use this panel if the PAE file is from AlphaFold DB v6 while the docked model is
# v4: the docked domain superposes to 0.58 A (0.11 A for confident residues), so
# its PAE is a fair description of the v4 domain. Say so in the legend.
idx <- DOCK_START:DOCK_END
pae_dom <- pae[idx, idx]
long_dom <- data.frame(x = rep(idx, each = length(idx)), y = rep(idx, times = length(idx)),
                       pae = as.vector(pae_dom))
p_pae_dom <- ggplot(long_dom, aes(x, y, fill = pae)) + geom_raster() +
  scale_fill_gradient(low = "#0B6623", high = "white", limits = c(0, MAX_PAE),
                      name = "Expected position\nerror (A)") +
  scale_y_reverse(expand = c(0, 0)) + scale_x_continuous(expand = c(0, 0)) +
  coord_fixed() + labs(x = "Scored residue", y = "Aligned residue") + theme_classic(base_size = 12)
ggsave(file.path(OUT_DIR, "SuppFig_AlphaFold_PAE_docked_domain.pdf"), p_pae_dom, width = 5.5, height = 4.8)

# ---- summary numbers for the legend (optional) -----------------------------
dk <- plddt[plddt$residue >= DOCK_START & plddt$residue <= DOCK_END, ]
cat("Mean pLDDT, docked region:", round(mean(dk$plddt), 1), "; % > 90:", round(100 * mean(dk$plddt > 90), 1),
    "; % < 50:", round(100 * mean(dk$plddt < 50), 1), "\n")

##############################################################################
# 3D VIEWS COLOURED BY pLDDT (make in ChimeraX, then place beside these panels)
# ChimeraX commands:
#   open AF-Q9BXB4-F1-model_v4_ORP11.pdb
#   color bfactor palette alphafold
#   view ; save pLDDT_view1.png width 1200 supersample 3
#   turn y 180 ; save pLDDT_view2.png width 1200 supersample 3
# UCSF Chimera (classic) equivalent:
#   open the model; ribbon; then colour by B-factor bands with
#   rangecolor bfactor,a 0 255,125,69 50 255,219,19 70 101,203,243 90 0,83,214 100 ...
#   (or use ChimeraX, which has the AlphaFold palette built in)
##############################################################################
