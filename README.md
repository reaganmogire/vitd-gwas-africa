# Genetics of circulating 25-hydroxyvitamin D in African children: analysis code

Code accompanying the manuscript *Genomic and functional analyses identify OSBPL11 as a locus associated with 25-hydroxyvitamin D concentrations* (Nature Communications, manuscript NCOMMS-26-057260).

The study is a genome-wide association study (GWAS) of 25-hydroxyvitamin D (25(OH)D) in 3,670 children from Kenya, Uganda, Burkina Faso, The Gambia and South Africa, with replication in African-ancestry cohorts, and follow-up of the OSBPL11 locus. This repository holds the analysis scripts. It does not contain the dataset.

## Data
- **Analysis dataset** (de-identified, no genotypes) and **codebook**: deposited in the KEMRI-Wellcome Trust Research Programme data repository, with restricted access. Requests go to the Data Governance Committee (cgmrc@kemri-wellcome.org). The codebook is also in [`docs/`](docs/Codebook_vitd_analysis_dataset.xlsx).
- **GWAS summary statistics**: GWAS Catalog, accessions GCST91006275 to GCST91006288.
- **Source data** for the figures: Supplementary Data of the paper.
- Genotype data are not shared here and are available to approved researchers through the same committee.

To run the scripts that need the dataset, place `vitd_analysis_dataset.csv` in a `data/` folder in the root of this repository.

## Contents
| Script | Purpose | Needs |
|---|---|---|
| `scripts/00_setup.R` | Shared set-up for scripts 04 to 09 | dataset |
| `scripts/01_prepare_phenotypes.R` | Inverse-normal transformation of 25(OH)D; per-cohort GWAS phenotype and covariate files (template) | study phenotype file |
| `scripts/02_gcta_mlma_per_cohort.sh` | Per-cohort association test, linear mixed model, GCTA 1.94.0beta (template) | genotypes |
| `scripts/03_metasoft_meta_analysis.sh` | Fixed-effect inverse-variance meta-analysis with METASOFT, three example cohorts (template) | per-cohort results |
| `scripts/04_descriptive_table_and_figS1.R` | Supplementary Table 1 and Supplementary Fig. S1 | dataset |
| `scripts/05_age_category_analysis.R` | rs2979356 effect by age category (Supplementary Dataset 5, Fig. S7) | dataset and genotype file |
| `scripts/06_inflammation_collider.R` | Inflammation, malaria and collider-bias checks (Supplementary Dataset 6) | dataset and genotype file |
| `scripts/07_mr_single_variant.R` | Association with severe malaria and single-variant Mendelian randomisation | none (public summary statistics are in the script) |
| `scripts/08_prepare_deposit_dataset.R` | Builds the de-identified dataset from the study phenotype file | study team files |
| `scripts/09_fig2B_genotype_boxplot.R` | Fig. 2B | dataset and genotype file |
| `scripts/10_docking_figure_3E.R` | Fig. 3E, docking scores | source data workbook (`data/SourceData.xlsx`, sheet "Source Data 5") |
| `scripts/11_alphafold_supp_fig.R` | AlphaFold pLDDT and PAE panels | model and PAE files from AlphaFold DB, placed in `input/` |

Scripts 02 and 03 are generic templates that show the structure of the pipeline (per-cohort test, then meta-analysis). The genotype file used by scripts 05, 06 and 09 is `data_controlled/rs2979356_T_dosage.csv` (columns `participant_id`, `T_dosage`); the scripts stop with a message if it is absent.

Not included: genotype quality control and imputation, fine-mapping, FUMA/MAGMA annotation, colocalisation and eQTL look-ups, and the replication-cohort GWAS.

## Requirements
- R with the packages `dplyr`, `tidyr`, `ggplot2`, `readxl` and `jsonlite`
- GCTA 1.94.0beta (script 02)
- METASOFT and Java (script 03)

## How to run
Run each script from the root of the repository, for example:

```r
source("scripts/04_descriptive_table_and_figS1.R")
```

Outputs are written to `output/`. The order of the scripts follows the numbering.

## License
Code is released under the MIT License (see `LICENSE`).

## Contact
Reagan Mogire, reagan.mogire@nih.gov
