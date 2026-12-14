#!/bin/bash
##############################################################################
# 02_gcta_mlma_per_cohort.sh
# Per-cohort association test with a linear mixed model (GCTA --mlma).
# Generic template; run once per cohort, chromosome and chunk (e.g. as a job array).
#
# Usage: ./02_gcta_mlma_per_cohort.sh <cohort> <chr> <chunk>
##############################################################################
cohort=$1; chr=$2; chunk=$3

GCTA=gcta64                       # GCTA 1.94.0beta
WORK=./gwas_input                 # phenotype/covariate files from 01_prepare_phenotypes.R
GRM=./grm/${cohort}_grm           # genetic relationship matrix, built from the (unimputed) genotypes
GENO=./imputed/${cohort}/chr${chr}.${chunk}   # imputed dosages in MACH format (.machdose.gz/.machinfo.gz)
OUT=./results/${cohort}
mkdir -p "$OUT"

# The GRM for each cohort is built beforehand from the genotypes (GCTA --make-grm).

$GCTA --grm $GRM \
      --mlma \
      --dosage-mach-gz ${GENO}.machdose.gz ${GENO}.machinfo.gz \
      --chr $chr --maf 0.01 \
      --pheno ${WORK}/${cohort}_pheno.txt \
      --covar ${WORK}/${cohort}_covar.txt \
      --out ${OUT}/tmp.chr${chr}.${chunk}

# After all chunks finish, concatenate per cohort (keep one header line):
#   head -1 ${OUT}/tmp.chr1.1.mlma > ${OUT}/${cohort}.mlma
#   for f in ${OUT}/tmp.chr*.mlma; do tail -n +2 $f; done >> ${OUT}/${cohort}.mlma
#   gzip ${OUT}/${cohort}.mlma
