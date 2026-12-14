#!/bin/bash
##############################################################################
# 03_metasoft_meta_analysis.sh
# Fixed-effect inverse-variance-weighted meta-analysis across cohorts with METASOFT.
# Generic template for three cohorts (cohort1, cohort2, cohort3). To analyse any
# other combination (e.g. West African cohorts only) just change the COHORTS list.
#
# Input per cohort: GCTA --mlma output, gzip-compressed, with columns
#   Chr SNP bp A1 A2 Freq b se p
# Output: METASOFT results. The fixed-effect columns are PVALUE_FE, BETA_FE and
# STD_FE (check the header of the output file in your METASOFT version).
##############################################################################
export LC_ALL=C                                   # join and sort must use the same collation
COHORTS=(cohort1 cohort2 cohort3)
RES=./results
META=./meta; mkdir -p "$META"
METASOFT=./Metasoft/Metasoft.jar
PVAL_TABLE=./Metasoft/HanEskinPvalueTable.txt     # supplied with METASOFT

# 1. For each cohort keep SNP, effect allele (A1), beta, SE, sorted by SNP.
for c in "${COHORTS[@]}"; do
  zcat ${RES}/${c}/${c}.mlma.gz | awk 'NR>1 {print $2, $4, $7, $8}' | sort -k1,1 > ${META}/${c}.tmp
done

# 2. Full outer join of all cohorts on SNP; missing cohorts are written as NA.
cp ${META}/${COHORTS[0]}.tmp ${META}/merged.tmp
n=1
for c in "${COHORTS[@]:1}"; do
  # fields so far: SNP + 3 per previous cohort; add the 3 fields of the new cohort
  fmt="0"; for ((i=0;i<n;i++)); do for k in 2 3 4; do fmt="$fmt,1.$((3*i+k))"; done; done
  fmt="$fmt,2.2,2.3,2.4"
  join -a 1 -a 2 -e NA -1 1 -2 1 -o $fmt ${META}/merged.tmp ${META}/${c}.tmp > ${META}/merged.next
  mv ${META}/merged.next ${META}/merged.tmp
  n=$((n+1))
done
# merged.tmp columns: SNP, then (A1 beta se) per cohort in the order of COHORTS

# 3. Keep SNPs whose effect allele is the same in every cohort that has the SNP, and
#    write the METASOFT input (SNP beta1 se1 beta2 se2 ...). Mismatches are logged.
awk -v n=${#COHORTS[@]} '
{ ok=1; a=""; line=$1
  for(i=0;i<n;i++){ al=$(2+3*i); b=$(3+3*i); s=$(4+3*i)
    if(al!="NA"){ if(a==""){a=al} else if(a!=al){ok=0} }
    line=line" "b" "s }
  if(ok) print line; else print $1 > "'${META}'/allele_mismatch.txt" }' \
  ${META}/merged.tmp > ${META}/metasoft_input.txt
echo "SNPs with allele mismatch: $(wc -l < ${META}/allele_mismatch.txt 2>/dev/null || echo 0)"

# 4. Run METASOFT.
java -jar $METASOFT -input ${META}/metasoft_input.txt -pvalue_table $PVAL_TABLE \
     -output ${META}/meta.out -log ${META}/meta.log

rm ${META}/*.tmp
